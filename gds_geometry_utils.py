# Shared geometry utilities for GDSII layout simplification.
# Used by gds_simplify.py and gds_prepare_for_EM.py.
#
# Covers four generalized simplification steps:
# - decompose_polygon_holes: resolve a polygon-with-hole (GDSII's
#   self-intersecting "bridge" encoding) into exterior + interior rings,
#   for any hole shape/count/rotation - not just an axis-aligned square
#   with a centered square hole.
# - is_circle_like / kasa_circle_fit / simplify_round_polygon_to_octagon:
#   detect near-circular polygons via isoperimetric circularity and fit
#   them with a proper least-squares circle instead of centroid+mean-radius.
# - detect_and_delete_periphery_rings: find thin ring/frame structures
#   near a design's outer boundary (e.g. seal rings), which are commonly
#   built as a hierarchy of segment cells rather than a single polygon
#   with a hole, and delete their geometry.
# - cut_holes_as_valid_polygons / validate_and_repair_polygons: re-encode a
#   polygon-with-holes as geometrically valid (non-self-intersecting)
#   output, and a final safety-net pass that checks every polygon on the
#   layers of interest for validity regardless of which (if any) of the
#   above steps touched it.

########################################################################
#
# Copyright 2025 Volker Muehlhaus and IHP PDK Authors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#    http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
########################################################################

import math
import time
from collections import defaultdict

import gdstk
import numpy as np
import shapely
from shapely.geometry import Polygon as ShapelyPolygon
from shapely.ops import unary_union
from shapely.validation import make_valid, explain_validity


# ============= hole / cutout decomposition =============

def shapely_parts(points):
    """The area of a GDSII polygon (point array) as valid shapely Polygons.

    A valid polygon is returned as it is. KLayout writes a polygon with holes as one
    boundary with zero-width cuts to each hole (a "keyhole" polygon), which shapely
    calls invalid. make_valid() then returns a GeometryCollection, and part of the
    metal can end up inside a MultiPolygon of it, or be taken for a hole when a cut
    runs along a hole edge. The boolean of gdstk follows the winding of the boundary,
    as a GDSII reader does: its result, fractured into small valid pieces, covers the
    same area as the drawn polygon. Union the pieces to get the holes back.
    """
    raw = ShapelyPolygon(points) if len(points) >= 3 else None
    if raw is None:
        return []
    if raw.is_valid:
        return [raw] if raw.area > 0 else []
    reference = gdstk.boolean([gdstk.Polygon(points)], [], "or")
    for max_points in (8, 6, 5):
        pieces = [ShapelyPolygon(q.points) for p in reference for q in p.fracture(max_points=max_points)]
        if all(piece.is_valid for piece in pieces):
            return [piece for piece in pieces if piece.area > 0]
    fixed = make_valid(raw)     # last resort: every polygon part, also those inside a MultiPolygon
    return [g for g in shapely.get_parts(shapely.get_parts(fixed)) if g.geom_type == "Polygon" and g.area > 0]


def merged_area_union(polygons, label=""):
    """Union of point arrays as shapely geometry (shapely_parts() of each), checked against the area that gdstk's
    boolean gives the same polygons. A difference of more than 0.1 % means shapely read some metal differently from a GDSII reader
    (e.g. a polygon form shapely_parts() doesn't handle yet): openings measured on the union could then be missing
    or wrong, so it is printed as a warning. Returns the union."""
    union = unary_union([part for pts in polygons for part in shapely_parts(pts)])
    valid = [pts for pts in polygons if len(pts) >= 3]
    expected = sum(p.area() for p in gdstk.boolean([gdstk.Polygon(pts) for pts in valid], [], "or")) if valid else 0.0
    if abs(union.area - expected) > 1e-3 * max(expected, 1e-12):     # gdstk's boolean rounds to its grid
        print(f"WARNING: {label or 'layer'}: merged area {union.area:.6g} differs from the drawn area {expected:.6g}: "
              "openings measured on this layer may be missing or wrong")
    return union


def decompose_polygon_holes(points, min_hole_area=1e-6):
    """
    Resolve a GDSII polygon that may encode a hole via a self-intersecting
    'bridge' edge (outer boundary -> bridge -> inner boundary reversed ->
    bridge back) into a clean exterior ring plus interior hole ring(s).

    min_hole_area is an absolute area threshold (design units squared),
    not a fraction of the exterior area: real density-rule cutout holes
    are often a tiny fraction of the fill polygon's area (e.g. a 0.5x0.5
    hole in a 20x20 fill square is 0.06% of the area), so a fractional
    threshold would reject exactly the cutouts we want to catch. The
    default here only filters out true numerical-noise artifacts.

    Returns None if the polygon has no hole (nothing to simplify here),
    otherwise a dict:
      exterior_coords: numpy array of (x, y) points for the outer boundary
      holes: list of shapely Polygon objects, one per hole
      exterior_area: float
      hole_area_fraction: total hole area / exterior area
    """
    try:
        raw = ShapelyPolygon(points)
    except Exception:
        return None

    fixed = raw if raw.is_valid else make_valid(raw)

    if not raw.is_valid:
        # make_valid() decides what is inside from the noded lines, so it can
        # drop a part of the shape: a slit that runs along a hole edge (as
        # KLayout writes it) passes the root of a strip reaching into the hole
        # twice, and the strip then counts as part of the hole. The boolean (gdstk)
        # follows the winding of the boundary and keeps it. If the two disagree
        # on the area, take the shape from the boolean's pieces instead.
        reference = gdstk.boolean([gdstk.Polygon(points)], [], "or")
        reference_area = sum(p.area() for p in reference)
        if reference and abs(fixed.area - reference_area) > 1e-9 * reference_area:
            fixed = None
            for max_points in (8, 6, 5):
                # gdstk's fracture (C++): gdspy's pure Python one never returned on some
                # polygons (e.g. a 432-vertex ground plane with a slit along a hole edge)
                pieces = [ShapelyPolygon(q.points) for p in reference for q in p.fracture(max_points=max_points)]
                if all(p.is_valid for p in pieces):
                    fixed = unary_union(pieces)
                    break
            if fixed is None:
                return None  # leave the original polygon alone

    if fixed.geom_type == "GeometryCollection":
        # make_valid() on a GDSII "bridge" polygon (outer ring -> zero-width
        # slit -> inner ring -> slit back) typically returns the resolved
        # Polygon-with-hole alongside a degenerate LineString/Point for the
        # slit itself. Keep the polygon part, ignore the lower-dimensional
        # artifacts.
        polygon_parts = [g for g in fixed.geoms if g.geom_type == "Polygon" and g.area > 0]
        if len(polygon_parts) != 1:
            # zero or multiple real polygon parts - too ambiguous to handle
            # generically here, leave the original polygon alone
            return None
        fixed = polygon_parts[0]
    elif fixed.geom_type != "Polygon":
        # e.g. a bowtie that resolves into disjoint parts - too ambiguous
        # to handle generically here, leave the original polygon alone
        return None

    if not fixed.interiors:
        return None

    exterior_area = ShapelyPolygon(fixed.exterior).area
    if exterior_area <= 0:
        return None

    hole_area = sum(ShapelyPolygon(ring).area for ring in fixed.interiors)
    if hole_area < min_hole_area:
        return None  # numerical-noise artifact, not a real hole
    hole_area_fraction = hole_area / exterior_area

    return {
        # shapely rings are closed (first point repeated as the last) -
        # drop that duplicate so downstream code treating this as a GDSII
        # polygon point loop doesn't get a zero-length closing edge
        "exterior_coords": np.array(fixed.exterior.coords)[:-1],
        "holes": [ShapelyPolygon(ring) for ring in fixed.interiors],
        "exterior_area": exterior_area,
        "hole_area_fraction": hole_area_fraction,
    }


# ============= valid hole re-encoding / final validity pass =============

def cut_holes_as_valid_polygons(exterior_coords, holes, layer, datatype,
                                 max_points_candidates=(8, 6, 5)):
    """
    Cut `holes` (a list of shapely Polygons, e.g. from decompose_polygon_holes())
    out of `exterior_coords` (exterior ring points) with gdstk's boolean 'not',
    and return the result as a list of gdstk Polygons - or None if no
    candidate setting produced fully valid output.

    Why the result is fractured: a boolean result with holes is a single
    self-touching "keyhole" ring - the same style of encoding that caused the
    problem in the first place, and still self-intersecting per shapely.
    Fracturing it into pieces of at most `max_points` vertices with a low
    enough value reliably produces valid, non-self-intersecting pieces
    instead - so each candidate is tried in turn (least material change
    first) and validated with shapely before being accepted, since the
    "right" threshold isn't knowable in advance and depends on the hole
    layout.
    """
    hole_coords = [list(h.exterior.coords) for h in holes]
    result = gdstk.boolean([exterior_coords], hole_coords, 'not', layer=layer, datatype=datatype)
    if not result:
        return None
    for max_points in max_points_candidates:
        pieces = [q for p in result for q in p.fracture(max_points=max_points)]
        if all(ShapelyPolygon(q.points).is_valid for q in pieces):
            return [gdstk.Polygon(q.points, layer=layer, datatype=datatype) for q in pieces]
    return None


LAYER_ID_FACTOR = 100000       # gds2palace layer id of a layer with a Datatype: 1 | 5 digits layer | 5 digits datatype


def layer_spec(value):
    """(layer number, datatype or None) of one entry of a layer list: a GDS layer number (all datatypes of that
    number, as always), a (layer, datatype) pair (that datatype only), or a gds2palace layer id of a stackup layer
    with a Datatype (68/20 is 10006800020)."""
    if isinstance(value, (tuple, list)):
        return int(value[0]), (None if value[1] is None else int(value[1]))
    value = int(value)
    if value >= LAYER_ID_FACTOR * LAYER_ID_FACTOR:
        return (value // LAYER_ID_FACTOR) % LAYER_ID_FACTOR, value % LAYER_ID_FACTOR
    return value, None


class LayerSelection:
    """Which shapes a list of layers selects. An entry is a GDS layer number (every datatype of that number), a
    (layer, datatype) pair or a gds2palace layer id with a datatype (only that datatype), see layer_spec().
    selection(layer, datatype) tells whether a shape is selected; `layer in selection` whether any datatype of
    that layer number is."""

    def __init__(self, layers):
        self.specs = [layer_spec(v) for v in layers]
        self.numbers = {layer for layer, datatype in self.specs if datatype is None}
        self.pairs = {(layer, datatype) for layer, datatype in self.specs if datatype is not None}
        self.any_number = self.numbers | {layer for layer, _ in self.pairs}

    def __call__(self, layer, datatype):
        return layer in self.numbers or (layer, datatype) in self.pairs

    def __contains__(self, layer):
        return layer in self.any_number

    def __iter__(self):
        return iter(self.specs)

    def __len__(self):
        return len(self.specs)


def layer_selection(layers):
    """LayerSelection of a layer list (or the selection itself)."""
    return layers if isinstance(layers, LayerSelection) else LayerSelection(layers)


def validate_and_repair_polygons(library, layers_list, min_hole_area=1e-6):
    """
    Final safety-net pass: check every polygon on `layers_list`, in every
    cell of `library`, for geometric validity (shapely) - independent of
    whether any earlier simplification step (cutout removal, floating-fill
    removal, per-layer merge) already touched it. Catches anything those
    steps didn't recognize or weren't asked to process - most notably a
    cutout that remove_cutout_keep_hierarchy() deliberately left alone for
    being larger than `max_hole_area` (its "hole preserved, not filled"
    decision does not by itself guarantee the original bridge encoding was
    valid), but also anything with a resolvable hole structure that never
    matched the cutout heuristic to begin with.

    An invalid polygon with a resolvable hole structure is repaired in place
    via cut_holes_as_valid_polygons() - same fracturing approach as cutout
    removal, so the hole is preserved, just re-encoded safely. A polygon
    that's invalid for some other reason (e.g. a plain self-crossing bowtie
    with no hole at all) is reported but left untouched, rather than
    guessing at a fix - decompose_polygon_holes() already returns None for
    exactly that "too ambiguous to handle generically" case.

    Returns (repaired_count, unresolved): unresolved is a list of
    (cell_name, polygon_index, layer, reason) tuples for anything still
    invalid after this pass, for the caller to report/decide what to do.
    """
    repaired_count = 0
    unresolved = []
    selected = layer_selection(layers_list)

    for cell in library.cells:
        remove, add = [], []
        for n, poly in enumerate(cell.polygons):
            polypoints = poly.points
            poly_layer = poly.layer
            poly_purpose = poly.datatype

            if not selected(poly_layer, poly_purpose) or len(polypoints) < 3:
                continue

            shapely_poly = ShapelyPolygon(polypoints)
            if shapely_poly.is_valid:
                continue

            decomp = decompose_polygon_holes(polypoints, min_hole_area=min_hole_area)
            fixed = cut_holes_as_valid_polygons(
                decomp["exterior_coords"], decomp["holes"], poly_layer, poly_purpose
            ) if decomp is not None else None

            if fixed is not None:
                print(cell.name, ': repairing invalid polygon #', str(n), 'layer', str(poly_layer))
                remove.append(poly)
                # the pieces cover the polygon's area: a merged via's fill factor holds for each of them
                fill_factor = get_fill_factor(poly) if poly.properties else None
                add.extend(set_fill_factor(piece, fill_factor) for piece in fixed)
                repaired_count += 1
            else:
                reason = explain_validity(shapely_poly)
                print(cell.name, ': COULD NOT AUTO-REPAIR invalid polygon #', str(n),
                      'layer', str(poly_layer), '-', reason)
                unresolved.append((cell.name, n, poly_layer, reason))
        # one removal per cell: removing polygon by polygon scans the whole cell each time
        if remove:
            cell.remove(*remove)
        if add:
            cell.add(*add)

    return repaired_count, unresolved


# ============= circle detection =============

def polygon_area_perimeter(points):
    """Shoelace area and perimeter of a simple polygon."""
    pts = np.asarray(points, dtype=float)
    x = pts[:, 0]
    y = pts[:, 1]
    x2 = np.roll(x, -1)
    y2 = np.roll(y, -1)
    area = 0.5 * abs(np.sum(x * y2 - x2 * y))
    perimeter = float(np.sum(np.sqrt((x2 - x) ** 2 + (y2 - y) ** 2)))
    return area, perimeter


def is_circle_like(points, min_points=12, circularity_threshold=0.90):
    """
    Detect near-circular polygons using isoperimetric circularity:
    4*pi*Area / Perimeter^2, which is 1.0 for a perfect circle and
    decreases for less round shapes (regular octagon ~0.95, hexagon ~0.91,
    square ~0.79). Scale- and rotation-invariant, and more robust than a
    naive radius-uniformity check, which can be fooled by symmetric but
    non-convex point distributions.
    """
    pts = np.asarray(points)
    if len(pts) < min_points:
        return False
    area, perimeter = polygon_area_perimeter(pts)
    if perimeter <= 0:
        return False
    circularity = 4 * math.pi * area / (perimeter ** 2)
    return circularity >= circularity_threshold


def kasa_circle_fit(points):
    """Closed-form least-squares circle fit (Kasa method). Returns (center, radius)."""
    pts = np.asarray(points, dtype=float)
    x = pts[:, 0]
    y = pts[:, 1]
    a = np.column_stack([x, y, np.ones_like(x)])
    b = x ** 2 + y ** 2
    sol, *_ = np.linalg.lstsq(a, b, rcond=None)
    cx = sol[0] / 2.0
    cy = sol[1] / 2.0
    radius = math.sqrt(max(sol[2] + cx ** 2 + cy ** 2, 0.0))
    return (cx, cy), radius


def simplify_round_polygon_to_octagon(points, min_size=0):
    """
    Replace a near-circular polygon with a regular octagon, using a
    proper least-squares circle fit rather than centroid + mean radius
    for a more accurate center/radius when vertices aren't perfectly
    symmetric.
    """
    (cx, cy), radius = kasa_circle_fit(points)

    if radius * 2 < min_size:
        return np.asarray(points)

    angles = np.deg2rad(np.arange(0, 360, 45) + 22.5)  # 0,45,90,.. +22.5
    octagon = np.column_stack([
        cx + radius * np.cos(angles),
        cy + radius * np.sin(angles),
    ])
    return octagon


# ============= periphery ring detection =============

class Progress:
    """Shows that a long loop is alive: "  ... 120000/1451227 vias merged, 12 s" at most every interval seconds,
    nothing for loops that finish sooner. update(n) before each item (n: its weight, e.g. the vias of a group)."""

    def __init__(self, total, what, interval=10.0):
        self.total, self.what, self.interval = total, what, interval
        self.count = 0
        self.start = self.last = time.monotonic()

    def update(self, n=1):
        now = time.monotonic()
        if now - self.last >= self.interval:
            print(f"  ... {self.count}/{self.total} {self.what}, {now - self.start:.0f} s", flush=True)
            self.last = now
        self.count += n

    def done(self):
        """A last line if any progress line was printed (so the count ends at the total)."""
        if self.last != self.start:
            print(f"  ... {self.count}/{self.total} {self.what}, {time.monotonic() - self.start:.0f} s", flush=True)


def _reference_matrix(ref):
    """3x3 affine matrix of a gdstk Reference without its origin and repetition: x reflection first, then
    magnification and rotation (gdstk's order)."""
    c, s = math.cos(ref.rotation) * ref.magnification, math.sin(ref.rotation) * ref.magnification
    rotate = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    return rotate @ np.diag([1.0, -1.0 if ref.x_reflection else 1.0, 1.0])


def cell_placements(top):
    """{cell name: (n, 3, 3) array}: the affine matrices that place each cell of top's hierarchy (top included,
    as the identity) in top's coordinates, one per placement, repetitions resolved."""
    found = defaultdict(list)

    def walk(cell, matrix):
        found[cell.name].append(matrix)
        for ref in cell.references:
            if not isinstance(ref.cell, gdstk.Cell):
                continue                       # unresolved reference (cell missing from the file)
            base = _reference_matrix(ref)
            rep = ref.repetition
            offsets = rep.get_offsets() if rep is not None and rep.size > 0 else np.zeros((1, 2))
            for offset in offsets:
                shift = np.eye(3)
                shift[:2, 2] = np.asarray(ref.origin) + offset
                walk(ref.cell, matrix @ shift @ base)

    walk(top, np.eye(3))
    return {name: np.array(matrices) for name, matrices in found.items()}


class DesignMetal:
    """The flattened metal of a design per layer (purposes in exclude_purposes left out), for "is there metal
    inside this hole?" tests in design coordinates. A layer is flattened and indexed on its first use."""

    def __init__(self, design, exclude_purposes=()):
        self.design = design
        self.exclude = set(exclude_purposes)
        self.placements = cell_placements(design)
        self._trees = {}
        self._by_layer = None
        self._own = {}

    def _tree(self, layer):
        self.snapshot()                          # flattened once (gdstk filters only by layer and datatype)
        if layer not in self._trees:
            geoms = _shapely_from_gdstk(self._by_layer.get(layer, []))
            self._trees[layer] = shapely.STRtree(geoms), geoms
        return self._trees[layer]

    def snapshot(self):
        """Flatten the design now, before it gets modified (the test then sees the design as it was read)."""
        if self._by_layer is None:
            self._by_layer = defaultdict(list)
            for p in self.design.get_polygons(include_paths=True):
                if p.datatype not in self.exclude and p.size >= 3:
                    self._by_layer[p.layer].append(p)

    def remember(self, cell):
        """Flatten cell's own metal now, before the design gets modified (see snapshot())."""
        if cell is not self.design and cell.name not in self._own:
            by_layer = defaultdict(list)
            for p in cell.get_polygons(include_paths=True):
                if p.datatype not in self.exclude and p.size >= 3:
                    by_layer[p.layer].append(p)
            self._own[cell.name] = {"polygons": by_layer, "trees": {}}

    def _own_metal(self, cell, layer):
        """(shapely geometries, STRtree or None) of cell's own metal on layer, with its subcells, in cell's
        coordinates; cached per cell (flattened once, in the state the design was read)."""
        if cell is self.design:
            tree, geoms = self._tree(layer)
            return geoms, tree
        self.remember(cell)
        own = self._own[cell.name]
        if layer not in own["trees"]:
            geoms = _shapely_from_gdstk(own["polygons"].get(layer, []))
            own["trees"][layer] = (geoms, shapely.STRtree(geoms) if len(geoms) else None)
        return own["trees"][layer]

    @staticmethod
    def _island_area(pieces, hole, min_area):
        """Area of the metal islands in hole: pieces (shapely geometries: the polygon around the hole and all metal
        reaching into it) merged, the parts that lie inside the hole. Metal that touches the polygon around the
        hole merges with it, it is connected (filling the hole shorts nothing)."""
        if len(pieces) == 0:
            return 0.0
        # clipped to the hole's box first (a large ground plane has thousands of vertices): metal crossing the
        # hole's edge touches the polygon around it right there, inside the box, so islands stay islands
        (x0, y0, x1, y1) = hole.bounds
        window = shapely.box(x0 - 1e-3, y0 - 1e-3, x1 + 1e-3, y1 + 1e-3)
        clipped = shapely.intersection(shapely.make_valid(np.asarray(pieces, dtype=object)), window)
        merged = shapely.union_all(clipped)
        inside = hole.buffer(1e-6)
        return sum(part.area for part in getattr(merged, "geoms", [merged])
                   if part.area > min_area and part.within(inside))

    def metal_inside(self, cell, layer, holes, min_area=1e-6):
        """For each hole (shapely Polygon in cell's coordinates) of a polygon of cell on layer: "none", "own" or
        "foreign", by the metal islands of layer inside it (metal not connected to the polygon around the hole).
        "own": islands, all from cell itself (with its subcells), e.g. a fill square in the opening of a grid
        tile. "foreign": at some placement of the cell, more island area lies inside than the cell brings itself:
        a circuit or a pad in a ground plane's clearance."""
        matrices = self.placements.get(cell.name)
        if matrices is None or not holes:
            return ["none"] * len(holes)
        tree, geoms = self._tree(layer)
        own, own_tree = self._own_metal(cell, layer)
        result = []
        for hole in holes:
            own_area = 0.0
            if own_tree is not None:
                own_area = self._island_area(own[own_tree.query(hole, predicate="intersects")], hole, min_area)
            if cell is self.design:
                # the design itself: its own metal is all metal there is, islands are the design's own
                result.append("own" if own_area > min_area else "none")
                continue
            ring = np.asarray(hole.exterior.coords)                    # (k, 2), closed
            placed = np.einsum("pij,kj->pki", matrices, np.hstack([ring, np.ones((len(ring), 1))]))[:, :, :2]
            placed_holes = shapely.polygons(placed)
            hole_idx, metal_idx = tree.query(placed_holes, predicate="intersects")
            design_area = 0.0
            for k in np.unique(hole_idx):
                area = self._island_area(geoms[metal_idx[hole_idx == k]], placed_holes[k], min_area)
                design_area = max(design_area, area)
                if design_area > own_area + min_area:
                    break
            if design_area > own_area + min_area:
                result.append("foreign")
            elif own_area > min_area:
                result.append("own")
            else:
                result.append("none")
        return result


SMALL_HOLE_AREA = 25.0   # um^2: empty holes up to this size are filled, larger ones only if their size repeats


class CutoutFiller:
    """Which holes of polygons are density-fill cutouts, to fill (gds_prepare_for_EM STEP 1, gds_simplify).

    A ground plane's clearance around a circuit is a hole too, and so is a one-off opening under a pad; filling
    them covered the circuit with metal or added metal under pads. A hole is filled only if
    - no metal island of the same layer from elsewhere in the design lies inside it, at any placement of its cell
      (purposes in exclude_purposes don't count; metal touching the polygon around the hole is connected to it,
      no island);
    - islands of the polygon's own cell inside it (a fill square in the opening of a grid tile) only if that cell
      is placed at least repeat_count times (a fill tile, not a design drawn in one cell);
    - an empty hole only if it is at most small_hole_area (um^2), or its size (bounding box) occurs at least
      repeat_count times on the layer, counting each placement of a cell (density fill, mesh ground planes);
    - with max_hole_area given, only if it is at most max_hole_area (um^2).

    is_candidate(poly): which polygons to look at (layers, purposes). Built before the library is modified: the
    tests see the design as read.
    """

    def __init__(self, library, design, is_candidate, exclude_purposes=(), small_hole_area=SMALL_HOLE_AREA,
                 repeat_count=20, max_hole_area=None):
        self.small_hole_area, self.repeat_count, self.max_hole_area = small_hole_area, repeat_count, max_hole_area
        self.metal = DesignMetal(design, exclude_purposes)
        self.decomposed = {}
        self.size_count = defaultdict(int)
        for cell in library.cells:
            placed = len(self.metal.placements.get(cell.name, ()))
            for n, poly in enumerate(cell.polygons):
                if is_candidate(poly):
                    decomp = decompose_polygon_holes(poly.points)
                    if decomp is not None:
                        self.decomposed[(cell.name, n)] = decomp
                        for hole in decomp["holes"]:
                            self.size_count[(poly.layer, self._size_key(hole))] += placed
        if self.decomposed:
            self.metal.snapshot()
            by_name = {c.name: c for c in library.cells}
            for name in {name for name, _ in self.decomposed}:
                self.metal.remember(by_name[name])

    @staticmethod
    def _size_key(hole):
        (x0, y0, x1, y1) = hole.bounds
        return tuple(sorted((round(x1 - x0, 3), round(y1 - y0, 3))))   # sorted: a rotated placement counts too

    def holes(self, cell, n):
        """decompose_polygon_holes() of polygon n of cell, None if it has no holes (or is no candidate)."""
        return self.decomposed.get((cell.name, n))

    def replacement(self, cell, n, poly):
        """(polygons, message) for polygon n of cell (it has holes): its solid outline if all holes are filled,
        valid geometry with the holes kept otherwise; polygons None: leave it as it is (no valid geometry found)."""
        decomp = self.decomposed[(cell.name, n)]
        holes = decomp["holes"]
        placed = len(self.metal.placements.get(cell.name, ()))
        inside = self.metal.metal_inside(cell, poly.layer, holes)
        kept, reasons = [], defaultdict(int)
        for hole, what in zip(holes, inside):
            if self.max_hole_area is not None and hole.area > self.max_hole_area:
                why = "larger than max_hole_area"
            elif what == "foreign":
                why = "with circuit metal inside"
            elif what == "own":
                why = None if placed >= self.repeat_count else "with metal inside"
            elif hole.area <= self.small_hole_area or \
                    self.size_count[(poly.layer, self._size_key(hole))] >= self.repeat_count:
                why = None
            else:
                why = "large and not repeated"
            if why:
                kept.append(hole)
                reasons[why] += 1
        where = f"{cell.name} polygon #{n} layer {poly.layer}"
        if not kept:
            return ([gdstk.Polygon(decomp["exterior_coords"], layer=poly.layer, datatype=poly.datatype)],
                    f"{where}: cutout filled")
        # holes kept: re-emitted as valid geometry (a keyhole polygon is not valid for a solid-body mesher like
        # gds2palace), with the filled holes closed
        reason = ", ".join(f"{count} {why}" for why, count in reasons.items())
        fixed = cut_holes_as_valid_polygons(decomp["exterior_coords"], kept, poly.layer, poly.datatype)
        if fixed is None:
            return None, (f"{where}: WARNING: could not re-encode it with its holes ({reason}) as valid geometry, "
                          "left as it is")
        return fixed, f"{where}: keeping {len(kept)} of {len(holes)} holes ({reason}), re-encoded as valid geometry"


def _shapely_from_gdstk(polygons):
    """numpy object array of shapely Polygons of gdstk Polygons (vectorized per vertex count)."""
    out = np.empty(len(polygons), dtype=object)
    by_count = defaultdict(list)
    for i, p in enumerate(polygons):
        by_count[p.size].append(i)
    for _, indices in by_count.items():
        out[indices] = shapely.polygons(np.stack([polygons[i].points for i in indices]))
    return out


def compute_bbox(points_list):
    """Bounding box, in the same ((xmin,ymin),(xmax,ymax)) format gdstk uses. points_list: point arrays or gdstk
    Polygons."""
    xs = []
    ys = []
    for pts in points_list:
        pts = np.asarray(pts.points if isinstance(pts, gdstk.Polygon) else pts)
        if pts.size == 0:
            continue
        xs.append(pts[:, 0])
        ys.append(pts[:, 1])
    if not xs:
        return None
    xs = np.concatenate(xs)
    ys = np.concatenate(ys)
    return (float(xs.min()), float(ys.min())), (float(xs.max()), float(ys.max()))


def flatten_subtree_polygons(cell):
    """
    All polygons (gdstk Polygons) reachable from `cell` through references (with
    their transforms and repetitions applied, paths as polygons), without
    mutating the cell or library. The cell's own paths count too: before,
    they were left out, and a circuit block whose wiring is drawn as paths
    (e.g. an amplifier stage with fill along its border) looked hollow and
    was deleted as a seal ring.
    """
    return cell.get_polygons(include_paths=True)


def is_ring_candidate(cell_bbox, design_bbox, extent_fraction_threshold=0.5,
                       dominant_span_threshold=0.85, edge_touch_tolerance=None):
    """
    'On the periphery' test: the candidate's bounding box spans a large
    fraction of the overall design extent in at least one dimension AND
    is close to / touching the design's own bbox edges - i.e. peripheral,
    not just large and centered.

    The design's own overall bbox can be skewed by unrelated peripheral
    elements that extend past the ring itself (e.g. RF/probe pads sticking
    out beyond a seal ring), which would otherwise make a genuine ring's
    bbox appear not to "touch" the design bbox edges within a tight
    tolerance. To stay general without hardcoding a pad/via allowance, a
    candidate whose bbox already spans a dominant fraction of the design
    extent (dominant_span_threshold) in both dimensions is accepted
    without the stricter edge-touch check - nothing in a real layout that
    isn't itself an enclosing/peripheral structure spans nearly the whole
    design in both directions.
    """
    (dxmin, dymin), (dxmax, dymax) = design_bbox
    (cxmin, cymin), (cxmax, cymax) = cell_bbox
    design_w = dxmax - dxmin
    design_h = dymax - dymin
    if design_w <= 0 or design_h <= 0:
        return False

    span_w = (cxmax - cxmin) / design_w
    span_h = (cymax - cymin) / design_h

    if span_w >= dominant_span_threshold and span_h >= dominant_span_threshold:
        return True

    spans_enough = span_w >= extent_fraction_threshold or span_h >= extent_fraction_threshold
    if not spans_enough:
        return False

    tol = edge_touch_tolerance if edge_touch_tolerance is not None else 0.05 * max(design_w, design_h)
    touches_edge = (
        abs(cxmin - dxmin) <= tol or abs(cxmax - dxmax) <= tol or
        abs(cymin - dymin) <= tol or abs(cymax - dymax) <= tol
    )
    return touches_edge


def _shapely_valid_mask(polygons):
    """Boolean array: which gdstk Polygons shapely considers valid, vectorized per vertex count."""
    import shapely

    valid = np.zeros(len(polygons), dtype=bool)
    by_count = defaultdict(list)
    for i, p in enumerate(polygons):
        by_count[p.size].append(i)
    for count, indices in by_count.items():
        coords = np.stack([polygons[i].points for i in indices])
        valid[indices] = shapely.is_valid(shapely.polygons(coords))
    return valid


def hollow_core_fraction(points_list, bbox, core_inset_fraction=0.15,
                          max_single_polygon_area_fraction=0.5, stop_above=None, batch_size=20000):
    """
    Union all polygons in `points_list` (point arrays or gdstk Polygons),
    inset the candidate's own bbox by core_inset_fraction * min(width,
    height) on all sides, and measure what fraction of that inset 'core'
    rectangle is covered by the union. Near 0 => hollow middle =>
    frame/ring shape. Polygons that are not valid in shapely (e.g.
    self-touching keyhole outlines) and polygons of zero area don't count.

    A single polygon whose own area covers more than
    max_single_polygon_area_fraction of the candidate's bbox area is
    excluded from the union before measuring hollowness. A real ring/frame
    is by definition made of thin segments; a lone polygon that big is a
    non-physical outline/boundary/label marker (common in hierarchical
    EDA exports) rather than drawn fill, and letting it dominate the
    coverage measurement would mask genuinely hollow ring geometry
    underneath it.

    stop_above: if given, the polygons are added in batches, largest first,
    and the result is returned as soon as the coverage so far exceeds it (a
    lower bound of the full coverage, so the cell is certainly not hollow).
    Coverages up to stop_above are exact. Without it, the full coverage.

    The union is clipped to the core with gdstk (Clipper), and only polygons
    whose bounding box reaches into the core take part: a pad frame with
    millions of fill polygons took minutes in shapely's unary_union of all
    of them.
    """
    (xmin, ymin), (xmax, ymax) = bbox
    bbox_area = (xmax - xmin) * (ymax - ymin)

    polys = [p if isinstance(p, gdstk.Polygon) else gdstk.Polygon(p) for p in points_list]
    polys = [p for p in polys if p.size >= 3]
    areas = np.array([p.area() for p in polys])
    keep = np.flatnonzero(areas > 0)
    if keep.size == 0:
        return 0.0
    if bbox_area > 0:
        # only drop oversized polygons if other material remains to test
        # against - otherwise a lone solid rectangle (trivially "oversized"
        # relative to its own bbox) would look artificially hollow once
        # excluded, instead of correctly registering as solid. Only valid
        # polygons count here, as in the coverage.
        small = keep[areas[keep] / bbox_area <= max_single_polygon_area_fraction]
        # is any of them valid? checked in batches until the first valid one, not all millions of fill polygons
        if any(_shapely_valid_mask([polys[i] for i in small[k:k + batch_size]]).any()
               for k in range(0, small.size, batch_size)):
            keep = small

    inset = core_inset_fraction * min(xmax - xmin, ymax - ymin)
    cx0, cy0, cx1, cy1 = xmin + inset, ymin + inset, xmax - inset, ymax - inset
    if cx1 <= cx0 or cy1 <= cy0:
        return 0.0
    inside = []
    for i in keep:
        (px0, py0), (px1, py1) = polys[i].bounding_box()
        if px1 > cx0 and px0 < cx1 and py1 > cy0 and py0 < cy1:
            inside.append(i)
    if not inside:
        return 0.0
    inside.sort(key=lambda i: -areas[i])
    core = gdstk.rectangle((cx0, cy0), (cx1, cy1))
    core_area = core.area()
    step = batch_size if stop_above is not None else len(inside)
    covered_shapes, fraction = [], 0.0
    for start in range(0, len(inside), step):
        batch = [polys[i] for i in inside[start:start + step]]
        batch = [p for p, v in zip(batch, _shapely_valid_mask(batch)) if v]
        covered_shapes = gdstk.boolean(covered_shapes + batch, core, "and", precision=1e-4)
        fraction = sum(p.area() for p in covered_shapes) / core_area
        if stop_above is not None and fraction > stop_above:
            break
    return fraction


def detect_periphery_ring_cells(library, top_cell_name,
                                 extent_fraction_threshold=0.5,
                                 core_inset_fraction=0.15,
                                 hollow_threshold=0.05):
    """
    Walk every cell in the library (except the top cell) and flag cells
    whose flattened subtree geometry forms a hollow frame near the overall
    design's periphery. Purely geometric - does not rely on cell naming.
    Read-only: does not modify the library.

    Returns a list of dicts: {"cell_name", "bbox", "hollow_fraction"}.
    """
    top = cells_by_name(library)[top_cell_name]
    design_bbox = top.bounding_box()
    if design_bbox is None:
        return []

    candidates = []
    progress = Progress(len(library.cells), "cells")
    for cell in library.cells:
        progress.update(1)
        if cell.name == top_cell_name:
            continue
        points_list = flatten_subtree_polygons(cell)
        if not points_list:
            continue
        cell_bbox = compute_bbox(points_list)
        if cell_bbox is None:
            continue
        if not is_ring_candidate(cell_bbox, design_bbox, extent_fraction_threshold):
            continue
        hollow_frac = hollow_core_fraction(points_list, cell_bbox, core_inset_fraction, stop_above=hollow_threshold)
        if hollow_frac <= hollow_threshold:
            candidates.append({
                "cell_name": cell.name,
                "bbox": cell_bbox,
                "hollow_fraction": hollow_frac,
            })
    return candidates


def collect_referenced_cell_names(cell, seen=None):
    """
    Recursively collect the names of every distinct cell reachable from
    `cell` through references (not including `cell` itself).
    """
    if seen is None:
        seen = set()
    names = []
    for ref in cell.references:
        ref_cell = ref.cell
        if not isinstance(ref_cell, gdstk.Cell) or ref_cell.name in seen:
            continue  # unresolved reference (cell missing from the file)
        seen.add(ref_cell.name)
        names.append(ref_cell.name)
        names.extend(collect_referenced_cell_names(ref_cell, seen))
    return names


def delete_polygons_in_cells(library, cell_names):
    """
    Empty the polygon list of each named cell (removing geometry actually
    held there). CellReference objects elsewhere are left untouched, so
    they resolve cleanly to an empty cell rather than dangling.
    Returns {cell_name: number_of_polygons_removed}.
    """
    removed_counts = {}
    by_name = cells_by_name(library)
    for name in cell_names:
        cell = by_name.get(name)
        if cell is None:
            continue
        removed_counts[name] = len(cell.polygons)
        cell.remove(*cell.polygons)
    return removed_counts


def detect_and_delete_periphery_rings(library, top_cell_name, apply=True,
                                       extent_fraction_threshold=0.5,
                                       core_inset_fraction=0.15,
                                       hollow_threshold=0.05):
    """
    Find thin ring/frame cells near the design periphery and, unless
    apply=False, delete their geometry (deletion is the default). Always
    prints a report of what was found/done.
    """
    candidates = detect_periphery_ring_cells(
        library, top_cell_name,
        extent_fraction_threshold=extent_fraction_threshold,
        core_inset_fraction=core_inset_fraction,
        hollow_threshold=hollow_threshold,
    )

    if not candidates:
        print("Periphery ring detection: no candidate cells found")
        return candidates

    mode = "applying deletion" if apply else "dry run, no changes made"
    print(f"Periphery ring detection: {len(candidates)} candidate cell(s) found ({mode})")
    for candidate in candidates:
        print(f"  cell {candidate['cell_name']}: bbox={candidate['bbox']} "
              f"hollow_fraction={candidate['hollow_fraction']:.3f}")

    if apply:
        by_name = cells_by_name(library)
        for candidate in candidates:
            cell = by_name.get(candidate["cell_name"])
            if cell is None:
                continue
            # A ring candidate is often a wrapper cell that only holds
            # CellReferences into segment cells (corners/sides) that carry
            # the actual geometry - emptying the wrapper's own (usually
            # empty or marker-only) polygon list wouldn't remove the ring.
            # Target the referenced cells that actually hold geometry
            # instead, and leave the wrapper (and its references) in place.
            # If there are no references, the candidate itself is a leaf
            # cell holding the ring geometry directly.
            referenced_names = collect_referenced_cell_names(cell)
            target_names = referenced_names if referenced_names else [candidate["cell_name"]]
            removed = delete_polygons_in_cells(library, target_names)
            for name, count in removed.items():
                if count:
                    print(f"  Deleted {count} polygon(s) from cell {name} (referenced from {candidate['cell_name']})")

    return candidates


def design_cell(lib, name=None):
    """(cell, names of the other top-level cells) of the design to prepare: the cell called name, else the top-level
    cell with the largest bounding box. KLayout's $$$CONTEXT_INFO$$$ (and other $$$ cells) never count. A file can
    have several top-level cells, e.g. device cells placed nowhere; taking the first one prepared the wrong cell.
    Raises ValueError if there is no such cell.

    The same rule as gds2palace's and gds2openEMS's select_design_cell() (util_gds_reader), so all tools take the
    same cell when none is named: keep them in sync."""
    tops = [c for c in lib.top_level() if not isinstance(c, gdstk.RawCell) and not c.name.startswith("$$$")]
    if name:
        by_name = cells_by_name(lib)
        if name not in by_name:
            raise ValueError(f"no cell {name} in the file; top-level cells: {', '.join(c.name for c in tops)}")
        return by_name[name], [c.name for c in tops if c.name != name]
    if not tops:
        raise ValueError("no design cell in the file")

    def area(cell):
        box = cell_bounding_box(cell)
        return 0 if box is None else (box[1][0] - box[0][0]) * (box[1][1] - box[0][1])
    cell = max(tops, key=area)
    return cell, [c.name for c in tops if c is not cell]


def only_cell(lib, cell):
    """A library with cell and its subcells only (unit and precision of lib)."""
    out = gdstk.Library(name=lib.name, unit=lib.unit, precision=lib.precision)
    out.add(cell, *cell.dependencies(True))
    return out


# ============= gdstk helpers =============

def cells_by_name(lib):
    """{name: cell} of a gdstk Library."""
    return {c.name: c for c in lib.cells}


def polygons_by_spec(cell, depth=None):
    """{(layer, datatype): [point arrays]} of a cell's polygons and paths (as polygons). depth=0: the cell's own
    shapes only, None: the whole hierarchy flattened."""
    result = defaultdict(list)
    for p in cell.get_polygons(depth=depth, include_paths=True):
        result[(p.layer, p.datatype)].append(p.points)
    return dict(result)


# Fill factor of a merged via polygon, as a GDS property: the fraction of its area that is real via metal (the
# original vias' area / the merged area). gds2palace reads it for settings['fill_factor_correction'].
# Value "fill_factor=0.1770" on attribute FILL_FACTOR_ATTRIBUTE; a reader looks for the "fill_factor=" text.
FILL_FACTOR_ATTRIBUTE = 1
FILL_FACTOR_PREFIX = "fill_factor="


def get_fill_factor(polygon):
    """The fill factor stored on a gdstk polygon (see FILL_FACTOR_ATTRIBUTE), None if it has none."""
    for prop in polygon.properties:
        # GDS properties: ['S_GDS_PROPERTY', attribute, b'value\0']
        if len(prop) == 3 and prop[0] == "S_GDS_PROPERTY":
            value = prop[2].decode(errors="replace") if isinstance(prop[2], bytes) else str(prop[2])
            value = value.rstrip("\0").strip()
            if value.startswith(FILL_FACTOR_PREFIX):
                try:
                    return min(1.0, max(0.0, float(value[len(FILL_FACTOR_PREFIX):])))
                except ValueError:
                    return None
    return None


def set_fill_factor(polygon, fill_factor):
    """Store fill_factor on a gdstk polygon (see FILL_FACTOR_ATTRIBUTE); None: nothing stored."""
    if fill_factor is not None:
        polygon.set_gds_property(FILL_FACTOR_ATTRIBUTE, f"{FILL_FACTOR_PREFIX}{fill_factor:.4f}")
    return polygon


def polygons_and_fill_factors_by_spec(cell, depth=None):
    """As polygons_by_spec(), and {(layer, datatype): [fill factor or None]} in the same order: the fill factor
    stored on each polygon (get_fill_factor())."""
    points, fill_factors = defaultdict(list), defaultdict(list)
    for p in cell.get_polygons(depth=depth, include_paths=True):
        points[(p.layer, p.datatype)].append(p.points)
        fill_factors[(p.layer, p.datatype)].append(get_fill_factor(p) if p.properties else None)
    return dict(points), dict(fill_factors)


def via_polygons(points, layer, datatype, fill_factors=None):
    """gdstk polygons from point arrays, each with its fill factor stored (fill_factors: one value or None per
    polygon, None: nothing stored)."""
    if fill_factors is None:
        return [gdstk.Polygon(pts, layer=layer, datatype=datatype) for pts in points]
    return [set_fill_factor(gdstk.Polygon(pts, layer=layer, datatype=datatype), ff)
            for pts, ff in zip(points, fill_factors)]


def mean_fill_factor(points, fill_factors):
    """Area-weighted mean fill factor of polygons (None counts as 1.0), None without polygons."""
    areas = [abs(gdstk.Polygon(pts).area()) for pts in points]
    total = sum(areas)
    if total <= 0:
        return None
    return sum(a * (1.0 if f is None else f) for a, f in zip(areas, fill_factors)) / total


def cell_bounding_box(cell):
    """((xmin, ymin), (xmax, ymax)) of a cell, None if empty."""
    return cell.bounding_box()


def cell_layers(cell):
    """Set of the layer numbers used in cell and its subcells (polygons and paths)."""
    layers = set()
    for c in [cell] + list(cell.dependencies(True)):
        if isinstance(c, gdstk.Cell):
            layers.update(p.layer for p in c.polygons)
            for path in c.paths:
                layers.update(path.layers)
    return layers


def flat_polygon_cell(cell, name=None):
    """A new cell holding cell's whole hierarchy flattened, paths converted to polygons."""
    flat = gdstk.Cell(name or cell.name)
    flat.add(*cell.get_polygons(include_paths=True))
    return flat
