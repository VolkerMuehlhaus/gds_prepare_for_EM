# Via array merging: a merged via shape with a hole (a via array around an opening) keeps its full area. A shape with
# holes comes out of the boolean as a keyhole polygon (a zero-width slit from the outline to each hole); shrunk on its
# own, the slit widens and cuts a strip out of the via. And vias on one metal shape stay one group, also where the
# metal is several polygons (merge_polygons fractures large shapes).

import numpy as np
from shapely.geometry import LineString, Polygon, box
from shapely.ops import unary_union

from gds_prepare_for_EM import merge_via_array_by_metal_overlap


def via_ring(x0, y0, n, size=0.5, pitch=1.0):
    """Vias on the border of an n x n grid: a square ring of vias around an opening."""
    return [np.array([(x0 + i * pitch, y0 + j * pitch), (x0 + i * pitch + size, y0 + j * pitch),
                      (x0 + i * pitch + size, y0 + j * pitch + size), (x0 + i * pitch, y0 + j * pitch + size)])
            for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]


def merged_shape(vias, above, below, spacing=0.6):
    return unary_union([Polygon(p).buffer(0) for p in merge_via_array_by_metal_overlap(vias, above, below, spacing)])


def test_ring_of_vias_keeps_its_area():
    metal = [np.array([(-1, -1), (12, -1), (12, 12), (-1, 12)], float)]
    shape = merged_shape(via_ring(0, 0, 10), metal, metal)
    expected = box(0, 0, 9.5, 9.5) - box(0.5, 0.5, 9, 9)
    assert shape.symmetric_difference(expected).area < 1e-6, shape.symmetric_difference(expected).area


def test_metal_in_two_pieces_is_one_shape():
    above = [np.array([(-1, -1), (5, -1), (5, 12), (-1, 12)], float),     # one metal shape drawn as two polygons
             np.array([(5, -1), (12, -1), (12, 12), (5, 12)], float)]
    below = [np.array([(-1, -1), (12, -1), (12, 12), (-1, 12)], float)]
    shape = merged_shape(via_ring(0, 0, 10), above, below)
    assert shape.geom_type == "Polygon" and len(shape.interiors) == 1
    assert abs(shape.area - (9.5 * 9.5 - 8.5 * 8.5)) < 1e-6


def test_large_via_group_merged_in_tiles_gives_the_same_shape(monkeypatch):
    """A large via group is grown tile by tile (much faster in Clipper); the merged shape is the same as grown in
    one piece. Irregular field: rows with gaps, rotated (octagon-like) vias, an opening in the middle."""
    import gds_prepare_for_EM as prep

    rng = np.random.default_rng(1)
    vias = []
    for i in range(70):
        for j in range(70):
            if 30 <= i < 40 and 30 <= j < 40 or rng.random() < 0.1:
                continue
            x, y = i * 1.3 + rng.random() * 0.2, j * 1.1
            if (i + j) % 7 == 0:
                vias.append(np.array([(x + 0.2, y), (x + 0.4, y), (x + 0.6, y + 0.2), (x + 0.6, y + 0.4),
                                      (x + 0.4, y + 0.6), (x + 0.2, y + 0.6), (x, y + 0.4), (x, y + 0.2)]))
            else:
                vias.append(np.array([(x, y), (x + 0.5, y), (x + 0.5, y + 0.5), (x, y + 0.5)]))
    assert len(prep._spatial_tiles(vias, per_tile=200)) > 10
    monkeypatch.setattr(prep._spatial_tiles, "__defaults__", (10 ** 9,))
    one_piece = unary_union(prep._merge_via_group(vias, 0.6))
    monkeypatch.setattr(prep._spatial_tiles, "__defaults__", (200,))
    tiled = unary_union(prep._merge_via_group(vias, 0.6))
    assert one_piece.area > 0 and abs(tiled.area - one_piece.area) < 1e-6 * one_piece.area
    assert one_piece.symmetric_difference(tiled).area < 1e-6


# Merged vias along the metal edges (_snap_to_metal_edges): along a 45 degree metal edge, the steps of the via grid
# are filled up to a line parallel to the edge; nothing comes closer to a metal edge than VIA_EDGE_MARGIN.

from shapely.geometry import Point

from gds_prepare_for_EM import VIA_EDGE_MARGIN

OCTAGON = np.array([(-17.97, 299.355), (-17.97, 335.825), (-43.74, 361.595), (-80.2, 361.595),
                    (-105.97, 335.825), (-105.97, 299.355), (-80.2, 273.585), (-43.74, 273.585)])


def via_grid(metal, size, pitch, enclosure, x0, y0):
    """the vias of a regular grid that lie inside metal with at least enclosure"""
    inner = Polygon(metal).buffer(-enclosure, join_style="mitre")
    x1, y1 = np.max(metal, axis=0)
    return [np.array([(x, y), (x + size, y), (x + size, y + size), (x, y + size)])
            for x in np.arange(x0, x1, pitch) for y in np.arange(y0, y1, pitch)
            if inner.contains(box(x, y, x + size, y + size))]


def edge_directions(shape):
    c = np.asarray(shape.exterior.coords)
    d = np.diff(c, axis=0)
    return np.degrees(np.arctan2(d[:, 1], d[:, 0])) % 180


def test_octagon_staircase_is_filled():
    vias = via_grid(OCTAGON, 0.9, 1.96, 0.5, -105.3, 274.255)
    shape = merged_shape(vias, [OCTAGON], [OCTAGON], spacing=2.0)
    metal = Polygon(OCTAGON)
    assert shape.geom_type == "Polygon" and not shape.interiors
    assert len(shape.exterior.coords) - 1 == 8                     # an octagon, no steps
    assert set(np.round(edge_directions(shape), 6)) <= {0.0, 45.0, 90.0, 135.0}
    assert metal.buffer(-VIA_EDGE_MARGIN + 1e-9, join_style="mitre").contains(shape)
    assert unary_union([Polygon(v) for v in vias]).difference(shape).area < 1e-9
    # each 45 degree via edge is parallel to its metal edge, through the via corner closest to that edge
    corners = np.concatenate(vias)
    diagonals = 0
    for p, q in zip(shape.exterior.coords[:-1], shape.exterior.coords[1:]):
        p, q = np.array(p), np.array(q)
        if abs(p[0] - q[0]) < 1e-6 or abs(p[1] - q[1]) < 1e-6:
            continue
        diagonals += 1
        direction = (q - p) / np.hypot(*(q - p))
        normal = np.array([-direction[1], direction[0]])
        # the metal edge on the same side: the parallel one closest to this edge
        a, b = min(((a, b) for a, b in zip(OCTAGON, np.roll(OCTAGON, -1, axis=0))
                    if abs(abs(np.dot((b - a) / np.hypot(*(b - a)), direction)) - 1) < 1e-9),
                   key=lambda e: abs(np.dot(e[0] - p, normal)))
        gap = abs(np.dot(a - p, normal))
        assert abs(abs(np.dot(a - q, normal)) - gap) < 1e-6
        assert abs(min(abs(np.dot(a - c, normal)) for c in corners) - gap) < 1e-6
    assert diagonals == 4


def test_axis_parallel_array_unchanged():
    metal = [np.array([(-1, -1), (12, -1), (12, 12), (-1, 12)], float)]
    vias = [np.array([(i, j), (i + 0.5, j), (i + 0.5, j + 0.5), (i, j + 0.5)], float)
            for i in range(10) for j in range(10)]
    shape = merged_shape(vias, metal, metal)
    assert shape.symmetric_difference(box(0, 0, 9.5, 9.5)).area < 1e-6


def test_flush_axis_parallel_edge_stays():
    """a via drawn flush with an axis-parallel metal edge keeps that edge (no enclosure in the layout)"""
    metal = [np.array([(0, 0), (10, 0), (10, 10), (0, 10)], float)]
    vias = [np.array([(i, 0), (i + 0.5, 0), (i + 0.5, 0.5), (i, 0.5)], float) for i in range(1, 9)]
    shape = merged_shape(vias, metal, metal)
    assert shape.symmetric_difference(box(1, 0, 8.5, 0.5)).area < 1e-6


def test_near_miss_on_axis_parallel_edge_stays():
    """a via 50 nm from an axis-parallel metal edge stays where it is (PDK enclosures are that small)"""
    metal = [np.array([(0, 0), (10, 0), (10, 10), (0, 10)], float)]
    vias = [np.array([(i, 0.05), (i + 0.5, 0.05), (i + 0.5, 0.55), (i, 0.55)], float) for i in range(1, 9)]
    shape = merged_shape(vias, metal, metal)
    assert shape.symmetric_difference(box(1, 0.05, 8.5, 0.55)).area < 1e-6


def test_near_miss_on_diagonal_edge_is_pulled_back():
    """a via corner 50 nm from a 45 degree metal edge is cut back to VIA_EDGE_MARGIN"""
    metal = np.array([(0, 0), (10, 0), (0, 10)], float)      # hypotenuse x + y = 10
    gap = 0.05 * np.sqrt(2)                                      # top right corner on x + y = 10 - gap
    via = np.array([(4, 5 - gap), (4.5, 5 - gap), (4.5, 5.5 - gap), (4, 5.5 - gap)], float)
    vias = [via, via - (0, 2)]
    shape = merged_shape(vias, [metal], [metal])
    assert abs(Polygon(metal).exterior.distance(shape) - VIA_EDGE_MARGIN) < 1e-9
    assert unary_union([Polygon(v) for v in vias]).difference(shape).area < 0.01


def test_steps_deeper_than_the_grid_stay():
    """a via array that stops far from the 45 degree edge doesn't grow towards it"""
    metal = np.array([(0, 0), (40, 0), (40, 40)], float)    # triangle, 45 degree hypotenuse
    vias = [v for v in via_grid(metal, 0.5, 1.0, 0.3, 0.3, 0.3) if v[:, 0].min() > 20]
    shape = merged_shape(vias, [metal], [metal])
    assert shape.area < 1.05 * unary_union([Polygon(v) for v in vias]).convex_hull.area
    assert Polygon(metal).exterior.distance(shape) > 0.3 - 1e-6


def test_no_bridge_between_metal_islands():
    """vias on two metal islands are snapped each in its own overlap and stay apart"""
    left = np.array([(0, 0), (10, 0), (10, 5), (5, 10), (0, 10)], float)
    right = np.array([(10.5, 0), (20, 0), (20, 10), (15.5, 10), (10.5, 5)], float)
    vias = via_grid(left, 0.5, 1.0, 0.3, 0.3, 0.3) + via_grid(right, 0.5, 1.0, 0.3, 10.8, 0.3)
    shape = merged_shape(vias, [left, right], [left, right])
    assert shape.geom_type == "MultiPolygon" and len(shape.geoms) == 2
    for part in shape.geoms:
        assert Polygon(left).contains(part) or Polygon(right).contains(part)
