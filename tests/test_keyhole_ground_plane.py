# A ground plane written as one "keyhole" polygon must keep its openings. KLayout writes a polygon with holes as one
# boundary with zero-width cuts, and a cut can also join two parts of a plane. shapely calls such a polygon invalid,
# and make_valid() returns the parts as a MultiPolygon inside a GeometryCollection, next to the cut lines. Keeping only
# the Polygon items of that collection dropped the whole plane: measure_holes / fill_ground_holes found no opening in
# a metal mesh exported by KLayout.

import gdstk
import numpy as np
import pytest
import shapely
from shapely.geometry import Polygon

import gds_simplify_for_em as simplify
import gds_geometry_utils
from gds_geometry_utils import shapely_parts

HOLE = 4.0           # um, opening size
PITCH = 10.0         # um
N = 5                # openings per side and plane: 2 * 25 openings of one size


def meshed_square(x0):
    """A 50 um square at x0 with N x N openings, as one gdstk keyhole polygon, starting at its lower left corner."""
    plane = gdstk.rectangle((x0, 0), (x0 + N * PITCH, N * PITCH))
    holes = [gdstk.rectangle((x0 + 3 + PITCH * i, 3 + PITCH * j), (x0 + 3 + HOLE + PITCH * i, 3 + HOLE + PITCH * j))
             for i in range(N) for j in range(N)]
    pts, = [p.points for p in gdstk.boolean(plane, holes, "not")]
    start = int(np.argmin(np.hypot(pts[:, 0] - x0, pts[:, 1])))
    return np.roll(pts, -start, axis=0)


def joined_planes():
    """Two meshed squares, 50 um apart, joined by a zero-width cut along y = 0 into one polygon."""
    a, b = meshed_square(0.0), meshed_square(100.0)
    return np.vstack([a, a[:1], b, b[:1]])


def test_the_polygon_is_one_that_make_valid_splits():
    fixed = shapely.make_valid(Polygon(joined_planes()))
    assert fixed.geom_type == "GeometryCollection"
    assert not any(g.geom_type == "Polygon" for g in fixed.geoms), "make_valid no longer nests the parts"


def test_shapely_parts_keep_the_area():
    pts = joined_planes()
    expected = sum(p.area() for p in gdstk.boolean([gdstk.Polygon(pts)], [], "or"))
    assert expected == pytest.approx(2 * (50 * 50 - N * N * HOLE * HOLE))
    assert sum(p.area for p in shapely_parts(pts)) == pytest.approx(expected)


def test_measured_and_filled():
    cell = gdstk.Cell("plane")
    cell.add(gdstk.Polygon(joined_planes(), layer=10))
    measured = simplify.ground_plane_holes(cell, [(10, 0)], mincount=20)
    assert {size: len(holes) for size, holes in measured[(10, 0)]["repeated"].items()} == {(HOLE, HOLE): 2 * N * N}
    lib, _ = simplify.fill_ground_plane_holes(cell, [(10, 0)], mincount=20)
    filled = sum(p.area() for p in lib.top_level()[0].polygons)
    assert filled == pytest.approx(2 * 50 * 50)


def test_area_check_warns_when_metal_is_lost(monkeypatch, capsys):
    cell = gdstk.Cell("plane")
    cell.add(gdstk.Polygon(joined_planes(), layer=10))
    simplify.ground_plane_holes(cell, [(10, 0)], mincount=20)
    assert "WARNING" not in capsys.readouterr().out

    def old_filter(pts):                # the reading before the fix: only the Polygon items of make_valid()
        fixed = shapely.make_valid(Polygon(pts))
        return [g for g in getattr(fixed, "geoms", [fixed]) if g.geom_type == "Polygon" and g.area > 0]
    monkeypatch.setattr(gds_geometry_utils, "shapely_parts", old_filter)
    simplify.ground_plane_holes(cell, [(10, 0)], mincount=20)
    assert "WARNING: Layer 10:0: merged area" in capsys.readouterr().out
