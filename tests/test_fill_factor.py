# Fill factor of merged vias: the fraction of a merged via shape that is real via metal (original via area /
# merged area). It is stored on each merged via polygon as a GDS property (gds_geometry_utils.FILL_FACTOR_ATTRIBUTE,
# value "fill_factor=0.2770"), for gds2palace's settings['fill_factor_correction']. It survives the later steps of
# gds_prepare_for_EM and run_simplify, and a second run over a prepared file.

import gdstk
import numpy as np
import pytest

from conftest import run_tool, write_gds
from gds_geometry_utils import FILL_FACTOR_ATTRIBUTE, get_fill_factor, set_fill_factor
from gds_prepare_for_EM import merge_via_array_by_metal_overlap
from gds_simplify_for_em import run_simplify

METAL = np.array([(-1, -1), (12, -1), (12, 12), (-1, 12)], float)


def via_array(x0, y0, n, size=0.5, pitch=1.0):
    return [np.array([(x0 + i * pitch, y0 + j * pitch), (x0 + i * pitch + size, y0 + j * pitch),
                      (x0 + i * pitch + size, y0 + j * pitch + size), (x0 + i * pitch, y0 + j * pitch + size)])
            for i in range(n) for j in range(n)]


def test_property_round_trip(tmp_path):
    p = set_fill_factor(gdstk.rectangle((0, 0), (1, 1), layer=133), 0.177)
    assert p.get_gds_property(FILL_FACTOR_ATTRIBUTE) == "fill_factor=0.1770"
    lib = gdstk.Library()
    lib.new_cell("TOP").add(p)
    lib.write_gds(tmp_path / "ff.gds")
    q = gdstk.read_gds(tmp_path / "ff.gds").cells[0].polygons[0]
    assert get_fill_factor(q) == pytest.approx(0.177)       # the value read back ends with a NUL byte
    assert get_fill_factor(gdstk.rectangle((0, 0), (1, 1))) is None


def test_merge_returns_fill_factors():
    points, fill_factors = merge_via_array_by_metal_overlap(via_array(0, 0, 10), [METAL], [METAL], 0.6,
                                                            return_fill_factors=True)
    assert len(points) == len(fill_factors) == 1
    assert fill_factors[0] == pytest.approx(100 * 0.25 / 9.5 ** 2)
    # without return_fill_factors: point arrays only, as before
    assert len(merge_via_array_by_metal_overlap(via_array(0, 0, 10), [METAL], [METAL], 0.6)) == 1


def test_stored_fill_factor_weights_a_merged_via():
    """a via merged before (fill factor 0.25) counts with a quarter of its area"""
    block = np.array([(0, 0), (4.5, 0), (4.5, 9.5), (0, 9.5)], float)          # 5 x 10 vias merged before
    vias = [block] + [v for v in via_array(0, 0, 10) if v[0, 0] >= 5]
    weights = [50 * 0.25 / (4.5 * 9.5)] + [None] * 50
    points, fill_factors = merge_via_array_by_metal_overlap(vias, [METAL], [METAL], 0.6, fill_factors=weights,
                                                            return_fill_factors=True)
    assert fill_factors == [pytest.approx(100 * 0.25 / 9.5 ** 2)]


def test_unmatched_via_keeps_its_own():
    lonely = np.array([(20, 20), (20.5, 20), (20.5, 20.5), (20, 20.5)], float)   # no metal
    points, fill_factors = merge_via_array_by_metal_overlap(
        via_array(0, 0, 2) + [lonely, lonely + 5], [METAL], [METAL], 0.6, keep_unmatched=True,
        fill_factors=[None] * 4 + [0.5, None], return_fill_factors=True)
    assert fill_factors[-2:] == [0.5, None]


def layout(path):
    """Metal4 and Metal5 plate, Via4 array of 10 x 10 vias: via area 25, merged area 9.5 x 9.5"""
    shapes = [(50, 0, (-1, -1, 12, 12)), (67, 0, (-1, -1, 12, 12))]
    shapes += [(66, 0, (v[0, 0], v[0, 1], v[2, 0], v[2, 1])) for v in via_array(0, 0, 10)]
    write_gds(path, {"TOP": shapes})


def via_metal(path, layer=66):
    top = max(gdstk.read_gds(path).top_level(), key=lambda c: len(c.polygons))
    vias = [p for p in top.polygons if p.layer == layer]
    assert vias and all(get_fill_factor(p) is not None for p in vias)
    return sum(get_fill_factor(p) * abs(p.area()) for p in vias)


def test_gds_prepare_stores_fill_factor(tmp_path):
    layout(tmp_path / "in.gds")
    result = run_tool("gds_prepare_for_EM", tmp_path / "in.gds", tmp_path / "once.gds")
    assert result.returncode == 0, result.stdout[-2000:] + result.stderr[-2000:]
    assert "fill factor 0.277" in result.stdout
    assert via_metal(tmp_path / "once.gds") == pytest.approx(25, rel=1e-3)
    # a second run keeps it: the merged vias count with their fill factor
    result = run_tool("gds_prepare_for_EM", tmp_path / "once.gds", tmp_path / "twice.gds")
    assert result.returncode == 0, result.stdout[-2000:] + result.stderr[-2000:]
    assert via_metal(tmp_path / "twice.gds") == pytest.approx(25, rel=1e-3)


def test_run_simplify_stores_fill_factor(tmp_path):
    layout(tmp_path / "in.gds")
    run_simplify(str(tmp_path / "in.gds"), [50, 67], str(tmp_path / "out.gds"), do_merge=True,
                 via_layers=[(66, [67], [50])], via_merge_size=0.6)
    assert via_metal(tmp_path / "out.gds") == pytest.approx(25, rel=1e-3)


def test_duplicate_and_overlapping_vias_count_once():
    vias = via_array(0, 0, 10)
    twice = vias + [v[::-1].copy() for v in vias[:30]]                    # drawn twice, other vertex order
    bar = np.array([(0, 0), (0.5, 0), (0.5, 1.5), (0, 1.5)], float)       # overlaps the vias at (0, 0) and (0, 1)
    _, fill_factors = merge_via_array_by_metal_overlap(twice + [bar], [METAL], [METAL], 0.6, return_fill_factors=True)
    assert fill_factors == [pytest.approx((100 * 0.25 + 0.25) / 9.5 ** 2)]
