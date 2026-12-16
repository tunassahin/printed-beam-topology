import numpy as np
import pytest

import beamstudy as b


def test_q4_element_has_three_rigid_modes_and_is_symmetric():
    ke = b.q4_ke(0.3)
    assert np.allclose(ke, ke.T)
    assert (np.abs(np.linalg.eigvalsh(ke)) < 1e-10).sum() == 3


def test_uniaxial_tension_patch_test():
    g = b.Grid(40, 8, 0.25)
    E = 1000.0
    fixed = [2 * g.node(0, iy) for iy in range(9)] + [2 * g.node(0, 8) + 1]
    f = np.zeros(g.ndof)
    for iy in range(9):
        f[2 * g.node(40, iy)] = (0.5 if iy in (0, 8) else 1.0) / 8
    u = b.solve(g, np.full(320, E), np.array(fixed), f, nu=0.3)
    s = b.element_stress(g, u, E, 0.3)
    assert np.allclose(s, 0.5, rtol=1e-9)


def test_solid_bar_matches_timoshenko_beam_theory():
    res, _ = b.analyse("A", b.design_solid(), e=0.5)
    k_beam = 1 / b.timoshenko_3pb(b.SPAN_AREA / b.SPAN)
    assert res.k_N_per_mm == pytest.approx(k_beam, rel=0.01)


@pytest.mark.parametrize("make", [b.design_solid, b.design_vierendeel, b.design_truss])
def test_every_design_uses_the_same_material(make):
    g = make()
    assert b.span_area(g) == pytest.approx(b.SPAN_AREA, rel=1e-3)
    assert g.area == pytest.approx(b.SPAN_AREA + b.tabs().area, rel=1e-3)
    assert g.is_valid


def test_topology_optimisation_keeps_volume_and_symmetry():
    rho = b.topopt(e=1.0, iters=40)
    assert rho.mean() == pytest.approx(b.VF, abs=1e-3)
    assert np.allclose(rho, rho[::-1])
    g, _ = b.density_to_geometry(rho, 1.0)
    assert b.span_area(g) == pytest.approx(b.SPAN_AREA, rel=0.02)


def test_shape_matters_more_than_mass():
    k = {n: b.analyse(n, g, e=0.5)[0].k_N_per_mm
         for n, g in [("A", b.design_solid()), ("C", b.design_truss())]}
    assert k["C"] > 4 * k["A"]


def test_stl_export_is_watertight(tmp_path):
    trimesh = pytest.importorskip("trimesh")
    b.extrude_stl(b.design_truss(), str(tmp_path / "c.stl"))
    m = trimesh.load(tmp_path / "c.stl")
    assert m.is_watertight
    assert m.volume == pytest.approx(b.design_truss().area * b.THICK, rel=1e-6)
