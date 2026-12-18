"""Closed forms and cross-solver checks for generated surfaces.
All closed forms use zero Poisson ratio to isolate the target response.
"""
import sys
from pathlib import Path

import pytest

from aich_fea import mesh, solve
from aich_fea.compat import FEModel3D

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools/parity"))
from building_surfaces import building, compare, mat


def model(size, thickness, **shape):
    return dict(nodes=[], members=[], sections=[], cases=[dict(name="P")],
                materials=[dict(e=3e7, g=1.5e7, nu=0., density=0.)],
                meshes=[dict(size=size, thickness=thickness, material=0, axis=2, shape=shape)])


def check(label, actual, exact, tol):
    error = abs(actual/exact-1)
    print(label, "relative", error)
    assert error < tol


def test_wall():
    m = mesh(model(.125, .2, kind="wall", width=2, height=6, levels=[3], fixed_base=True))
    top = [i for i, n in enumerate(m["nodes"]) if n["xyz"][1] == 6]
    m["cases"][0]["nodal"] = [(i, [1/len(top), 0, 0, 0, 0, 0]) for i in top]
    s, = solve(m)
    drift = sum(s["displacements"][i][0] for i in top)/len(top)
    exact = 6**3/(3*3e7*.2*2**3/12) + 6/(5/6*1.5e7*.2*2)
    check("wall", drift, exact, .015)
    assert len(s["surfaces"]) == 2
    for cut in s["surfaces"]:
        assert cut["storey"]["shear"] == pytest.approx(1.)
        assert cut["storey"]["moment"] == pytest.approx(6-cut["level"])


def test_winkler_strip():
    # EI per unit width = 20, ks = 80, decay constant = 1.
    m = mesh(model(.1, .02, kind="mat", width=16, depth=.1, ks=80))
    centre = [i for i, n in enumerate(m["nodes"]) if n["xyz"][0] == 8]
    assert len(centre) == 2
    m["cases"][0]["nodal"] = [(i, [0, -.05, 0, 0, 0, 0]) for i in centre]
    s, = solve(m)
    check("strip", -s["displacements"][centre[0]][1], 1/160, .004)
    assert sum(r[1] for r in s["reactions"]) == pytest.approx(.1)


def test_pressurized_ring():
    m = mesh(model(.2, .02, kind="cylinder", radius=1, height=.2, segments=96))
    assert len(m["nodes"]) == 192
    for n in m["nodes"]:
        x, y, z = n["xyz"]
        n["fixed"][:3] = [z == 0 and y > .9999, z == 0 and abs(x) > .9999, True]
    m["cases"][0]["pressures"] = [(i, [1]*4) for i in range(96)]
    s, = solve(m)
    check("ring", s["displacements"][0][0], 1/(3e7*.02), .002)


def test_contact_and_refinement():
    m = FEModel3D()
    m.add_material("M", 3e7, 1.5e7, 0., 0.)
    m.add_mat_foundation("A", 1., 4, 4, .3, "M", 10000.)
    a = m.mats["A"]
    a.add_mat_pt_load((.8, 2.), "FY", -100.)
    m.analyze()
    assert any(abs(n.X-.8-1/3) < 1e-10 for n in a.nodes.values())
    assert a.soil_pressure(.8, 2.) > 0.
    assert a.soil_pressure(4., 2.) == 0.
    assert sum(n.RxnFY["Combo 1"] for n in a.nodes.values()) == pytest.approx(100.)
    assert any(abs(e.moment()[0, 0]) > 0 for e in a.elements.values())


def test_polygon():
    m = mesh(model(1., .1, kind="polygon", vertices=[[0, 0], [4, 0], [3, 3], [0, 3]],
                   openings=[[1, 1, 1, 1]]))
    area = 0.
    for s in m["shells"]:
        p = [m["nodes"][i]["xyz"] for i in s["nodes"]]
        area += sum(a[0]*b[1]-a[1]*b[0] for a, b in zip(p, p[1:]+p[:1]))/2
    assert area == pytest.approx(9.5)


def test_reference():
    assert compare(building, 2) < .03
    assert compare(mat, 6) < .05


def test_named_wall():
    m = FEModel3D()
    m.add_material("M", 3e7, 1.5e7, 0., 0.)
    m.add_node("roof", 0., 6., 2.)
    m.add_shear_wall("W", .5, 4., 6., .2, "M", plane="YZ")
    w = m.shear_walls["W"]
    w.add_support()
    w.add_story("low", 3.)
    w.add_axial("low", 2.)
    w.add_story("high", 6.)
    w.add_opening("door", 1., 0., 2., 2.)
    w.add_shear("high", 1.)
    w.connect_floor("high", "roof")
    m.analyze()
    base, mid = w.results["Combo 1"]
    assert len(base["piers"]) == 2
    assert base["storey"]["axial"] == pytest.approx(2.)
    assert mid["storey"]["moment"] == pytest.approx(3.)


def test_named_meshes():
    m = FEModel3D()
    m.add_material("M", 3e7, 1.5e7, 0., 0.)
    m.add_annulus_mesh("A", 1., 2., 1., .1, "M")
    m.add_cylinder_mesh("C", 1., 2., 1., .1, "M", num_elements=13)
    for item in m.meshes.values():
        item.generate()
        assert len(item.elements) == 13
    assert len(m.nodes) == 39


def test_linear_ignores_contact():
    def settle(method, **kw):
        m = FEModel3D()
        m.add_material("M", 3e7, 1.25e7, .2, 0.)
        m.add_mat_foundation("A", 1., 12, 12, .5, "M", 1e4, **kw)
        m.mats["A"].generate()
        joints = {(n.X, n.Z): n for n in m.nodes.values()}
        for (x, z), n in joints.items():
            m.def_support(n.name, x == z == 0, False, z == 0 and x in (0, 12))
        m.add_node_load(joints[6, 6].name, "FY", -1.)
        getattr(m, method)()
        return [n.DY["Combo 1"] for n in m.nodes.values()]
    assert settle("analyze_linear") == settle("analyze_linear", compression_only=False)
    assert settle("analyze") != settle("analyze_linear")
