"""Compare public methods on identical frames through independent solvers.
Run with pytest -s to report the maximum errors per model.
"""
import sys
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pytest
from Pynite import FEModel3D as Reference

from aich_fea import Model, modal, pdelta, solve
from aich_fea.compat import FEModel3D

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools/parity"))
from compare import building, reference

assert version("PyNiteFEA") == "3.2.0"
FIELDS = "DX DY DZ RX RY RZ RxnFX RxnFY RxnFZ RxnMX RxnMY RxnMZ".split()
METHODS = {"axial": [None], "torque": [None], "shear": ["Fy", "Fz"],
           "moment": ["My", "Mz"], "deflection": ["dx", "dy", "dz"]}


def values(member, combo):
    for method, directions in METHODS.items():
        for direction in directions:
            args = [direction] if direction else []
            for fraction in (0., .31, .75, 1.):
                yield getattr(member, method)(*args, member.L()*fraction, combo)
            for prefix in ("max_", "min_"):
                yield getattr(member, prefix+method)(*args, combo)


def error(a, b, tol, atol=0.):
    a, b = np.asarray(a), np.asarray(b)
    mask = np.abs(b) > atol
    np.testing.assert_allclose(a[mask], b[mask], rtol=tol, atol=0.)
    np.testing.assert_allclose(a[~mask], b[~mask], rtol=0., atol=atol)
    return np.max(np.abs((a[mask]-b[mask])/b[mask]), initial=0.)


def compare(a, b, combo, tol):
    nodes, members, stiffness = [], [], []
    for name, node in a.nodes.items():
        other = b.nodes[name]
        assert node.ID == other.ID
        row = lambda n: [getattr(n, key)[combo] for key in FIELDS]
        nodes.append(error(row(node), row(other), tol))
    for name, member in a.members.items():
        other = b.members[name]
        stiffness.append(error(member.Ke(), other.Ke(), tol, 1e-10))
        members.append(error(list(values(member, combo)), list(values(other, combo)), tol, 1e-12))
    return max(nodes), max(members), max(stiffness)


@pytest.mark.parametrize("analysis", ["linear", "pdelta", "modal"])
@pytest.mark.parametrize("seed", range(24))
def test_generated(seed, analysis):
    data = building(1+seed%2, 2, seed)
    data["modes"] = 4
    actual = reference(data, analysis, FEModel3D)
    expected = reference(data, analysis)
    if analysis == "modal":
        errors = [error(actual.frequencies, expected.frequencies, 1e-9)]
    else:
        errors = compare(actual, expected, "C", 1e-9 if analysis == "linear" else 1e-6)
    print("errors", analysis, seed, *map(float, errors))


def detailed(factory):
    model = factory()
    model.add_material("steel", 2e8, 8e7, .25, 78)
    model.add_section("s", .02, .0003, .0004, .0002)
    for i in range(3):
        model.add_node(str(i), 4*i, i%2, i)
    for node in ("0", "2"):
        model.def_support(node, *([True]*6))
    for i in range(2):
        model.add_member(str(i), str(i), str(i+1), "steel", "s", rotation=27)
    model.def_releases("0", Rzj=True)
    model.add_member_pt_load("0", "FY", -2., 1.5, "P")
    model.add_member_dist_load("1", "Fz", -4., 2., .5, 3., "Q")
    model.add_node_load("1", "MX", 3., "Q")
    for k in (1., 2.):
        model.add_load_combo(str(k), {"P": k, "Q": .6})
    model.analyze_linear()
    return model


def test_details():
    actual, expected = detailed(FEModel3D), detailed(Reference)
    for combo in ("1.0", "2.0"):
        print("errors linear detailed", *map(float, compare(actual, expected, combo, 1e-9)))


def test_native():
    data = Model(**building(1, 2))
    assert solve(data)[0]["name"] == "Case 1"
    assert pdelta(data)[0]["members"]
    assert len(modal(data, 2)) == 2
    with pytest.raises(ValueError):
        solve({})
    with pytest.raises(NotImplementedError, match="tension_only"):
        FEModel3D().add_member("a", "i", "j", "m", "s", tension_only=True)


def test_default_combination_and_vertical_axis():
    def column(factory):
        m = factory()
        m.add_material("m", 2e8, 8e7, .25, 78)
        m.add_section("s", .02, .0003, .0004, .0002)
        m.add_node("a", 0, 0, 0)
        m.add_node("b", 0, 3, 0)
        m.def_support("a", *([True]*6))
        m.add_member("ab", "a", "b", "m", "s")
        for key, load in zip("FX FY FZ MX MY MZ".split(), range(1, 7)):
            m.add_node_load("b", key, load)
        m.analyze_linear()
        return m

    print("errors linear column", *map(float, compare(column(FEModel3D), column(Reference), "Combo 1", 1e-9)))


def test_intermediate_node():
    frame = detailed(FEModel3D)
    frame.add_node("joint", 2., .5, .5)
    expected = detailed(Reference)
    expected.add_node("joint", 2., .5, .5)
    for model in (frame, expected):
        model.analyze_linear()
    for combo in ("1.0", "2.0"):
        assert error([frame.nodes["joint"].DY[combo]], [expected.nodes["joint"].DY[combo]], 1e-9) < 1e-9


def test_building():
    def beam(factory):
        m = factory()
        m.add_material("m", 1200., 500., .2, 4.)
        m.add_section("s", 2., 1., 1., 1.)
        for i in range(3):
            m.add_node(str(i), float(i), 0., 0.)
        m.add_member("b", "0", "2", "m", "s")
        m.def_support("0", *([True]*6))
        m.def_support("2", *([True]*6))
        m.def_node_disp("2", "DY", -.01)
        m.add_member_self_weight("FY", -1.)
        m.add_node_load("1", "FY", -3.)
        m.analyze_linear()
        return m

    ref, facade = beam(Reference), beam(FEModel3D)
    model = dict(nodes=[dict(xyz=[i, 0, 0], fixed=[i != 1]*6) for i in range(3)],
                 members=[dict(nodes=[0, 2], material=0, section=0)],
                 materials=[dict(e=1200., g=500., nu=.2, density=4.)],
                 sections=[dict(a=2., iy=1., iz=1., j=1.)])
    model["cases"] = [dict(name="G", gravity=[0., -1., 0.], enforced=[[2, 1, -.01]],
                           nodal=[[1, [0., -3., 0., 0., 0., 0.]]])]
    result = solve(model)[0]
    combo = "Combo 1"
    def values_at_nodes(m):
        return [m.nodes["1"].DY[combo], m.nodes["0"].RxnFY[combo], m.nodes["2"].RxnFY[combo]]
    native = [result["displacements"][1][1], result["reactions"][0][1], result["reactions"][2][1]]
    expected = values_at_nodes(ref)
    print("errors building", error(native, expected, 1e-9), error(values_at_nodes(facade), expected, 1e-9))
    for x in (.5, 1.5):
        error([facade.members["b"].moment("Mz", x)], [ref.members["b"].moment("Mz", x)], 1e-9)
