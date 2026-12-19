"""Independent equilibrium and compatibility checks.
Use a unit section and consistent force and length units.
"""
import numpy as np
import pytest

from aich_fea.compat import FEModel3D


def beam(geometric=True):
    model = FEModel3D()
    model.add_node("A", 0., 0., 0.)
    model.add_node("B", 4., 0., 0.)
    model.add_material("E", 100., 40., .25, 1.)
    model.add_section("S", 1., 1., 1., 1.)
    model.add_member("AB", "A", "B", "E", "S", geometric=geometric)
    model.def_support("A", *([True]*6))
    return model


def test_linear_member_in_second_order_analysis():
    model = beam(geometric=False)
    model.add_node("C", 2., 0., 0.)
    model.add_node_load("B", "FX", -2.)
    model.add_node_load("B", "FY", -1.)
    model.analyze_linear()
    moment = model.members["AB"].moment("Mz", 2.)
    model.analyze_PDelta()
    assert model.nodes["B"].DY["Combo 1"] == pytest.approx(-4**3 / 300)
    assert model.members["AB"].moment("Mz", 2.) == pytest.approx(moment)


def test_concentrated_couples(capsys):
    model = beam()
    model.add_member_pt_load("AB", "MZ", 3., 2.)
    model.add_member_pt_load("AB", "Mx", 5., 2.)
    model.analyze_linear(check_statics=True, sparse=False)
    assert "Statics check" in capsys.readouterr().out
    a, b = model.nodes.values()
    assert a.RxnMZ["Combo 1"] == pytest.approx(-3.)
    assert b.DY["Combo 1"] == pytest.approx(3*2*(4-1)/100)
    m = model.members["AB"]
    np.testing.assert_allclose(m.torque_array(3)[1], [-5., 0., 0.], atol=1e-10)
    np.testing.assert_allclose(m.rotation_array("rz", 3)[1], [0., .06, .06], atol=1e-10)
    assert m.rotation_array("rx", 1, x_array=[4.])[1][0] == pytest.approx(.25)


@pytest.mark.parametrize("analysis", ["analyze", "analyze_linear", "analyze_PDelta"])
def test_combo_filter(analysis):
    model = beam()
    model.add_node_load("B", "FY", -1.)
    for i in (1, 2, 3):
        model.add_load_combo(str(i), {"Case 1": i}, ["service" if i < 3 else "other"])
    getattr(model, analysis)(combo_tags=["service"], sparse=False)
    assert set(model.nodes["B"].DY) == {"1", "2"}
    value, name = model.members["AB"].max_moment("Mz", ["service"])
    assert name == "2"
    assert value == pytest.approx(8.)


def test_edit_reindexes():
    model = beam()
    model.add_node("C", 8, 0, 0)
    model.add_member("BC", "B", "C", "E", "S")
    model.add_member_dist_load("BC", "Fy", -1., -1.)
    model.delete_node("A")
    model.def_support("B", *([True]*6))
    model.analyze()
    assert model.nodes["B"].RxnFY["Combo 1"] == pytest.approx(4.)
    model.delete_loads()
    assert model.load_cases == []


def test_pressure(capsys):
    model = FEModel3D()
    model.add_material("E", 100., 40., .25, 1.)
    for i, (x, y) in enumerate([(0, 0), (1, 0), (1, 1), (0, 1)]):
        model.add_node(str(i), x, y, 0)
        model.def_support(str(i), True, True, True, True, True, i != 2)
    model.add_quad("Q", "0", "1", "2", "3", .1, "E")
    model.add_quad_surface_pressure("Q", 2.)
    model.analyze_linear(check_statics=True)
    assert "Applied" in capsys.readouterr().out
    assert sum(n.RxnFZ["Combo 1"] for n in model.nodes.values()) == pytest.approx(-2.)
    face = model.quads["Q"]
    assert face.shear(.2, .5, False).shape == (3, 1)
    np.testing.assert_allclose(face.membrane(local=False), face.membrane())


@pytest.mark.parametrize("pinned", [False, True])
def test_weak_axis_buckling(pinned):
    from aich_fea import buckling

    model = FEModel3D()
    length, e, inertia = 28., 29000.*144, 51.4/12**4
    for i in range(9):
        model.add_node(str(i), 0., length*i/8, 0.)
    model.add_material("E", e, 11200.*144, .3, 0.)
    model.add_section("S", 14.1/144, inertia, 484/12**4, 1.45/12**4)
    model.add_member("M", "0", "8", "E", "S")
    model.def_support("0", True, True, True, not pinned, True, not pinned)
    if pinned:
        model.def_support("8", True, False, True)
    model.add_node_load("8", "FY", -1.)
    data = model._model()
    data["cases"] = list(model.cases.values())
    expected = np.pi**2*e*inertia/(length if pinned else 2*length)**2
    assert buckling(data)[0]["factor"] == pytest.approx(expected, rel=.001)
    model.add_node_load("8", "FY", -1.1*expected)
    with pytest.raises(ValueError, match="Buckling"):
        model.analyze_PDelta()


def test_pdelta_release():
    model = beam()
    model.def_support("B", False, True, True, False, False, True)
    model.def_releases("AB", Rzj=True)
    model.add_member_dist_load("AB", "Fy", -1., -1.)
    model.add_node_load("B", "FX", -1.)
    model.analyze_PDelta()
    assert model.nodes["B"].RxnMZ["Combo 1"] == pytest.approx(0., abs=1e-10)
    assert sum(n.RxnFY["Combo 1"] for n in model.nodes.values()) == pytest.approx(4.)
