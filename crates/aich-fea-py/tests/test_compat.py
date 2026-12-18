"""Independent equilibrium and compatibility checks.
Use a unit section and consistent force and length units.
"""
import numpy as np
import pytest

from aich_fea.compat import FEModel3D


def beam():
    model = FEModel3D()
    model.add_node("A", 0., 0., 0.)
    model.add_node("B", 4., 0., 0.)
    model.add_material("E", 100., 40., .25, 1.)
    model.add_section("S", 1., 1., 1., 1.)
    model.add_member("AB", "A", "B", "E", "S")
    model.def_support("A", *([True]*6))
    return model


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
    assert m.rotation("rx", 4.) == pytest.approx(.25)


@pytest.mark.parametrize("analysis", ["analyze", "analyze_linear", "analyze_PDelta"])
def test_combo_filter(analysis):
    model = beam()
    model.add_node_load("B", "FY", -1.)
    for i in (1, 2, 3):
        model.add_load_combo(str(i), {"Case 1": i}, ["service" if i < 3 else "other"])
    getattr(model, analysis)(combo_tags=["service"], sparse=False)
    assert set(model.nodes["B"].DY) == {"1", "2"}
    value, name = model.members["AB"].min_moment("Mz", ["service"])
    assert name == "2"
    assert value == pytest.approx(-8.)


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
