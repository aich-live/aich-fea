"""Compare reversed wind on crossed braces and uplift on a spring seat.
Use the iterative static entry point on both models.
"""
import numpy as np
import pytest
from Pynite import FEModel3D as Reference

from aich_fea.compat import FEModel3D


def frame(factory, kind, second, factors=(1, -1)):
    m = factory()
    m.add_material("m", 2e8, 8e7, .25, 0)
    m.add_section("s", .01, .0001, .0001, .0002)
    for name, x, y in (("A", 0, 0), ("B", 4, 0), ("C", 0, 3), ("D", 4, 3)):
        m.add_node(name, x, y, 0)
        m.def_support(name, *([True]*6 if y == 0 else [False, False, True, True, True, False]))
    for name in ("AC", "BD", "CD"):
        m.add_member(name, *name, "m", "s")
    if kind == "seat":
        m.def_support_spring("C", "DY", 1e6, "-")
        m.add_node_load("C", "FY", 1)
    else:
        for name in ("AD", "BC"):
            if kind == "link":
                m.add_spring(name, *name, 1e5, tension_only=True)
            else:
                m.add_member(name, *name, "m", "s", tension_only=kind == "tie", comp_only=kind == "strut")
        m.add_node_load("C", "FX", 1)
    for k in factors:
        m.add_load_combo(str(k), {"Case 1": k})
    (m.analyze_PDelta if second else m.analyze)()
    return np.array([getattr(n, key)[case] for n in m.nodes.values()
                     for case in map(str, factors) for key in ("DX", "DY", "RxnFX", "RxnFY")])


@pytest.mark.parametrize("kind", ["seat", "link", "tie", "strut"])
@pytest.mark.parametrize("second", [False, True])
def test_reverse(kind, second):
    actual = frame(FEModel3D, kind, second)
    # The reference reports every seat reaction with the last combination's contact state.
    if kind == "seat":
        rows = [frame(Reference, kind, second, (k,)).reshape(4, 4) for k in (1, -1)]
        expected = np.column_stack(rows).flatten()
        assert abs(actual[19]) < 1e-10 and actual[23] > 0
    else:
        expected = frame(Reference, kind, second)
    print("absolute", kind, second, np.max(abs(actual-expected)))
    np.testing.assert_allclose(actual, expected, rtol=1e-6, atol=1e-9)


def test_elastic_section():
    m = FEModel3D()
    m.add_material("m", 1, 1, 0, 0, fy=1)
    m.add_steel_section("IPE200")
    assert m.sections["IPE200"]["a"] == 2848
    m.add_steel_section("custom", 1, 1, 1, 1, 2, 2, "m")
    m.add_node("A", 0, 0, 0)
    m.add_node("B", 1, 0, 0)
    m.def_support("A", *([True]*6))
    m.add_member("AB", "A", "B", "m", "custom", shear_areas=(2, 4))
    m.add_node_load("B", "FY", 1)
    m.analyze()
    assert m.members["AB"].deflection("dy", .5) == pytest.approx(5/48 + .25)
