"""Compare member matrices and local end forces with the reference package.
Rotations set after construction must change the local axes as in the reference.
"""
import numpy as np
import pytest
from Pynite import FEModel3D as Reference

from aich_fea.compat import FEModel3D


def frame(factory, late):
    m = factory()
    for name, xyz in {"A": (0, 0, 0), "B": (0, 3, 0), "C": (4, 3, 1), "D": (4, 0, 1)}.items():
        m.add_node(name, *xyz)
    m.add_material("S", 200e6, 77e6, .3, 77.)
    m.add_section("W", .01, 2e-5, 8e-5, 1e-6)
    m.add_member("AB", "A", "B", "S", "W", rotation=0 if late else 30)
    m.add_member("BC", "B", "C", "S", "W")
    m.add_member("CD", "C", "D", "S", "W", rotation=15)
    if late:
        m.members["AB"].rotation = 30
    m.def_releases("BC", Ryj=True, Rzj=True)
    m.def_support("A", *[True]*6)
    m.def_support("D", *[True]*6)
    m.add_member_dist_load("BC", "Fy", -5., -3., case="G")
    m.add_member_pt_load("AB", "Fx", 2., 1.5, case="G")
    m.add_node_load("C", "FZ", 4., case="W")
    m.add_load_combo("U", {"G": 1.2, "W": 1.})
    m.analyze_linear()
    return m


@pytest.mark.parametrize("late", [False, True])
def test_member_matrices(late):
    actual, expected = frame(FEModel3D, late), frame(Reference, late)
    for name in ("AB", "BC", "CD"):
        a, e = actual.members[name], expected.members[name]
        for method in ("T", "ke", "Ke"):
            np.testing.assert_allclose(getattr(a, method)(), getattr(e, method)(), rtol=1e-9, atol=1e-6)
        np.testing.assert_allclose(a.f("U"), e.f("U"), rtol=1e-8, atol=1e-8)
