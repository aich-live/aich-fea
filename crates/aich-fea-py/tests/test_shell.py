"""Check surface displacement parity and opening topology.
The plate formulations differ, so use table tests for absolute accuracy.
"""
import sys
from pathlib import Path

import pytest

from aich_fea.compat import FEModel3D

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools/parity"))
from surfaces import compare


@pytest.mark.parametrize("kind", ["Quad", "Rect"])
def test_panel(kind):
    assert compare(12, kind) < .05
    assert compare(6, kind, wall=True) < .02


def test_opening():
    model = FEModel3D()
    model.add_material("M", 10., 4., .25, 1.)
    key = model.add_rectangle_mesh("grid", 1., 4., 4., .1, "M")
    mesh = model.meshes[key]
    mesh.add_rect_opening("hole", 1., 1., 2., 2.)
    mesh.generate()
    assert len(mesh.nodes) == 24
    assert len(model.quads) == 12
    for name in mesh.nodes:
        model.def_support(name, *([True]*6))
    for name in mesh.elements:
        model.add_quad_surface_pressure(name, [0., 2., 2., 0.])
    model.analyze_linear()
    assert sum(n.RxnFZ["Combo 1"] for n in mesh.nodes.values()) == pytest.approx(-12)
    assert next(iter(model.quads.values())).moment().shape == (3, 1)
