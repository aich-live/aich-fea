"""Change only the FEModel3D import to run with the compatibility package.
Report elapsed time for construction and analysis.
"""
from time import perf_counter

from Pynite import FEModel3D

start = perf_counter()
model = FEModel3D()
model.add_node("base", 0, 0, 0)
model.add_node("tip", 2, 0, 0)
model.def_support("base", True, True, True, True, True, True)
model.add_material("m", 210e6, 81e6, .2963, 78)
model.add_section("s", .01, 7e-5, 9e-5, 5e-5)
model.add_member("beam", "base", "tip", "m", "s")
model.add_node_load("tip", "FY", -10)
model.analyze_linear()
print(f"{perf_counter()-start:.6f} s", model.nodes["tip"].DY["Combo 1"])
