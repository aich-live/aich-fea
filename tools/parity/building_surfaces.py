"""Compare wall-frame drift and central mat settlement.
Both models use identical joints, linear springs and loading.
"""
from time import perf_counter

from Pynite import FEModel3D as Reference
from aich_fea.compat import FEModel3D


def building(m, count):
    m.add_section("S", .09, .000675, .000675, .00114)
    m.add_shear_wall("W", .5, 3, 3*count, .2, "M", ky_mod=1.)
    wall = m.shear_walls["W"]
    wall.add_support()
    for j in range(1, count+1):
        wall.add_story(str(j), 3*j)
    for j in range(1, count+1):
        wall.add_shear(str(j), 1.)
    wall.generate()
    joints = {(n.X, n.Y): n for n in m.nodes.values()}
    m.add_node("C0", 7, 0, 0)
    m.def_support("C0", *([True]*6))
    for j in range(1, count+1):
        m.add_node(f"C{j}", 7, 3*j, 0)
        m.add_member(f"V{j}", f"C{j-1}", f"C{j}", "M", "S")
        m.add_member(f"B{j}", joints[3, 3*j].name, f"C{j}", "M", "S")
    return joints[1.5, 3*count].name, "DX"


def mat(m, count):
    m.add_mat_foundation("A", 1., count, count, .5, "M", 1e4)
    m.mats["A"].generate()
    joints = {(n.X, n.Z): n for n in m.nodes.values()}
    for (x, z), n in joints.items():
        m.def_support(n.name, x == z == 0, False, z == 0 and x in (0, count))
    centre = joints[count/2, count/2]
    m.add_node_load(centre.name, "FY", -1.)
    return centre.name, "DY"


def compare(make, count, method="analyze_linear"):
    values = []
    for factory in (FEModel3D, Reference):
        start = perf_counter()
        m = factory()
        m.add_material("M", 3e7, 1.25e7, .2, 0.)
        node, field = make(m, count)
        if factory is Reference:
            m.load_combos.clear()
        m.add_load_combo("Combo 1", {"Case 1": 1.})
        built = perf_counter()
        getattr(m, method)()
        elapsed = perf_counter()-built
        values.append(getattr(m.nodes[node], field)["Combo 1"])
        print(make.__name__, count, method, factory.__module__, built-start, elapsed, values[-1], flush=True)
    error = abs(values[0]/values[1]-1)
    print("relative displacement error", error, flush=True)
    return error


if __name__ == "__main__":
    compare(building, 6)
    compare(mat, 60)
    compare(mat, 40, "analyze")
