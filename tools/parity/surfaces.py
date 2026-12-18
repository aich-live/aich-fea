"""Compare regular plates and a frame-supported slab on identical grids.
Report construction and linear solution times separately in seconds.
"""
from time import perf_counter

from Pynite import FEModel3D as Reference
from aich_fea.compat import FEModel3D


def panel(factory, n, kind, frame=False, wall=False):
    model = factory()
    model.add_material("M", 3e7, 1.25e7, .2, 0.)
    model.add_section("S", .09, .000675, .000675, .00114)
    add = model.add_plate if kind == "Rect" else model.add_quad
    load = model.add_plate_surface_pressure if kind == "Rect" else model.add_quad_surface_pressure
    for j in range(n+1):
        for i in range(n+1):
            a = j*(n+1)+i
            name = f"N{a}"
            x, y = 10*i/n, 10*j/n
            model.add_node(name, x, 0 if wall else y, y if wall else 0)
            if frame:
                if i in (0, n) and j in (0, n):
                    base = f"B{a}"
                    model.add_node(base, x, y, -3.)
                    model.def_support(base, *([True]*6))
                    model.add_member(f"C{a}", base, name, "M", "S")
            elif wall:
                if j == 0:
                    model.def_support(name, *([True]*6))
                elif j == n:
                    model.add_node_load(name, "FZ", -(.5 if i in (0, n) else 1.)/n)
            else:
                edge = i in (0, n) or j in (0, n)
                model.def_support(name, True, True, edge, False, False, True)
            if i and j:
                key = f"E{a}"
                add(key, f"N{a-n-2}", f"N{a-n-1}", name, f"N{a-1}", .1, "M")
                if not wall:
                    load(key, -1.)
    return model


def compare(n, kind, frame=False, wall=False):
    values = []
    for factory in (FEModel3D, Reference):
        start = perf_counter()
        model = panel(factory, n, kind, frame, wall)
        built = perf_counter()
        model.analyze_linear()
        elapsed = perf_counter()-built
        index = n*(n+1)+n//2 if wall else (n+1)**2//2
        value = model.nodes[f"N{index}"].DZ["Combo 1"]
        print(n, kind, frame, wall, factory.__module__, built-start, elapsed, value, flush=True)
        values.append(value)
    error = abs(values[0]/values[1]-1)
    print("relative displacement error", error, flush=True)
    return error


if __name__ == "__main__":
    compare(12, "Quad", frame=True)
    compare(100, "Rect")
