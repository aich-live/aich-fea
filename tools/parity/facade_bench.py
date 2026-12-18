"""Time construction and first linear analysis separately.
Compare named frames with the native dictionary entry point on the same grid.
"""
from time import perf_counter

from aich_fea import solve
from aich_fea.compat import FEModel3D
from compare import populate
from models import building
from surfaces import panel


def measure(model, start):
    built = perf_counter()
    model.analyze_linear()
    return built-start, perf_counter()-built


def frame(size):
    data = building(size)
    start = perf_counter()
    result, = solve(data)
    native = perf_counter()-start
    start = perf_counter()
    model = populate(data, FEModel3D())
    build, analysis = measure(model, start)
    if abs(model.nodes["0"].RxnFY["C"]-result["reactions"][0][1]) > 1e-6:
        raise ValueError("reaction mismatch")
    print("frame", size, native, build, analysis, flush=True)


if __name__ == "__main__":
    for levels in (1, 5, 10, 20, 40, 80, 160, 240, 332):
        frame(levels)
    for n in (12, 40, 100):
        start = perf_counter()
        print("plate", n, *measure(panel(FEModel3D, n, "Rect"), start), flush=True)
