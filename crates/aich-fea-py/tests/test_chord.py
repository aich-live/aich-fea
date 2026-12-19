"""Check chord sway against successive linear load cases.
Run directly to include the large scaling grids and print wall times.
"""
import sys
from math import isclose
from pathlib import Path
from time import perf_counter

from aich_fea import pdelta, solve

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools/parity"))
from models import building


def distance(a, b):
    error = max(abs(x-y) for u, v in zip(a, b) for x, y in zip(u, v))
    return error / max(abs(x) for v in b for x in v)


def iterate(frame, columns_only=False):
    """Apply equal and opposite P times drift / length at each chord's ends."""
    case = frame["cases"][0]
    u = solve(frame)[0]["displacements"]
    for step in range(1, 61):
        loads = {i: f.copy() for i, f in case["nodal"]}
        for member in frame["members"]:
            i, j = member["nodes"]
            a, b = (frame["nodes"][n]["xyz"] for n in (i, j))
            axis, = [k for k in range(3) if a[k] != b[k]]
            if columns_only and axis != 1:
                continue
            length = b[axis] - a[axis]
            ea = frame["materials"][member["material"]]["e"] * frame["sections"][member["section"]]["a"]
            compression = ea * (u[i][axis] - u[j][axis]) / length
            for k in range(3):
                if k != axis:
                    shear = compression * (u[j][k] - u[i][k]) / length
                    loads.setdefault(i, [0.] * 6)[k] -= shear
                    loads[j][k] += shear
        updated = dict(frame, cases=[dict(case, nodal=list(loads.items()))])
        v = solve(updated)[0]["displacements"]
        if distance(u, v) < 1e-9:
            return v, step + 1
        u = v
    raise AssertionError("storey shear iteration did not converge")


def columns(frame):
    def select(member):
        i, j = member["nodes"]
        if frame["nodes"][i]["xyz"][1] == frame["nodes"][j]["xyz"][1]:
            return dict(member, geometric=False)
        return member

    return dict(frame, members=[select(m) for m in frame["members"]])


def check(frame, columns_only, levels, scale):
    model = columns(frame) if columns_only else frame
    start = perf_counter()
    actual = pdelta(model, chord_only=True)[0]["displacements"]
    middle = perf_counter()
    expected, calls = iterate(frame, columns_only)
    end = perf_counter()
    error = distance(actual, expected)
    print(levels, scale, columns_only, middle-start, end-middle, calls, error, flush=True)
    assert error < 1e-6
    for a, b in zip(actual[25:], expected[25:]):
        for k in (0, 2):
            assert isclose(a[k], b[k], rel_tol=1e-6)
    return actual


def compare(levels, scale=1.):
    frame = building(levels)
    for _, force in frame["cases"][0]["nodal"]:
        force[:] = [x * scale for x in force]
    for columns_only in (False, True):
        check(frame, columns_only, levels, scale)


def test_axially_loaded_beams():
    frame = building(2)
    # Compress the top floor beams and load one corner vertically.
    for i, force in frame["cases"][0]["nodal"]:
        if i >= 50:
            force[0] += (2 - i % 5) * 100
        if i == 50:
            force[1] -= 200
    selected = columns(frame)
    linear = solve(frame)[0]
    assert max(abs(r["ends"][0][0]) for m, r in zip(selected["members"], linear["members"])
               if m.get("geometric") is False) > 100
    actual = check(frame, True, 2, 1.)
    assert distance(actual, pdelta(frame, chord_only=True)[0]["displacements"]) > 1e-6
    assert distance(pdelta(selected)[0]["displacements"], pdelta(frame)[0]["displacements"]) > 1e-6


def test_frames():
    for levels in (1, 5, 20):
        compare(levels)


def test_amplification():
    # AISC, Design for Stability using the 2010 AISC Specification, p. 42,
    # Example 1 (LRFD). Represent Rm by scaling equivalent gravity.
    h, gravity, lateral, drift, rm = 13.5 * 12, 5250., 195., .703, .85
    k = lateral / drift
    theta = gravity / (rm * k * h)
    frame = building(1, width=1)
    frame["nodes"][1]["xyz"][1] = h
    frame["materials"][0].update(e=29000., g=11200.)
    inertia = k * h**3 / (3 * frame["materials"][0]["e"])
    frame["sections"][0].update(a=500., iy=inertia, iz=inertia, j=inertia)
    frame["cases"][0]["nodal"] = [[1, [lateral, -gravity/rm, 0., 0., 0., 0.]]]
    frame["pdelta"] = {"chord_only": True}
    result = pdelta(frame)[0]
    assert isclose(result["displacements"][1][0], drift / (1-theta), rel_tol=1e-10)
    stations = result["members"][0]["stations"]
    assert isclose(stations[1]["forces"][5], stations[0]["forces"][5] / 2, rel_tol=1e-10)
    assert pdelta(frame, chord_only=False) == pdelta(dict(frame, pdelta={}))
    assert frame["pdelta"]["chord_only"]


if __name__ == "__main__":
    test_amplification()
    test_frames()
    compare(80)
    for size in (332, 1332):
        compare(size, (20 / size)**3)
