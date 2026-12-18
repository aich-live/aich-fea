"""Compare ordered CLI results with public frame analysis results.
Run with the release executable as the first argument.
"""

import json
import subprocess
import sys
from importlib.metadata import version

import numpy as np
from Pynite import FEModel3D
from models import building


def populate(data, m):
    mat, sec = data["materials"][0], data["sections"][0]
    m.add_material("M", mat["e"], mat["g"], mat["nu"], mat["density"])
    m.add_section("S", sec["a"], sec["iy"], sec["iz"], sec["j"])
    for i, node in enumerate(data["nodes"]):
        m.add_node(str(i), *node["xyz"])
        m.def_support(str(i), *node["fixed"])
    for i, e in enumerate(data["members"]):
        m.add_member(str(i), *map(str, e["nodes"]), "M", "S")
    case = data["cases"][0]
    for n, force in case["nodal"]:
        for direction, v in zip(["FX","FY","FZ","MX","MY","MZ"], force):
            if v:
                m.add_node_load(str(n), direction, v, case["name"])
    for q in case["loads"]:
        for i, axis in enumerate("XYZ" if q.get("global") else "xyz"):
            args = (str(q["member"]), "F"+axis, q["force"][i])
            if "end" in q:
                m.add_member_dist_load(*args, q["end_force"][i], q["start"], q["end"], case["name"])
            else:
                m.add_member_pt_load(*args, q["start"], case["name"])
    m.add_load_combo("C", {case["name"]: 1})
    return m


def reference(data, analysis="linear", factory=FEModel3D):
    m = populate(data, factory())
    if analysis == "modal":
        m.add_member_self_weight("FY", -1, "weight")
        m.add_load_combo("mass", {"weight": 1})
        m.analyze_modal(num_modes=data["modes"], mass_combo_name="mass")
    elif analysis == "pdelta":
        m.analyze_PDelta()
    else:
        m.analyze_linear()
    return m


def cli(data, analysis="linear"):
    result = subprocess.run([sys.argv[1], "--analysis", analysis], input=json.dumps(data).encode(),
                            stdout=subprocess.PIPE, check=True)
    results = json.loads(result.stdout)
    return results if analysis == "modal" else results[0]


def equilibrium(data, r):
    total = np.zeros(6)

    def add(x, f):
        total[:len(f)] += f
        total[3:] += np.cross(x, f[:3])

    xyz = np.array([n["xyz"] for n in data["nodes"]])
    for x, f in zip(xyz, r["reactions"]):
        add(x, f)
    case = data["cases"][0]
    for n, f in case["nodal"]:
        add(xyz[n], f)
    for q in case["loads"]:
        member = data["members"][q["member"]]
        a, b = xyz[member["nodes"]]
        x = (b-a)/np.linalg.norm(b-a)
        z = np.cross(x, member["reference"])
        z /= np.linalg.norm(z)
        axes = np.eye(3) if q.get("global") else np.array([x, np.cross(z,x), z])
        start = a+x*q["start"]
        f = q["force"] @ axes
        if "end" in q:
            length = q["end"]-q["start"]
            add(start+x*length/3, f*length/2)
            add(start+x*length*2/3, (q["end_force"] @ axes)*length/2)
        else:
            add(start, f)
    np.testing.assert_allclose(total, 0, atol=1e-7)
    np.testing.assert_allclose(r["residual"], 0, atol=1e-7)


def compare(data, analysis="linear"):
    result = cli(data, analysis)
    m = reference(data, analysis)
    if analysis == "linear":
        equilibrium(data, result)
    elif analysis == "modal":
        freq = np.array([mode["frequency"] for mode in result])
        return np.max(np.abs(freq/m.frequencies - 1))

    def nodes(keys):
        return np.array([[getattr(m.nodes[str(i)], k)["C"] for k in keys] for i in range(len(m.nodes))])

    if "pdelta" in data:
        expected_u = nodes("DX DY DZ RX RY RZ".split())
        np.testing.assert_allclose(result["displacements"], expected_u, rtol=1e-6, atol=0)
        free = expected_u != 0
        return np.max(np.abs(np.array(result["displacements"])[free]/expected_u[free]-1))

    expected = [nodes("DX DY DZ RX RY RZ".split()), nodes("RxnFX RxnFY RxnFZ RxnMX RxnMY RxnMZ".split()),
                np.array([m.members[str(i)].f("C").reshape(2,6) for i in range(len(m.members))])]
    actual = [result["displacements"], result["reactions"], [e["ends"] for e in result["members"]]]
    errors = []
    for a, b in zip(actual, expected):
        delta = np.abs(a-b)
        if np.any(delta[b == 0] != 0):
            raise ValueError("nonzero result for zero reference")
        errors.append(np.max(delta[b != 0]/np.abs(b[b != 0])))
    return errors


if __name__ == "__main__":
    if version("PyNiteFEA") != "3.2.0":
        raise RuntimeError("requires PyNiteFEA 3.2.0")
    errors = np.array([compare(building(1+i%2, 2, i)) for i in range(24)])
    print(len(errors), "models, maxima by field", errors.max(axis=0), "overall", errors.max())
    if not errors.max() <= 1e-9:
        sys.exit(1)

    second, modal, single = [], [], []
    for i in range(24):
        data = building(1+i%2, 2, i)
        data["modes"] = 4
        data["pdelta"] = dict(max_iterations=1, tolerance=1.0)
        single.append(compare(data, "pdelta"))
        del data["pdelta"]
        case = data["cases"][0]
        case["loads"] = []
        for _, force in case["nodal"]:
            force[:] = [v*0.01 for v in force]
        second.append(compare(data, "pdelta"))
        modal.append(compare(data, "modal"))
    print(len(single), "one-update displacements", max(single))
    print(len(second), "pdelta", np.max(second, axis=0), "modal", max(modal))
    if not max(np.max(second), max(modal)) <= 1e-6:
        sys.exit(1)
