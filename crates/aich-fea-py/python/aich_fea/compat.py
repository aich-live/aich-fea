"""Named frame construction and result dictionaries.
Use consistent force and length units, with member rotation in degrees.
"""
from bisect import bisect_left, bisect_right

import numpy as np

from . import modal
from .editing import Combo, Editing, Node
from .elastic import Elastic
from .generators import Generators
from .surfaces import Surfaces
from .member import Member

DOF = "DX DY DZ RX RY RZ".split()
FORCES = "FX FY FZ MX MY MZ".split()
REACTIONS = ["Rxn" + key for key in FORCES]


def unsupported(**options):
    for name, enabled in options.items():
        if enabled:
            raise NotImplementedError(name)


def linear(data):
    # First-order analysis treats one-way supports and members as two-way, as PyNite does.
    for n in data["nodes"]:
        n["support_sign"] = [0]*6
    data["members"] = [dict(m, tension_only=False, compression_only=False) for m in data["members"]]


def vector(direction, value):
    values = [0.] * 3
    values["XYZ".index(direction[1].upper())] = value
    return values


def split_spans(nodes, members):
    """Keep separate section diagrams between successive joints."""
    nodes = list(nodes)
    positions = [node.xyz for node in nodes]
    ordered = [sorted((xyz[i], j) for j, xyz in enumerate(positions)) for i in range(3)]
    for m in members:
        a, b = (positions[i] for i in m.data["nodes"])
        axis = int(np.argmax(np.abs(m.delta)))
        low, high = sorted((a[axis], b[axis]))
        rows = ordered[axis]
        first = bisect_right(rows, (low, len(nodes)))
        last = bisect_left(rows, (high, -1))
        joints = []
        for value, j in rows[first:last]:
            point = positions[j]
            t = (value-a[axis])/m.delta[axis]
            if all(abs(point[i] - a[i] - t*m.delta[i]) < 1e-10*m.L() for i in range(3)):
                joints.append((t*m.L(), j))
        m.parts = []
        if joints and "axial_spring" not in m.data:
            i, j = m.data["nodes"]
            cuts = [(0., i), *sorted(joints), (m.L(), j)]
            for (x, a_id), (y, b_id) in zip(cuts, cuts[1:]):
                m.split(nodes[a_id], nodes[b_id], x, y)


class FEModel3D(Editing, Surfaces, Elastic, Generators):
    def __init__(self):
        self.plates, self.quads, self.meshes = {}, {}, {}
        self.shear_walls, self.mats = {}, {}
        self._queries, self.diaphragms = [], []
        self._surfaces = []
        self.nodes = {}
        self.members = {}
        self.springs = {}
        self.materials = {}
        self.sections = {}
        self.cases = {}
        self.combos = self.load_combos = {}

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        raise NotImplementedError(name)

    def _insert(self, collection, name, item, prefix):
        if not name:
            name = self.unique_name(collection, prefix)
        if name in collection:
            raise NameError(name)
        collection[name] = item
        return name

    def add_node(self, name, X, Y, Z):
        node = Node(name=name, X=X, Y=Y, Z=Z, ID=len(self.nodes), xyz=[X, Y, Z], fixed=[False]*6,
                               springs=[0.]*6, support_sign=[0]*6)
        for key in DOF + REACTIONS:
            setattr(node, key, {})
        node.model = self
        node.NodeLoads, node.contour = [], []
        for key in DOF:
            setattr(node, "Enforced"+key, None)
        node.name = self._insert(self.nodes, name, node, "N")
        return node.name

    def add_material(self, name, E, G, nu, rho, fy=None):
        material = Combo(e=E, g=G, nu=nu, density=rho)
        material.fy, material.E, material.G, material.rho = fy, E, G, rho
        return self._insert(self.materials, name, material, "M")

    def add_section(self, name, A, Iy, Iz, J):
        return self._insert(self.sections, name, dict(a=A, iy=Iy, iz=Iz, j=J), "S")

    def add_member(self, name, i_node, j_node, material_name, section_name, rotation=0.,
                   tension_only=False, comp_only=False, shear_areas=None):
        if i_node not in self.nodes or j_node not in self.nodes:
            unsupported(tension_only=tension_only, comp_only=comp_only)
        ends = [self.nodes[k] for k in (i_node, j_node)]
        member = Member(len(self.members), ends, self.materials[material_name],
                        self.sections[section_name], rotation)
        member.data.update(tension_only=tension_only, compression_only=comp_only, shear_areas=shear_areas)
        member.model = self
        member.name = self._insert(self.members, name, member, "M")
        return member.name

    def def_support(self, node_name, support_DX=False, support_DY=False, support_DZ=False,
                    support_RX=False, support_RY=False, support_RZ=False):
        flags = [support_DX, support_DY, support_DZ, support_RX, support_RY, support_RZ]
        self.nodes[node_name].fixed = list(map(bool, flags))

    def def_node_disp(self, node_name, direction, magnitude, case="Case 1"):
        node = self.nodes[node_name]
        d = DOF.index(direction)
        setattr(node, "Enforced"+direction, magnitude)
        node.fixed[d] = True
        self._case(case).setdefault("enforced", {})[node.ID, d] = magnitude

    def def_releases(self, member_name, Dxi=False, Dyi=False, Dzi=False, Rxi=False, Ryi=False,
                     Rzi=False, Dxj=False, Dyj=False, Dzj=False, Rxj=False, Ryj=False, Rzj=False):
        flags = [Dxi, Dyi, Dzi, Rxi, Ryi, Rzi, Dxj, Dyj, Dzj, Rxj, Ryj, Rzj]
        self.members[member_name].data["releases"] = list(map(bool, flags))

    def _case(self, case):
        return self.cases.setdefault(case, dict(name=case, nodal=[], loads=[]))

    def add_node_load(self, node_name, direction, P, case="Case 1"):
        self.nodes[node_name].NodeLoads.append((direction, P, case))
        values = [0.] * 6
        values[FORCES.index(direction)] = P
        self._case(case)["nodal"].append([self.nodes[node_name].ID, values])

    def _load(self, name, direction, value, start, case, **extra):
        member = self.members[name]
        load = dict(member=member.index, start=start, force=vector(direction, value), **extra)
        load["global"] = direction.isupper()
        member.loads.append((case, load))
        self._case(case)["loads"].append(load)

    def add_member_pt_load(self, member_name, direction, P, x, case="Case 1"):
        if direction in ("Mx", "My", "Mz", "MX", "MY", "MZ"):
            m = self.members[member_name]
            moment = np.array(vector("F"+direction[1], P))
            m.moments.append((case, x, moment if direction.isupper() else m.axes().T @ moment))
            self._case(case)
        else:
            self._load(member_name, direction, P, x, case)

    def add_member_dist_load(self, member_name, direction, w1, w2, x1=None, x2=None,
                             case="Case 1", self_weight=False):
        member = self.members[member_name]
        end = member.L() if x2 is None else x2
        self._load(member_name, direction, w1, x1 or 0., case, end=end, end_force=vector(direction, w2))
        member.DistLoads.append((direction, w1, w2, x1 or 0., end, case, self_weight))
        if self_weight:
            member.weights.append(id(member.loads[-1][1]))

    def add_member_self_weight(self, global_direction, factor, case="Case 1"):
        if global_direction not in FORCES[:3]:
            raise ValueError("expected global force direction")
        for name, member in self.members.items():
            w = factor * member.material["density"] * member.section["a"]
            self.add_member_dist_load(name, global_direction, w, w, case=case, self_weight=True)

    def add_load_combo(self, name, factors, combo_tags=None):
        combo = self.combos[name] = Combo(factors)
        combo.name = name
        combo.combo_tags = [combo_tags] if isinstance(combo_tags, str) else combo_tags

    def _model(self):
        for mesh in (*self.meshes.values(), *self.shear_walls.values(), *self.mats.values()):
            mesh.generate()
        for s in self._surfaces:
            s.results.clear()
        for m in self.members.values():
            m.results.clear()
        for n in self.nodes.values():
            for key in DOF + REACTIONS:
                getattr(n, key).clear()
        if not self.combos:
            self.add_load_combo("Combo 1", {"Case 1": 1.})
        members = list(self.members.values())
        split_spans(self.nodes.values(), members)
        return dict(nodes=[dict(xyz=n.xyz, fixed=n.fixed, springs=n.springs, support_sign=n.support_sign)
                           for n in self.nodes.values()],
                    members=[m.data for m in members],
                    materials=[dict(m.material, nu=0.) for m in members] +
                              [s.material for s in self._surfaces],
                    shells=[dict(s.data, material=len(members)+i) for i, s in enumerate(self._surfaces)],
                    queries=self._queries, diaphragms=self.diaphragms,
                    sections=[m.section for m in members])

    def analyze_linear(self, log=False, check_stability=True, check_statics=False,
                       sparse=True, combo_tags=None):
        self._static(False, unilateral=False, tags=combo_tags, log=log, statics=check_statics,
                     stability=check_stability)

    def analyze_PDelta(self, log=False, check_stability=True, max_iter=30, sparse=True, combo_tags=None):
        self._static(True, max_iter, tags=combo_tags, log=log, stability=check_stability)

    def _static(self, second, max_iter=30, unilateral=True, tags=None, log=False, statics=False,
                stability=True):
        data = self._model()
        data["activation"] = dict(max_iterations=max_iter)
        data["cases"] = [self._combine(name, factors) for name, factors in self.combos.items()
                         if tags is None or set(tags).intersection(factors.combo_tags or [])]
        if not data["cases"]:
            return
        if log:
            print("Analyzing", ", ".join(c["name"] for c in data["cases"]))
        self._moments(data)
        parts = [p for m in self.members.values() for _, p in (m.parts or [(0., m)])]
        if len(parts) != len(self.members):
            data["members"] = [p.data for p in parts]
            for c in data["cases"]:
                c["loads"] = []
                factors = self.combos[c["name"]]
                for i, p in enumerate(parts):
                    for case, load in p.loads:
                        if case in factors:
                            v = dict(load, member=i)
                            for key in ("force", "end_force"):
                                if key in v:
                                    v[key] = [x*factors[case] for x in v[key]]
                            c["loads"].append(v)
        if not unilateral:
            linear(data)
        if second:
            data["pdelta"] = dict(tolerance=1e30, max_iterations=1)
        results, initial = self._run(data, second, stability)
        self.solution = "P-Delta" if second else "Nonlinear" if unilateral else "Linear"
        for result in results:
            name = result["name"]
            u = np.array(result["displacements"])
            reactions = np.array(result["reactions"])
            first = np.array(next(initial)["displacements"]) if second else None
            for member, r in zip(parts, result["members"]):
                member.active[name] = member.is_active(u, r["ends"], unilateral)
                member.store(name, self.combos[name], u, r["ends"], first, reactions)
            for item, samples in zip(self._surfaces, result.get("shells", [])):
                item.results[name] = samples
            for mesh in (*self.shear_walls.values(), *self.mats.values()):
                mesh.results[name] = result["surfaces"][mesh.selection]
            self._store(name, u, reactions)
            if statics:
                self._report(name, data, reactions)

    def _combine(self, name, factors):
        nodal, loads, enforced, pressures = [], [], [], []
        for case, k in factors.items():
            source = self._case(case)
            for i, p in source.get("pressures", []):
                pressures.append((i, [k*v for v in p]))
            for (i, d), v in source.get("enforced", {}).items():
                enforced.append([i, d, k*v])
            for index, force in source["nodal"]:
                nodal.append([index, [k*v for v in force]])
            for load in source["loads"]:
                scaled = load.copy()
                for key in ("force", "end_force"):
                    if key in load:
                        scaled[key] = [k*v for v in load[key]]
                loads.append(scaled)
        return dict(name=name, nodal=nodal, loads=loads, enforced=enforced, pressures=pressures)

    def _store(self, name, u, reactions):
        for node, row, forces in zip(self.nodes.values(), u, reactions):
            for key, v in zip(DOF, row):
                getattr(node, key)[name] = v
            for key, v, fixed, k in zip(REACTIONS, forces, node.fixed, node.springs):
                getattr(node, key)[name] = v if fixed or k else 0.

    def analyze_modal(self, num_modes=12, mass_combo_name="Combo 1", mass_direction="Y",
                      gravity=1., log=False, check_stability=True):
        data = self._mass_model(mass_combo_name, mass_direction, gravity)
        if log:
            print("Modal analysis", mass_combo_name)
        modes = modal(data, num_modes)
        self.frequencies = np.array([mode["frequency"] for mode in modes])
        for i, mode in enumerate(modes, 1):
            self._store(f"Mode {i}", mode["shape"], np.zeros_like(mode["shape"]))
