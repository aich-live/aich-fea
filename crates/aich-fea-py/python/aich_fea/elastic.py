"""Named elastic sections and directional springs.
Plastic moduli are accepted for construction only.
"""
from . import steel


class Elastic:
    def add_steel_section(self, name, A=None, Iy=None, Iz=None, J=None, Zy=None, Zz=None,
                          material_name=None):
        if material_name is not None and material_name not in self.materials:
            raise KeyError(material_name)
        if A is None and Iy is None and Iz is None and J is None:
            return self._insert(self.sections, name, steel(name)["section"], "S")
        return self.add_section(name, A, Iy, Iz, J)

    def def_support_spring(self, node_name, dof, stiffness, direction=None):
        node = self.nodes[node_name]
        index = "DX DY DZ RX RY RZ".split().index(dof)
        node.support_sign[index] = {None: 0, "+": 1, "-": -1}[direction]
        node.springs[index] = float(stiffness)

    def add_spring(self, name, i_node, j_node, ks, tension_only=False, comp_only=False):
        from .member import Member
        ends = [self.nodes[k] for k in (i_node, j_node)]
        member = Member(len(self.members), ends, dict(e=1., g=1., nu=0., density=0.),
                        dict(a=1., iy=1., iz=1., j=1.), 0.)
        member.data.update(axial_spring=ks, tension_only=tension_only, compression_only=comp_only)
        member.ea = ks*member.L()
        key = self._insert(self.members, name, member, "K")
        member.name, member.ks, member.model = key, ks, self
        member.tension_only, member.comp_only = tension_only, comp_only
        member.load_combos = self.combos
        self.springs[key] = member
        return key

    def analyze(self, log=False, check_stability=True, check_statics=False, max_iter=30,
                sparse=True, combo_tags=None):
        self._static(False, max_iter, True, combo_tags, log, check_statics, check_stability)

    def _free_mesh(self, data, stability):
        # Fix the arbitrary rigid motion of an unloaded free surface at one vertex.
        if data["members"] or not data["shells"] or self.diaphragms:
            return
        if any(c[key] for c in data["cases"] for key in ("nodal", "enforced", "pressures")):
            return
        if any(any(n["fixed"]) or any(n["springs"]) for n in data["nodes"]):
            return
        import warnings
        if stability:
            warnings.warn("Unrestrained surface. Zero-load displacements relative to first node.",
                          RuntimeWarning, stacklevel=3)
        data["nodes"][0]["fixed"] = [True]*6

    def _moments(self, data):
        from types import SimpleNamespace
        from ._numpy import np

        for m in self.members.values():
            if not m.moments:
                continue
            cuts = {0.: m.i_node, m.L(): m.j_node}
            cuts.update({x: p.i_node for x, p in m.parts})
            for case, x, moment, global_axes in m.moments:
                if not global_axes:
                    moment = m.axes().T @ moment
                if not 0 <= x <= m.L():
                    raise ValueError("moment outside member")
                key = next((v for v in cuts if abs(x-v) < 1e-10*m.L()), None)
                if key is None:
                    xyz = (m.i_node.xyz + m.delta*(x/m.L())).tolist()
                    key = x
                    cuts[x] = SimpleNamespace(ID=len(data["nodes"]), xyz=xyz)
                    data["nodes"].append(dict(xyz=xyz))
                for c in data["cases"]:
                    value = moment*self.combos[c["name"]].get(case, 0.)
                    c["nodal"].append([cuts[key].ID, [0., 0., 0., *value]])
            if len(cuts) > 2:
                m.parts.clear()
                order = sorted(cuts)
                for a, b in zip(order, order[1:]):
                    m.split(cuts[a], cuts[b], a, b)

    def _mass_model(self, combo, direction, gravity):
        data = self._model()
        if gravity <= 0 or direction not in ("X", "Y", "Z"):
            raise ValueError("invalid gravity or mass direction")
        axis = "XYZ".index(direction)
        factors = self.combos[combo]
        masses = [0.]*len(data["nodes"])
        for case, k in factors.items():
            for i, force in self._case(case)["nodal"]:
                masses[i] += k*force[axis]/gravity
        data["materials"] = []
        for m in self.members.values():
            density = 0.
            for case, q in m.loads:
                factor = factors.get(case, 0.)/gravity
                if id(q) in m.weights:
                    density += abs(factor*q["force"][axis])/m.section["a"]
                    continue
                a, b = q["start"], q.get("end", q["start"])
                for x, force in ((a, q["force"]), (b, q.get("end_force", q["force"]))):
                    f = force if q["global"] else m.axes().T @ force
                    load = factor*f[axis]*(b-a if b>a else 1.)/2
                    r = (x if a == b else (a+b+x)/3)/m.L()
                    masses[m.i_node.ID] += load*(1-r)
                    masses[m.j_node.ID] += load*r
            data["materials"].append(dict(m.material, nu=0., density=density))
        for n, mass in zip(data["nodes"], masses):
            n["mass"] = [abs(mass)]*3 + [0.]*3
        for s in self._surfaces:
            data["materials"].append(dict(s.isotropic(), density=s.material["density"]/gravity))
        return data

    def _modes(self, data, count, stability):
        from . import modal
        try:
            return modal(data, count)
        except ValueError as error:
            if stability:
                self._diagnose(error)
            raise

    def _run(self, data, second, stability):
        from . import pdelta, solve
        try:
            first = solve(data)
            return (pdelta(data), iter(first)) if second else (first, None)
        except ValueError as error:
            if stability:
                self._diagnose(error)
            raise

    def _diagnose(self, error):
        import json
        try:
            issue = json.loads(str(error)).get("Instability")
        except (ValueError, AttributeError):
            return
        if not issue:
            return
        names = list(self.nodes)
        if issue["node"] < len(names):
            label = issue["dof"].upper().replace("U", "D")
            print(f"Instability detected at node {names[issue['node']]} for {label}")
        from ._numpy import np
        diagonal = np.array([n.springs for n in self.nodes.values()], dtype=float)
        for m in self.members.values():
            diagonal[m.data["nodes"]] += m.Ke().diagonal().reshape(2, 6)
        for s in self._surfaces:
            diagonal[s.data["nodes"]] += 1.
        for n, row in zip(self.nodes.values(), diagonal):
            for i, label in enumerate("DX DY DZ RX RY RZ".split()):
                if not n.fixed[i] and not row[i]:
                    print(f"Instability detected at node {n.name} for {label}")

    def _report(self, name, data, reactions):
        from ._numpy import np
        c = next(c for c in data["cases"] if c["name"] == name)
        points = np.array([n["xyz"] for n in data["nodes"]])
        applied = np.zeros(6)
        for i, force in c["nodal"]:
            applied += force
            applied[3:] += np.cross(points[i], force[:3])
        for m in self.members.values():
            for case, q in m.loads:
                k = self.combos[name].get(case, 0.)
                a, b = q["start"], q.get("end", q["start"])
                for x, f in ((a, q["force"]), (b, q.get("end_force", q["force"]))):
                    r = (a+b+x)/(3*m.L())
                    force = np.array(f)*k*(b-a if b>a else 1.)/2
                    if not q["global"]:
                        force = m.axes().T @ force
                    applied[:3] += force
                    applied[3:] += np.cross(m.i_node.xyz+m.delta*r, force)
        for index, values in c["pressures"]:
            face = self._surfaces[index]
            xyz = points[face.data["nodes"]]
            for r in (-1/np.sqrt(3), 1/np.sqrt(3)):
                for s in (-1/np.sqrt(3), 1/np.sqrt(3)):
                    a, b = np.array([[-1, 1, 1, -1], [-1, -1, 1, 1]])
                    n = (1+r*a)*(1+s*b)/4
                    area = np.cross((a*(1+s*b)) @ xyz, (b*(1+r*a)) @ xyz)/16
                    force = area*(n @ values)
                    applied[:3] += force
                    applied[3:] += np.cross(n @ xyz, force)
        total = reactions.sum(axis=0)
        total[3:] += np.cross(points, reactions[:, :3]).sum(axis=0)
        print("Statics check", name, "FX FY FZ MX MY MZ")
        print("Applied", applied, "Reactions", total)

    def D(self, combo_name="Combo 1"):
        from ._numpy import np
        return np.array([[getattr(n, key)[combo_name]] for n in self.nodes.values()
                         for key in "DX DY DZ RX RY RZ".split()])

    def Ke(self, combo_name="Combo 1", log=False, check_stability=True, sparse=True):
        from ._numpy import np
        if self._surfaces:
            raise NotImplementedError("surface matrix export")
        k = np.diag(np.array([n.springs for n in self.nodes.values()], dtype=float).flatten())
        for m in self.members.values():
            for _, part in m.parts or [(0., m)]:
                if part.active.get(combo_name, True):
                    ids = [6*n+i for n in part.data["nodes"] for i in range(6)]
                    k[np.ix_(ids, ids)] += part.Ke()
        if sparse:
            from scipy.sparse import coo_matrix
            return coo_matrix(k)
        return k
