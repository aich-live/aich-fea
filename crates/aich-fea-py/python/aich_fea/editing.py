"""Maintain dense native indices across named model edits.
References to surviving nodes and elements keep their identity.
"""
from math import dist
from types import SimpleNamespace

from ._numpy import np

DOF = "DX DY DZ RX RY RZ".split()


class Node(SimpleNamespace):
    def distance(self, other):
        return dist(self.xyz, other.xyz)

    def __getattr__(self, key):
        if key.startswith("support_"):
            return self.fixed[DOF.index(key[8:])]
        if key.startswith("spring_"):
            i = DOF.index(key[7:])
            return [self.springs[i] or None, [None, "+", "-"][self.support_sign[i]], True]
        raise AttributeError(key)


class Properties(dict):
    def __getattr__(self, key):
        try:
            return self[{"rho": "density"}.get(key, key.lower())]
        except KeyError as error:
            raise AttributeError(key) from error

    def __setattr__(self, key, value):
        field = {"rho": "density"}.get(key, key.lower())
        if field in self:
            self[field] = value
        else:
            super().__setattr__(key, value)


class Combo(dict):
    @property
    def factors(self):
        return self

    def AddLoadCase(self, case_name, factor):
        self[case_name] = factor

    def DeleteLoadCase(self, case_name):
        del self[case_name]


class Editing:
    solution = None

    @property
    def load_cases(self):
        return sorted(self.cases)

    def _insert(self, collection, name, item, prefix):
        name = name or self.unique_name(collection, prefix)
        if name in collection:
            raise NameError(name)
        self.solution = None
        collection[name] = item
        return name

    def unique_name(self, dictionary, prefix):
        i = len(dictionary)+1
        while f"{prefix}{i}" in dictionary:
            i += 1
        return f"{prefix}{i}"

    def orphaned_nodes(self):
        used = {i for e in [*self._surfaces, *self.members.values()] for i in e.data["nodes"]}
        return [n.name for n in self.nodes.values() if n.ID not in used]

    def delete_loads(self):
        self.cases.clear()
        for s in self._surfaces:
            s.pressures.clear()
        for n in self.nodes.values():
            n.NodeLoads.clear()
        for m in self.members.values():
            m.loads.clear()
            m.weights.clear()
            m.DistLoads.clear()
            m.moments.clear()
            m.PtLoads.clear()
        self.solution = None

    def delete_member(self, member_name):
        member = self.members.pop(member_name)
        self.springs.pop(member_name, None)
        for c in self.cases.values():
            c["loads"] = [q for q in c["loads"] if q["member"] != member.index]
        for i, m in enumerate(self.members.values()):
            m.index = i
            m.data.update(material=i, section=i)
            for _, q in m.loads:
                q["member"] = i
        self.solution = None

    def delete_spring(self, spring_name):
        self.delete_member(self.springs[spring_name].name)

    def delete_mesh(self, mesh_name):
        self._detach(self.meshes.pop(mesh_name))

    def _detach(self, mesh):
        self._remove_faces(set(mesh.elements.values()))
        used = {i for e in [*self._surfaces, *self.members.values()] for i in e.data["nodes"]}
        self._remap({n.ID: None for n in mesh.nodes.values() if n.ID not in used})
        mesh.nodes.clear()
        mesh.elements.clear()

    def _remove_faces(self, removed):
        for e in removed:
            (self.plates if e.data["plate"] else self.quads).pop(e.name)
        self._surfaces = [e for e in self._surfaces if e not in removed]
        ids = {e.index: i for i, e in enumerate(self._surfaces)}
        for e in self._surfaces:
            e.index = ids[e.index]
        for c in self.cases.values():
            c["pressures"] = [(ids[i], p) for i, p in c.get("pressures", []) if i in ids]
        for mesh in self.meshes.values():
            for e in removed:
                mesh.elements.pop(e.name, None)

    def delete_node(self, node_name):
        i = self.nodes[node_name].ID
        for key, m in list(self.members.items()):
            if i in m.data["nodes"]:
                self.delete_member(key)
        self._remove_faces({e for e in self._surfaces if i in e.data["nodes"]})
        self._remap({i: None})

    def merge_duplicate_nodes(self, tolerance=.001):
        keep, changes = [], {}
        for n in self.nodes.values():
            target = next((a for a in keep if a.distance(n) <= tolerance), None)
            if target is None:
                keep.append(n)
                continue
            changes[n.ID] = target
            target.NodeLoads.extend(n.NodeLoads)
            for i in range(6):
                target.fixed[i] |= n.fixed[i]
                if n.springs[i]:
                    target.springs[i] = n.springs[i]
                    target.support_sign[i] = n.support_sign[i]
        return self._remap(changes)

    def _remap(self, changes):
        old = [changes.get(n.ID, n) for n in self.nodes.values()]
        removed = [n.name for n in self.nodes.values() if n.ID in changes]
        for name in removed:
            self.nodes.pop(name)
            for mesh in self.meshes.values():
                mesh.nodes.pop(name, None)
        for i, n in enumerate(self.nodes.values()):
            n.ID = i
        for e in [*self._surfaces, *self.members.values()]:
            ends = [old[i] for i in e.data["nodes"]]
            e.data["nodes"] = [n.ID for n in ends]
            if len(ends) == 2:
                e.i_node, e.j_node = ends
                e.delta = np.subtract(ends[1].xyz, ends[0].xyz)
                e.length = ends[0].distance(ends[1])
            else:
                e.i_node, e.j_node, e.m_node, e.n_node = ends
        for c in self.cases.values():
            c["nodal"] = [(old[i].ID, p) for i, p in c["nodal"] if old[i]]
            c["enforced"] = {(old[i].ID, d): v for (i, d), v in c.get("enforced", {}).items() if old[i]}
        self.solution = None
        return removed


class WallSections:
    def asign_material(self, name, t, x_start=None, x_end=None, y_start=None, y_end=None):
        self._pending()
        self.regions.append((self.model.materials[name], t, x_start or 0., x_end or self.shape["width"],
                             y_start or 0., y_end or self.shape["height"]))

    def add_flange(self, thickness, width, x, y_start, y_end, material, side):
        self._pending()
        self.flanges.append((thickness, width, x, y_start, y_end, material, {"+z": 1, "-z": -1}[side]))

    def _flange(self, thickness, width, x, y_start, y_end, material, sign):
        from .surfaces import grid
        axis = self.spec["axis"]
        edge = sorted((n for n in self.nodes.values() if abs(self._xy(n)[0]-x) < 1e-9
                       and y_start <= self._xy(n)[1] <= y_end
                       and abs(n.xyz[axis]-self.spec["origin"][axis]) < 1e-9), key=lambda n: n.Y)
        if len(edge) < 2:
            raise ValueError("flange must follow a wall grid line")
        prev = [n.name for n in edge]
        for offset in grid(width, self.spec["size"], [])[1:]:
            row = []
            for n in edge:
                xyz = n.xyz.copy()
                xyz[axis] += sign*offset
                key = self.model.add_node(next(self.node_names), *xyz)
                self.nodes[key] = self.model.nodes[key]
                self.nodes[key].fixed = n.fixed.copy()
                row.append(key)
            for i in range(1, len(row)):
                key = self.model.add_quad(next(self.element_names), prev[i-1], row[i-1], row[i],
                                          prev[i], thickness, material)
                self.elements[key] = self.items[key]
            prev = row

    def _xy(self, n):
        i = 2-self.spec["axis"]
        p = self.spec["origin"]
        return n.xyz[i]-p[i], n.Y-p[1]

    def _sections(self):
        openings = self.shape.get("openings", [])
        cuts = sorted({0., self.shape["width"], *(a for x, _, w, _ in openings for a in (x, x+w))})
        self.piers, self.coupling_beams = {}, {}
        for i, (a, b) in enumerate(zip(cuts, cuts[1:]), 1):
            group = []
            for e in self.elements.values():
                x, y = self._xy(e.i_node)
                u, v = self._xy(e.m_node)
                x, y = (x+u)/2, (y+v)/2
                if a <= x < b:
                    group.append(e)
                    for mat, t, lft, right, bottom, top in self.regions:
                        if lft <= x < right and bottom <= y < top:
                            e.material, e.E, e.nu, e.t = mat, mat["e"], mat["nu"], t
                            e.data["thickness"] = t
            if group:
                name = f"P{i}"
                heights = [y+h for x, y, w, h in openings if x == b or x+w == a]
                if heights:
                    group = [e for e in group if self._xy(e.i_node)[1] < min(heights)]
                if group:
                    self.piers[name] = Strip(name, group, self, True)
            for x, y, w, h in openings:
                if x == a and x+w == b:
                    plates = [e for e in group if self._xy(e.i_node)[1] >= y+h]
                    if plates:
                        name = f"B{len(self.coupling_beams)+1}"
                        self.coupling_beams[name] = Strip(name, plates, self, False)
        for args in self.flanges:
            self._flange(*args)


class Strip:
    def __init__(self, name, plates, wall, vertical):
        self.name, self.plates, self.wall, self.vertical = name, plates, wall, vertical

    def sum_forces(self, combo_name="Combo 1", location=None):
        i = int(self.vertical)
        upper = location in ("right", "top")
        xy = self.wall._xy
        edge = lambda e: xy(e.m_node if upper else e.i_node)[i]
        level = (max if upper else min)(map(edge, self.plates))
        faces = [e for e in self.plates if abs(edge(e)-level) < 1e-8]
        lo = min(xy(e.i_node)[1-i] for e in faces)
        hi = max(xy(e.m_node)[1-i] for e in faces)
        if i and not upper:
            offset = self.wall.spec["origin"][2-self.wall.spec["axis"]]
            for cut in self.wall.results[combo_name]:
                if abs(cut["level"]-level) > 1e-9:
                    continue
                for pier in cut["piers"]:
                    if np.allclose(pier["span"], [lo+offset, hi+offset], rtol=0., atol=1e-9):
                        axial, moment, shear = (pier[k] for k in ("axial", "moment", "shear"))
                        ratio = abs(moment/shear)/(hi-lo) if shear else float("inf")
                        return axial, moment, shear, ratio
        actions = [e.edge_actions(combo_name, i, upper, (lo+hi)/2, xy) for e in faces]
        axial, moment, shear = np.sum(actions, axis=0)
        ratio = abs(moment/shear)/(hi-lo) if shear else float("inf")
        return axial, moment, shear, ratio
