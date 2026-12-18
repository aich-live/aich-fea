"""Maintain dense native indices across named model edits.
References to surviving nodes and elements keep their identity.
"""
from math import dist
from types import SimpleNamespace

import numpy as np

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

    def add_case(self, case, factor):
        self[case] = factor

    def delete_case(self, case):
        del self[case]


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
