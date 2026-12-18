"""Named adapters for native surface expansion.
Retain explicit element names and query ranges after generation.
"""
from math import isclose

from . import mesh
from .editing import WallSections
from .surfaces import MeshResults, names


class Generated(MeshResults):
    needs_update = False

    @property
    def is_generated(self):
        return self.generated

    def __init__(self, model, size, thickness, material, shape, origin, axis,
                 kx=1., ky=1., node=None, element=None, kind="Quad"):
        if kind not in ("Quad", "Rect"):
            raise ValueError("unknown element type")
        self.spec = dict(size=size, thickness=thickness, material=0, shape=shape, origin=origin,
                         axis="XYZ".index(axis), kx_mod=kx, ky_mod=ky, plate=kind == "Rect")
        self.shape, self.model, self.material = shape, model, material
        self.axis, self.origin, self.mesh_size = axis, origin, size
        self.element_type, self.thickness, self.material_name = kind, thickness, material
        self.kx_mod, self.ky_mod = kx, ky
        self.start_node, self.start_element = node, element
        self.node_names = names(model.nodes, node, "N")
        self.items = model.plates if kind == "Rect" else model.quads
        self.element_names = names(self.items, element, "R" if kind == "Rect" else "Q")
        self.nodes, self.elements, self.results, self.stories = {}, {}, {}, {}
        self.generated = False
        self.loads, self.story_loads = [], []
        self.regions, self.flanges = [], []

    def _pending(self):
        if self.generated:
            self.needs_update = True

    def add_rect_opening(self, name, x_left, y_bott, width, height):
        self._pending()
        self.shape.setdefault("openings", []).append([x_left, y_bott, width, height])

    add_opening = add_rect_opening

    def generate(self):
        if self.generated and not self.needs_update:
            return
        m = self.model
        if self.needs_update:
            if self.selection.stop != len(m._queries):
                raise ValueError("cannot regenerate overlapping query ranges")
            del m._queries[self.selection]
            m._detach(self)
            self.generated = self.needs_update = False
        nodes = [dict(xyz=n.xyz, fixed=n.fixed, springs=n.springs, support_sign=n.support_sign)
                 for n in m.nodes.values()]
        data = mesh(dict(nodes=nodes, sections=[], members=[], materials=[m.materials[self.material]],
                         meshes=[self.spec], cases=[dict(name=c) for c in self.loads]))
        keys = list(m.nodes)
        for i, n in enumerate(data["nodes"]):
            if i >= len(keys):
                keys.append(m.add_node(next(self.node_names), *n["xyz"]))
            item = m.nodes[keys[i]]
            item.fixed, item.springs, item.support_sign = n["fixed"], n["springs"], n["support_sign"]
        start = len(m._surfaces)
        for s in data["shells"]:
            corners = [keys[i] for i in s["nodes"]]
            self.nodes.update({k: m.nodes[k] for k in corners})
            key = m._surface(next(self.element_names), corners, s["thickness"], self.material,
                             s["kx_mod"], s["ky_mod"], s["plate"])
            self.elements[key] = self.items[key]
        first = len(m._queries)
        for q in data.get("queries", []):
            if q["kind"] == "cut":
                q["start"] += start
                q["end"] += start
            m._queries.append(q)
        self.selection = slice(first, len(m._queries))
        for case, c in zip(self.loads, data["cases"]):
            m._case(case)["nodal"].extend(c["nodal"])
        self.generated = True
        if isinstance(self, Wall):
            m.meshes[self.name] = self


class Wall(WallSections, Generated):
    def add_opening(self, name, x_start, y_start, width, height, tie=None):
        if tie is not None:
            raise NotImplementedError("opening tie")
        self.add_rect_opening(name, x_start, y_start, width, height)

    def add_support(self, elevation=0., x_start=0., x_end=None):
        self._pending()
        if elevation != 0:
            raise ValueError("only base support available")
        self.shape["fixed_base"] = True

    def add_story(self, story_name, elevation, x_start=0., x_end=None):
        self._pending()
        self.stories[story_name] = elevation
        self.shape["levels"].append(elevation)

    def add_shear(self, story_name, force, case="Case 1"):
        self._story_load(story_name, "FZ" if self.spec["axis"] == 0 else "FX", force, case)

    def add_axial(self, story_name, force, case="Case 1"):
        self._story_load(story_name, "FY", -force, case)

    def _story_load(self, story, direction, force, case):
        self.model._case(case)
        if not self.generated:
            self.story_loads.append((story, direction, force, case))
            return
        y = self.spec["origin"][1] + self.stories[story]
        nodes = [n for n in self.nodes.values() if isclose(n.Y, y, abs_tol=1e-10)]
        if not nodes:
            raise ValueError("empty story")
        for n in nodes:
            self.model.add_node_load(n.name, direction, force/len(nodes), case)

    def generate(self):
        if self.generated and not self.needs_update:
            return
        super().generate()
        self._sections()
        for args in self.story_loads:
            self._story_load(*args)

    def stiffness(self, story_name):
        level = self.stories[story_name]+self.spec["origin"][1]
        dof = "DZ" if self.spec["axis"] == 0 else "DX"
        nodes = [n for n in self.nodes.values() if isclose(n.Y, level)]
        for combo, factors in self.model.combos.items():
            force = sum(p*factors.get(c, 0.) for story, d, p, c in self.story_loads
                        if story == story_name and d == "F"+dof[1])
            if force and combo in getattr(nodes[0], dof):
                return force*len(nodes)/sum(getattr(n, dof)[combo] for n in nodes)
        raise ValueError("no solved story shear")

    def connect_floor(self, story_name, master):
        self.generate()
        y = self.spec["origin"][1] + self.stories[story_name]
        slaves = [n.ID for n in self.nodes.values() if n.name != master and isclose(n.Y, y, abs_tol=1e-10)]
        index = self.model.nodes[master].ID
        for floor in self.model.diaphragms:
            if floor["master"] == index:
                floor["slaves"].extend(i for i in slaves if i not in floor["slaves"])
                return
        self.model.diaphragms.append(dict(master=index, slaves=slaves, normal=1))


class Mat(Generated):
    def add_rect_opening(self, name, X_min, Z_min, X_max, Z_max):
        super().add_rect_opening(name, X_min, Z_min, X_max-X_min, Z_max-Z_min)

    def add_mat_pt_load(self, XZ_coord, direction, magnitude, case="Case 1"):
        self._pending()
        values = [0.]*6
        values["FX FY FZ MX MY MZ".split().index(direction)] = magnitude
        self.shape["columns"].append([XZ_coord, len(self.loads), values])
        self.model._case(case)
        self.loads.append(case)

    def soil_pressure(self, x, y, combo_name="Combo 1"):
        values = dict(self.results[combo_name][0]["pressures"])
        x += self.spec["origin"][0]
        y += self.spec["origin"][2]
        for e in self.elements.values():
            a, b, c, d = e.i_node, e.j_node, e.m_node, e.n_node
            if a.X <= x <= c.X and a.Z <= y <= c.Z:
                r, s = (x-a.X)/(c.X-a.X), (y-a.Z)/(c.Z-a.Z)
                return ((1-s)*((1-r)*values[a.ID]+r*values[b.ID])
                        + s*((1-r)*values[d.ID]+r*values[c.ID]))
        raise ValueError("outside mat")


class Frustum(Generated):
    def generate(self):
        if self.generated:
            return
        from math import ceil, cos, pi, sin
        axis = self.spec["axis"]
        radius, h = self.shape["radius"], self.shape["height"]
        count = max(4, ceil(2*pi*radius/self.spec["size"]))
        rows = ceil(h/self.spec["size"])
        for j in range(rows+1):
            y = h*(j/rows-1)
            r = radius*(self.ratio+(1-self.ratio)*j/rows)
            row = []
            for i in range(count):
                angle = 2*pi*i/count
                xyz = list(self.spec["origin"])
                xyz[axis] += y
                xyz[(axis+1)%3] += r*cos(angle)
                xyz[(axis+2)%3] += r*sin(angle)
                key = self.model.add_node(next(self.node_names), *xyz)
                self.nodes[key] = self.model.nodes[key]
                row.append(key)
            if j:
                for i in range(count):
                    key = self.model.add_quad(next(self.element_names), prev[i-1], prev[i], row[i],
                                              row[i-1], self.spec["thickness"], self.material,
                                              self.spec["kx_mod"], self.spec["ky_mod"])
                    self.elements[key] = self.items[key]
            prev = row
        self.generated = True


class Generators:
    def add_annulus_mesh(self, name, mesh_size, outer_radius, inner_radius, thickness, material_name,
                         kx_mod=1., ky_mod=1., origin=(0, 0, 0), axis="Y", start_node=None,
                         start_element=None):
        shape = dict(kind="annulus", inner=inner_radius, outer=outer_radius)
        item = Generated(self, mesh_size, thickness, material_name, shape, origin, axis,
                         kx_mod, ky_mod, start_node, start_element)
        return self._insert(self.meshes, name, item, "Mesh")

    def add_frustrum_mesh(self, name, mesh_size, large_radius, small_radius, height, thickness,
                          material_name, kx_mod=1., ky_mod=1., origin=(0, 0, 0), axis="Y",
                          start_node=None, start_element=None):
        if not 0 < small_radius < large_radius or height <= 0:
            raise ValueError("invalid radii or height")
        shape = dict(kind="cylinder", radius=large_radius, height=height)
        item = Frustum(self, mesh_size, thickness, material_name, shape, origin, axis,
                       kx_mod, ky_mod, start_node, start_element)
        item.ratio = small_radius/large_radius
        return self._insert(self.meshes, name, item, "Mesh")

    def add_cylinder_mesh(self, name, mesh_size, radius, height, thickness, material_name,
                          kx_mod=1., ky_mod=1., origin=(0, 0, 0), axis="Y", num_elements=None,
                          start_node=None, start_element=None, element_type="Quad"):
        shape = dict(kind="cylinder", radius=radius, height=height, segments=num_elements)
        item = Generated(self, mesh_size, thickness, material_name, shape, origin, axis,
                         kx_mod, ky_mod, start_node, start_element, element_type)
        return self._insert(self.meshes, name, item, "Mesh")

    def add_polygon_mesh(self, name, mesh_size, vertices, thickness, material_name,
                         origin=(0, 0, 0), axis="Z"):
        shape = dict(kind="polygon", vertices=vertices)
        item = Generated(self, mesh_size, thickness, material_name, shape, origin, axis)
        return self._insert(self.meshes, name, item, "Mesh")

    def add_shear_wall(self, name, mesh_size, length, height, thickness, material_name,
                       ky_mod=.35, plane="XY", origin=(0, 0, 0)):
        shape = dict(kind="wall", width=length, height=height, levels=[])
        axis = {"XY": "Z", "YZ": "X"}[plane]
        item = Wall(self, mesh_size, thickness, material_name, shape, origin, axis, ky=ky_mod)
        item.L, item.H, item.plane = length, height, plane
        item.name = self._insert(self.shear_walls, name, item, "Wall")
        return item.name

    def add_mat_foundation(self, name, mesh_size, length_X, length_Z, thickness, material_name,
                           ks, origin=(0, 0, 0), x_control=None, y_control=None, compression_only=True,
                           stabilize=True):
        shape = dict(kind="mat", width=length_X, depth=length_Z, ks=ks, columns=[],
                     controls=[x_control or [], y_control or []], compression_only=compression_only,
                     stabilize=stabilize)
        item = Mat(self, mesh_size, thickness, material_name, shape, origin, "Y")
        item.name = self._insert(self.mats, name, item, "Mat")
        item.ks = ks
        return item.name
