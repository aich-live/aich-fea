"""Named surface elements and rectangular grids.
Samples follow the centre and then the four input nodes.
"""
from itertools import count
from math import ceil, dist, isfinite

from ._numpy import np


class Surface:
    def __init__(self, nodes, t, material, kx, ky, plate):
        self.i_node, self.j_node, self.m_node, self.n_node = nodes
        self.material = material
        self.data = dict(nodes=[n.ID for n in nodes], thickness=t, kx_mod=kx, ky_mod=ky, plate=plate)
        self.results = {}
        self.points = [(0, 0), (-1, -1), (1, -1), (1, 1), (-1, 1)]
        if plate:
            w = dist(nodes[0].xyz, nodes[1].xyz)
            h = dist(nodes[0].xyz, nodes[3].xyz)
            self.points = [(w/2, h/2), (0, 0), (w, 0), (w, h), (0, h)]

    @property
    def ID(self):
        return self.index

    def D(self, combo_name="Combo 1"):
        nodes = (self.i_node, self.j_node, self.m_node, self.n_node)
        return np.array([[getattr(n, key)[combo_name]] for n in nodes for key in "DX DY DZ RX RY RZ".split()])

    def d(self, combo_name="Combo 1"):
        return self.T() @ self.D(combo_name)

    def isotropic(self):
        mat = self.material
        return dict(mat, g=mat["e"]/(2*(1+mat["nu"])))

    def width(self):
        return self.i_node.distance(self.j_node)

    def height(self):
        return self.i_node.distance(self.n_node)

    def axes(self):
        x = np.subtract(self.j_node.xyz, self.i_node.xyz)/self.width()
        z = np.cross(x, np.subtract(self.n_node.xyz, self.i_node.xyz))
        z /= np.linalg.norm(z)
        return np.array([x, np.cross(z, x), z])

    def T(self):
        return np.kron(np.eye(8), self.axes())

    def _sample(self, r, s, combo):
        rows = self.results[combo]
        if self.data["plate"]:
            r, s = 2*r/self.width()-1, 2*s/self.height()-1
        if max(abs(r), abs(s)) > 1+1e-10:
            raise ValueError("outside surface")
        if r == s == 0:
            return np.asarray(rows[0])
        weights = [(1-r)*(1-s), (1+r)*(1-s), (1+r)*(1+s), (1-r)*(1+s)]
        return np.array(weights) @ np.asarray(rows[1:])/4

    def edge_actions(self, combo, vertical, upper, centre, xy):
        # Integrate membrane virtual work for translation and rotation of one edge.
        a, b = xy(self.i_node)[1-vertical], xy(self.m_node)[1-vertical]
        h = self.height() if vertical else self.width()
        sign = 1 if upper else -1
        direction = 1 if vertical else -1
        total = np.zeros(3)
        for r in (-1/np.sqrt(3), 1/np.sqrt(3)):
            for s in (-1/np.sqrt(3), 1/np.sqrt(3)):
                values = self._sample(r, s, combo) if vertical else self._sample(s, r, combo)
                stress = values[vertical]
                shear = values[2]
                lever = (a+b+r*(b-a))/2-centre
                moment = stress*lever+shear*h*(s+sign)/2
                total += np.array([-stress, -direction*moment, direction*shear])*(b-a)/4
        return total

    def _tensor(self, v, local):
        if local:
            return v[:, None]
        a, b, c = v
        axes = self.axes()[:2]
        tensor = axes.T @ [[a, c], [c, b]] @ axes
        return tensor[[0, 1, 0], [0, 1, 1], None]

    def membrane(self, xi=0., eta=0., local=True, combo_name="Combo 1"):
        values = self._sample(xi, eta, combo_name)[:3]/self.data["thickness"]
        return self._tensor(values, local)

    def moment(self, xi=0., eta=0., local=True, combo_name="Combo 1"):
        return self._tensor(self._sample(xi, eta, combo_name)[3:6], local)

    def shear(self, xi=0., eta=0., local=True, combo_name="Combo 1"):
        values = self._sample(xi, eta, combo_name)[6:]
        return (values if local else self.axes()[:2].T @ values)[:, None]


class MeshResults:
    def _extreme(self, direction, tags, select):
        index = ["Sx", "Sy", "Txy", "Mx", "My", "Mxy", "Qx", "Qy"].index(direction)
        combos = [tags] if isinstance(tags, str) else [
            k for k, c in self.model.combos.items() if set(tags).intersection(c.combo_tags or [])]
        return select(row[index]/(e.data["thickness"] if index < 3 else 1.)
                      for e in self.elements.values() for name in combos for row in e.results[name])

    def max_shear(self, direction="Qx", combo_tags="Combo 1"):
        return self._extreme(direction, combo_tags, max)

    def min_shear(self, direction="Qx", combo_tags="Combo 1"):
        return self._extreme(direction, combo_tags, min)

    def max_moment(self, direction="Mx", combo_tags="Combo 1"):
        return self._extreme(direction, combo_tags, max)

    def min_moment(self, direction="Mx", combo_tags="Combo 1"):
        return self._extreme(direction, combo_tags, min)

    def max_membrane(self, direction="Sx", combo_tags="Combo 1"):
        return self._extreme(direction, combo_tags, max)

    def min_membrane(self, direction="Sx", combo_tags="Combo 1"):
        return self._extreme(direction, combo_tags, min)


class Surfaces:
    def _surface(self, name, keys, t, material, kx, ky, plate):
        nodes = [self.nodes[k] for k in keys]
        item = Surface(nodes, t, self.materials[material], kx, ky, plate)
        name = self._insert(self.plates if plate else self.quads, name, item, "R" if plate else "Q")
        item.name = name
        item.model, item.t, item.kx_mod, item.ky_mod = self, t, kx, ky
        item.nu, item.E = item.material["nu"], item.material["e"]
        item.type = "Rect" if plate else "Quad"
        item.pressures = []
        item.index = len(self._surfaces)
        self._surfaces.append(item)
        return name

    def add_quad(self, name, i_node, j_node, m_node, n_node, t, material_name, kx_mod=1., ky_mod=1.):
        return self._surface(name, (i_node, j_node, m_node, n_node), t, material_name, kx_mod, ky_mod, False)

    def add_plate(self, name, i_node, j_node, m_node, n_node, t, material_name, kx_mod=1., ky_mod=1.):
        return self._surface(name, (i_node, j_node, m_node, n_node), t, material_name, kx_mod, ky_mod, True)

    def _pressure(self, item, pressure, case):
        p = [pressure]*4 if np.isscalar(pressure) else list(pressure)
        if len(p) != 4:
            raise ValueError("expected four corner pressures")
        item.pressures.append((pressure, case))
        self._case(case).setdefault("pressures", []).append((item.index, p))

    def add_quad_surface_pressure(self, quad_name, pressure, case="Case 1"):
        self._pressure(self.quads[quad_name], pressure, case)

    def add_plate_surface_pressure(self, plate_name, pressure, case="Case 1"):
        self._pressure(self.plates[plate_name], pressure, case)

    def add_rectangle_mesh(self, name, mesh_size, width, height, thickness, material_name,
                           kx_mod=1., ky_mod=1., origin=(0, 0, 0), plane="XY", x_control=None,
                           y_control=None, start_node=None, start_element=None, element_type="Quad"):
        mesh = Rectangle(self, mesh_size, width, height, (thickness, material_name, kx_mod, ky_mod),
                         origin, plane, x_control, y_control, start_node, start_element, element_type)
        return self._insert(self.meshes, name, mesh, "Mesh")


def grid(length, size, controls):
    points = sorted({0., length, *controls})
    if any(not 0 <= x <= length for x in points):
        raise ValueError("control outside mesh")
    result = [0.]
    for a, b in zip(points, points[1:]):
        n = ceil((b-a)/size)
        result.extend(a+(b-a)*i/n for i in range(1, n))
        result.append(b)
    return result


def names(existing, start, prefix):
    for i in count(int(start[1:]) if start else 1):
        name = (start[0] if start else prefix) + str(i)
        if name not in existing:
            yield name


class Rectangle(MeshResults):
    needs_update = False

    @property
    def is_generated(self):
        return self.generated

    @property
    def mesh_size(self):
        return self.size

    @mesh_size.setter
    def mesh_size(self, value):
        self.needs_update = self.generated
        self.size = value

    def __init__(self, model, size, w, h, args, origin, plane, xs, ys, node, element, kind):
        if not all(isfinite(x) and x > 0 for x in (size, w, h)) or kind not in ("Quad", "Rect"):
            raise ValueError("invalid rectangle")
        self.model, self.size, self.w, self.h, self.args = model, size, w, h, args
        self.origin = origin
        self.axes = {"XY": (0, 1), "YZ": (2, 1), "XZ": (0, 2)}[plane]
        self.xs, self.ys = list(xs or []), list(ys or [])
        self.nodes, self.elements, self.openings = {}, {}, {}
        self.generated = False
        self.element_type, self.plane = kind, plane
        self.width, self.height = w, h
        self.x_control, self.y_control = self.xs, self.ys
        self.thickness, self.material_name, self.kx_mod, self.ky_mod = args
        self.start_node, self.start_element = node, element
        self.plates = kind == "Rect"
        self.node_names = names(model.nodes, node, "N")
        self.items = model.plates if self.plates else model.quads
        self.element_names = names(self.items, element, "R" if self.plates else "Q")

    def node_local_coords(self, node):
        return tuple(node.xyz[i]-self.origin[i] for i in self.axes)

    def add_rect_opening(self, name, x_left, y_bott, width, height):
        self.needs_update = self.generated
        if width <= 0 or height <= 0:
            raise ValueError("invalid opening or mesh already generated")
        self.openings[name] = (x_left, y_bott, x_left+width, y_bott+height)

    def generate(self):
        if self.generated:
            if not self.needs_update:
                return
            self.model._detach(self)
            self.generated = False
            self.needs_update = False
        for a, b, c, d in self.openings.values():
            self.xs.extend([a, c])
            self.ys.extend([b, d])
        xs = grid(self.w, self.size, self.xs)
        ys = grid(self.h, self.size, self.ys)
        cells = [(x, y, u, v) for y, v in zip(ys, ys[1:]) for x, u in zip(xs, xs[1:])
                 if not any(a <= x and u <= c and b <= y and v <= d
                            for a, b, c, d in self.openings.values())]
        corners = [[(x, y), (u, y), (u, v), (x, v)] for x, y, u, v in cells]
        used = {p for cell in corners for p in cell}
        keys = {}
        i, j = self.axes
        for y in ys:
            for x in xs:
                if (x, y) in used:
                    xyz = list(self.origin)
                    xyz[i] += x
                    xyz[j] += y
                    key = self.model.add_node(next(self.node_names), *xyz)
                    keys[x, y] = key
                    self.nodes[key] = self.model.nodes[key]
        for cell in corners:
            key = self.model._surface(next(self.element_names), [keys[p] for p in cell],
                                      *self.args, self.plates)
            self.elements[key] = self.items[key]
        self.generated = True
