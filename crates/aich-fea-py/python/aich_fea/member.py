"""Local frame transformations and elastic stiffness.
Cache piecewise load integrals on the first section query.
"""
import copy
import math

from ._numpy import np

from .sections import Diagram, geometric


class Member:
    def __init__(self, index, ends, material, section, rotation):
        self.index = index
        self.material = material
        self.section = section
        self.loads = []
        self.weights = []
        self.results = {}
        self.end_forces = {}
        self.parts = []
        self.active = {}
        self.PtLoads = []
        self.roll_degrees = rotation
        self.i_node, self.j_node = ends
        self.DistLoads, self.moments = [], []
        a, b = ends
        delta = np.subtract(b.xyz, a.xyz)
        self.length = math.sqrt(sum(v*v for v in delta))
        ref = [0., 1., 0.]
        if delta[0] == delta[2] == 0:
            ref = [-float(np.sign(delta[1])), 0., 0.]
        self.data = dict(nodes=[a.ID, b.ID], material=index, section=index, roll=math.radians(rotation),
                         reference=ref, releases=[False]*12)
        self.delta = delta
        self.ea = material["e"] * section["a"]
        self.ei = material["e"] * np.array([section["iz"], section["iy"]])

    def __getattr__(self, name):
        if name.startswith("_"):
            raise AttributeError(name)
        raise NotImplementedError(name)

    @property
    def ID(self):
        return self.index

    @property
    def rotation(self):
        return self.roll_degrees

    @rotation.setter
    def rotation(self, degrees):
        self.roll_degrees = degrees
        self.data["roll"] = math.radians(degrees)

    @property
    def Releases(self):
        return self.data["releases"]

    def refresh(self):
        self.active.clear()
        self.tension_only = self.data["tension_only"]
        self.comp_only = self.data["compression_only"]
        if "axial_spring" not in self.data:
            self.ea = self.material["e"]*self.section["a"]
            self.ei = self.material["e"]*np.array([self.section["iz"], self.section["iy"]])

    def is_active(self, u, ends, unilateral):
        if not unilateral or not (self.data["tension_only"] or self.data["compression_only"]):
            return True
        if np.any(ends):
            return True
        a, b = u[self.data["nodes"], :3]
        change = (b-a) @ self.delta
        return not ((self.data["tension_only"] and change < 0) or
                    (self.data["compression_only"] and change > 0))

    def L(self):
        return self.length

    def axes(self):
        x = self.delta / self.length
        z = np.cross(x, self.data["reference"])
        z /= np.linalg.norm(z)
        y = np.cross(z, x)
        c, s = math.cos(self.data["roll"]), math.sin(self.data["roll"])
        return np.array([x, c*y+s*z, c*z-s*y])

    def Ke(self):
        return self.T().T @ self.ke() @ self.T()

    def ke(self):
        length = self.length
        k = np.zeros((12, 12))
        for i, value in [(0, self.ea), (3, self.material["g"]*self.section["j"])]:
            k[np.ix_([i, i+6], [i, i+6])] = value/length * np.array([[1, -1], [-1, 1]])
        if "axial_spring" in self.data:
            k[3, 3] = k[9, 9] = k[3, 9] = k[9, 3] = 0.
            return k
        for i, h, ei in [(1, length, self.ei[0]), (2, -length, self.ei[1])]:
            areas = self.data.get("shear_areas")
            phi = 12*ei/(self.material["g"]*areas[i-1]*length**2) if areas else 0.
            idx = [i, 6-i, i+6, 12-i]
            k[np.ix_(idx, idx)] = ei/length**3/(1+phi) * np.array([
                [12, 6*h, -12, 6*h], [6*h, (4+phi)*h*h, -6*h, (2-phi)*h*h],
                [-12, -6*h, 12, -6*h], [6*h, (2-phi)*h*h, -6*h, (4+phi)*h*h]])
        for i in np.flatnonzero(self.data["releases"]):
            k -= np.outer(k[i], k[i])/k[i, i]
        return k

    def store(self, name, factors, u, ends, first, reactions):
        first = first if self.data.get("geometric", True) else None
        ids = self.data["nodes"]
        forces = np.array(ends).flatten()
        correction = np.zeros(2)
        if (first is not None and forces.any() and "axial_spring" not in self.data
                and not any(self.Releases)):
            t = np.kron(np.eye(4), self.axes())
            d = t @ u[ids].flatten()
            initial = t @ first[ids].flatten()
            g = geometric(self, d)
            change = g*((d[6]-d[0]) - (initial[6]-initial[0]))
            reactions[ids] += (t.T @ change).reshape(2, 6)
            forces += change
            kg = g*(d[6]-d[0])
            correction = (kg[[5,4]] - kg[[11,10]]/2)*[1,-1]*self.length/(3*self.ei)
        self.results[name] = (factors, u[ids], forces, first is not None, correction)
        self.end_forces[name] = forces.copy()

    def split(self, a, b, x, y):
        p = Member(self.index, [a, b], self.material, self.section, math.degrees(self.data["roll"]))
        p.data["geometric"] = self.data.get("geometric", True)
        for key in ("shear_areas", "tension_only", "compression_only"):
            p.data[key] = self.data[key]
        for i, node in enumerate([a, b]):
            if node.ID == self.data["nodes"][i]:
                end = slice(6*i, 6*i+6)
                p.data["releases"][end] = self.data["releases"][end]
        for case, q in self.loads:
            start = q["start"]
            if "end" not in q:
                if x <= start < y or start == y == self.length:
                    p.loads.append((case, dict(q, start=start-x)))
                continue
            lo, hi = max(x, start), min(y, q["end"])
            if hi > lo:
                force = np.array(q["force"])
                slope = (q["end_force"]-force)/(q["end"]-start)
                v = dict(q, start=lo-x, end=min(hi-x, p.L()), force=(force+slope*(lo-start)).tolist(),
                         end_force=(force+slope*(hi-start)).tolist())
                p.loads.append((case, v))
        p.name = self.name+chr(len(self.parts)+97)
        p.model = self.model
        p.refresh()
        self.parts.append((x, p))

    @property
    def sub_members(self):
        # A single span is still a separate part: editing it must not change the physical member.
        single = copy.copy(self)
        single.data = dict(self.data, releases=list(self.data["releases"]))
        return {self.name+chr(i+97): m for i, (_, m) in enumerate(self.parts or [(0., single)])}

    def find_member(self, x):
        if not 0 <= x <= self.L():
            raise ValueError("outside member")
        start, part = next((s, m) for s, m in reversed(self.parts or [(0., self)]) if x >= s)
        return part, x-start

    def diagram(self, name):
        if isinstance(name, list):
            return Envelope(self, name)
        if self.parts:
            return Physical(self.parts, name)
        if not isinstance(name, str):
            raise NotImplementedError("combo_tags")
        if not self.active.get(name, True):
            return Slack(self, name)
        result = self.results[name]
        if isinstance(result, tuple):
            result = self.results[name] = Diagram(self, *result)
        return result

    def T(self):
        return np.kron(np.eye(4), self.axes())

    def f(self, combo_name="Combo 1"):
        if self.parts:
            raise NotImplementedError("f on a split physical member: use sub_members")
        return self.end_forces[combo_name].reshape(12, 1).copy()

    def D(self, combo_name="Combo 1"):
        return np.array([[getattr(n, k)[combo_name]] for n in (self.i_node, self.j_node)
                         for k in "DX DY DZ RX RY RZ".split()])

    def d(self, combo_name="Combo 1"):
        return self.T() @ self.D(combo_name)

    _inactive_local_disp = d

    def rel_deflection(self, Direction, x, combo_name="Combo 1"):
        d = self.diagram(combo_name)
        r = x/self.L()
        return d.at(Direction, x)-(1-r)*d.at(Direction, 0.)-r*d.at(Direction, self.L())

    def shear_array(self, Direction, n_points, combo_name="Combo 1", x_array=None):
        xs = np.linspace(0., self.L(), n_points) if x_array is None else np.asarray(x_array)
        if np.any(xs < 0) or np.any(xs > self.L()):
            raise ValueError("outside member")
        d = self.diagram(combo_name)
        return np.vstack((xs, [d.at(Direction, x) for x in xs]))

    deflection_array = moment_array = rotation_array = shear_array

    def rel_deflection_array(self, Direction, n_points, combo_name="Combo 1", x_array=None):
        xs = np.linspace(0., self.L(), n_points) if x_array is None else np.asarray(x_array)
        return np.vstack((xs, [self.rel_deflection(Direction, x, combo_name) for x in xs]))

    def axial_array(self, n_points, combo_name="Combo 1", x_array=None):
        return self.shear_array("Fx", n_points, combo_name, x_array)

    def torque_array(self, n_points, combo_name="Combo 1", x_array=None):
        return self.shear_array("Mx", n_points, combo_name, x_array)

    def axial(self, x=0., combo_name="Combo 1"):
        if "axial_spring" in self.data and isinstance(x, str):
            combo_name, x = x, 0.
        return self.diagram(combo_name).at("Fx", x)

    def torque(self, x, combo_name="Combo 1"):
        return self.diagram(combo_name).at("Mx", x)

    def shear(self, Direction, x, combo_name="Combo 1"):
        return self.diagram(combo_name).at(Direction, x)

    moment = shear
    deflection = shear

    def max_axial(self, combo_tags="Combo 1"):
        return self.diagram(combo_tags).extreme("Fx", max)

    def max_torque(self, combo_tags="Combo 1"):
        return self.diagram(combo_tags).extreme("Mx", max)

    def max_shear(self, Direction, combo_tags="Combo 1"):
        return self.diagram(combo_tags).extreme(Direction, max)

    max_moment = max_shear
    max_deflection = max_shear

    def min_axial(self, combo_tags="Combo 1"):
        return self.diagram(combo_tags).extreme("Fx", min)

    def min_torque(self, combo_tags="Combo 1"):
        return self.diagram(combo_tags).extreme("Mx", min)

    def min_shear(self, Direction, combo_tags="Combo 1"):
        return self.diagram(combo_tags).extreme(Direction, min)

    min_moment = min_shear
    min_deflection = min_shear


class Physical:
    def __init__(self, parts, name):
        self.parts = [(x, p.diagram(name)) for x, p in parts]

    def at(self, key, x):
        for start, diagram in reversed(self.parts):
            if x >= start:
                return diagram.at(key, min(x-start, diagram.length))
        raise ValueError("negative station")

    def extreme(self, key, select):
        return select(d.extreme(key, select) for _, d in self.parts)


class Envelope:
    def __init__(self, member, tags):
        self.rows = [(name, member.diagram(name)) for name, c in member.model.combos.items()
                     if set(tags).intersection(c.combo_tags or [])]

    def extreme(self, key, select):
        return select(((d.extreme(key, select), name) for name, d in self.rows), key=lambda pair: pair[0])


class Slack:
    def __init__(self, member, name):
        self.ends = member.d(name).reshape(2, 6)
        self.length = member.L()

    def at(self, key, x):
        if not key.startswith("d"):
            return 0.
        a, b = self.ends[:, "xyz".index(key[1])]
        return a+(b-a)*x/self.length

    def extreme(self, key, select):
        return select(self.at(key, 0.), self.at(key, self.length))
