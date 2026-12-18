"""Local frame transformations and elastic stiffness.
Cache piecewise load integrals on the first section query.
"""
import math

import numpy as np

from .sections import Diagram


class Member:
    def __init__(self, index, ends, material, section, rotation):
        self.index = index
        self.material = material
        self.section = section
        self.loads = []
        self.weights = []
        self.results = {}
        self.parts = []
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
        length = self.length
        k = np.zeros((12, 12))
        for i, value in [(0, self.ea), (3, self.material["g"]*self.section["j"])]:
            k[np.ix_([i, i+6], [i, i+6])] = value/length * np.array([[1, -1], [-1, 1]])
        if "axial_spring" in self.data:
            k[3, 3] = k[9, 9] = k[3, 9] = k[9, 3] = 0.
            transform = np.kron(np.eye(4), self.axes())
            return transform.T @ k @ transform
        for i, h, ei in [(1, length, self.ei[0]), (2, -length, self.ei[1])]:
            areas = self.data.get("shear_areas")
            phi = 12*ei/(self.material["g"]*areas[i-1]*length**2) if areas else 0.
            idx = [i, 6-i, i+6, 12-i]
            k[np.ix_(idx, idx)] = ei/length**3/(1+phi) * np.array([
                [12, 6*h, -12, 6*h], [6*h, (4+phi)*h*h, -6*h, (2-phi)*h*h],
                [-12, -6*h, 12, -6*h], [6*h, (2-phi)*h*h, -6*h, (4+phi)*h*h]])
        for i in np.flatnonzero(self.data["releases"]):
            k -= np.outer(k[i], k[i])/k[i, i]
        transform = np.kron(np.eye(4), self.axes())
        return transform.T @ k @ transform

    def geometric(self, d):
        length = self.length
        g = np.zeros(12)
        polar = (self.section["iy"] + self.section["iz"])/self.section["a"]
        g[0] = d[0]-d[6]
        g[3] = polar*(d[3]-d[9])
        for i, h in [(1, length), (2, -length)]:
            j = 6-i
            v = d[i]-d[i+6]
            g[i] = 1.2*v + h*(d[j]+d[j+6])/10
            for p, q in [(j, j+6), (j+6, j)]:
                g[p] = h*v/10 + h*h*(4*d[p]-d[q])/30
        g[6:10] = -g[:4]
        return g * self.ea/length**2

    def store(self, name, factors, u, ends, first, reactions):
        ids = self.data["nodes"]
        forces = np.array(ends).flatten()
        correction = np.zeros(2)
        if first is not None and forces.any() and "axial_spring" not in self.data:
            t = np.kron(np.eye(4), self.axes())
            d = t @ u[ids].flatten()
            initial = t @ first[ids].flatten()
            g = self.geometric(d)
            change = g*((d[6]-d[0]) - (initial[6]-initial[0]))
            reactions[ids] += (t.T @ change).reshape(2, 6)
            forces += change
            kg = g*(d[6]-d[0])
            correction = (kg[[5,4]] - kg[[11,10]]/2)*[1,-1]*self.length/(3*self.ei)
        self.results[name] = (factors, u[ids], forces, first is not None, correction)

    def split(self, a, b, x, y):
        p = Member(self.index, [a, b], self.material, self.section, math.degrees(self.data["roll"]))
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
        self.parts.append((x, p))

    def diagram(self, name):
        if self.parts:
            return Physical(self.parts, name)
        if not isinstance(name, str):
            raise NotImplementedError("combo_tags")
        result = self.results[name]
        if isinstance(result, tuple):
            result = self.results[name] = Diagram(self, *result)
        return result

    def axial(self, x, combo_name="Combo 1"):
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
