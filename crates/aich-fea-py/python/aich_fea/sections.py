"""Integrate local load polynomials between consecutive discontinuities.
Store both sides of jumps for extrema and use the right limit inside a span.
"""
from ._numpy import np


class Segment:
    def __init__(self, member, start, end, force, moment, w, gradient):
        self.start = start
        self.h = end-start
        areas = member.data.get("shear_areas")
        self.flex = 1/(member.material["g"]*np.array(areas)) if areas else None
        self.ea = member.ea
        self.ei = member.ei
        self.f = force.copy()
        self.m = moment.copy()
        self.w = w
        self.g = gradient
        self.p = np.zeros(2)

    def force(self, x):
        return self.f + x*(self.w + x*self.g/2)

    def integral(self, x):
        return x*(self.f + x*(self.w/2 + x*self.g/6))

    def displacement(self, x):
        bend = -self.m/2 + x*(self.f[1:]/6 + x*(self.w[1:]/24 + x*self.g[1:]/120))
        change = (self.slope*x + bend*x*x/self.ei)/(1 + self.p*x*x/(2*self.ei))
        if self.flex is not None:
            change -= self.integral(x)[1:]*self.flex
        return self.origin[1:] + change

    def advance(self):
        x = self.h
        transverse = self.displacement(x)
        axial = self.origin[0] - self.integral(x)[0]/self.ea
        rotation = x*(self.f[1:]/2 + x*(self.w[1:]/6 + x*self.g[1:]/24))
        rotation -= self.m + self.p*(transverse-self.origin[1:])
        return np.r_[axial, transverse], self.slope + x*rotation/self.ei

    def value(self, key, x, upper=False):
        axis = "xyz".index(key[1])
        if key[0].lower() == "r":
            if axis == 0:
                return self.twist - x*self.rate
            i = 2-axis
            rotation = x*(self.f[1:]/2 + x*(self.w[1:]/6 + x*self.g[1:]/24))
            rotation -= self.m + self.p*(self.displacement(x)-self.origin[1:])
            return (self.slope+x*rotation/self.ei)[i]*(1 if axis == 2 else -1)
        if key[0] == "F":
            return self.force(x)[axis]
        if key[0] == "d":
            if not axis:
                return self.origin[0] - self.integral(x)[0]/self.ea
            return self.displacement(x)[axis-1]
        moment = self.m - self.integral(x)[1:]
        if not (upper and key == "My"):
            moment += self.p*(self.displacement(x)-self.origin[1:])
        return moment[2-axis]

    def candidates(self, key):
        yield 0.
        yield self.h
        axis = "xyz".index(key[1])
        if key[0] == "F":
            coefficients = [self.g[axis], self.w[axis]]
        else:
            i = 3-axis
            coefficients = [self.g[i]/2, self.w[i], self.f[i]]
        for x in np.roots(coefficients):
            if np.isreal(x) and 0 < x.real < self.h:
                yield x.real


class Diagram:
    def __init__(self, member, factors, u, forces, second, correction):
        self.length = member.L()
        self.torque = forces[3]
        axes = member.axes()
        local = u.reshape(4, 3) @ axes.T
        self.segments = list(self.split(member, axes, factors, forces))
        rate = self.torque/(member.material["g"]*member.section["j"])
        for segment in self.segments:
            segment.rate = rate
            segment.twist = local[1, 0]-rate*segment.start
        slope = local[1, [2, 1]] * [1, -1] + correction
        if any(member.data["releases"]):
            end = self.integrate(local[0], slope, False)
            slope += (local[2, 1:]-end[1:])/self.length
        self.integrate(local[0], slope, second)

    def integrate(self, origin, slope, second):
        for segment in self.segments:
            segment.origin = origin
            segment.slope = slope
            if second:
                segment.p = np.array([segment.f[0], segment.axial_y])
            origin, slope = segment.advance()
        return origin

    def split(self, member, axes, factors, forces):
        breaks = {0., self.length}
        loads = []
        for case, load in member.loads:
            a = load["start"]
            b = load.get("end", a)
            breaks.update([a, b])
            transform = axes if load["global"] else np.eye(3)
            k = factors.get(case, 0.)
            left = k*(transform @ load["force"])
            right = k*(transform @ load.get("end_force", load["force"]))
            loads.append((a, b, left, right))
        points = sorted(breaks)
        force = forces[:3].copy()
        moment = forces[[5, 4]] * [1, -1]
        axial_points = 0.
        for start, end in zip(points, points[1:]):
            w = np.zeros(3)
            gradient = np.zeros(3)
            for a, b, left, right in loads:
                if start == a == b:
                    force += left
                    axial_points += left[0]
                if a <= start < b:
                    g = (right-left)/(b-a)
                    w += left + (start-a)*g
                    gradient += g
            segment = Segment(member, start, end, force, moment, w, gradient)
            segment.axial_y = force[0] - axial_points
            yield segment
            force = segment.force(segment.h)
            moment -= segment.integral(segment.h)[1:]

    def at(self, key, x):
        if key == "Mx":
            return self.torque
        for segment in reversed(self.segments):
            if round(segment.start, 10) <= round(x, 10) <= round(self.length, 10):
                return segment.value(key, x-segment.start)
        raise ValueError("outside member")

    def extreme(self, key, op):
        if key == "Mx":
            return self.torque
        if key.startswith("d"):
            return op(self.at(key, self.length*i/99) for i in range(100))
        return op(s.value(key, x, op is max) for s in self.segments for x in s.candidates(key))


def geometric(member, d):
    length = member.length
    g = np.zeros(12)
    polar = (member.section["iy"] + member.section["iz"])/member.section["a"]
    g[0] = d[0]-d[6]
    g[3] = polar*(d[3]-d[9])
    for i, h in [(1, length), (2, -length)]:
        j = 6-i
        v = d[i]-d[i+6]
        g[i] = 1.2*v + h*(d[j]+d[j+6])/10
        for p, q in [(j, j+6), (j+6, j)]:
            g[p] = h*v/10 + h*h*(4*d[p]-d[q])/30
    g[6:10] = -g[:4]
    return g * member.ea/length**2
