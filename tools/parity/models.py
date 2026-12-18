"""Generate single-case spatial frames in the public JSON format.
Y is up. Member directions follow increasing grid coordinates.
"""

import random


def building(levels, width=5, seed=None):
    rng = random.Random(seed)
    nodes, members, nodal, loads = [], [], [], []
    size = width * width
    for level in range(levels + 1):
        for z in range(width):
            for x in range(width):
                n = len(nodes)
                xyz = [4*x, 3*level, 5*z]
                if seed is not None and level:
                    xyz = [v + rng.uniform(-0.25, 0.25) for v in xyz]
                nodes.append(dict(xyz=xyz, fixed=[not level]*6))
                if not level:
                    continue
                force = [rng.uniform(-10, 10) for _ in range(6)] if seed is not None else [1,-10,2,0,0,0]
                nodal.append([n, force])
                for step in [size, 1 if x else 0, width if z else 0]:
                    if not step:
                        continue
                    member = dict(nodes=[n-step,n], material=0, section=0, reference=[0,1,0])
                    if step == size and seed is None:
                        member["reference"] = [-1,0,0]
                    members.append(member)
                    if seed is not None and step != size:
                        loads.append(dict(member=len(members)-1, start=1.2, force=[2,-4,3],
                                          **{"global": bool(seed % 2)}))
                        loads.append(dict(member=len(members)-1, start=0.4, end=2.7,
                                          force=[0,-2,1], end_force=[0,-5,3]))
    return dict(nodes=nodes, members=members, cases=[dict(name="Case 1", nodal=nodal, loads=loads)],
                materials=[dict(e=210e6,g=81e6,nu=0.2962962962962963,density=78)],
                sections=[dict(a=0.01,iy=7e-5,iz=9e-5,j=5e-5)])
