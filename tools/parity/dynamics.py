"""Time independent fixed-base columns with six free coordinates per tip.
Include serialization, process startup and response recovery. Report wall seconds.
"""
import json
import subprocess
import sys
import time


def frame(count):
    nodes, members, nodal = [], [], []
    for i in range(count):
        nodes.append(dict(xyz=[0, i, 0], fixed=[True]*6))
        nodes.append(dict(xyz=[1, i, 0], mass=[1, 1, 1, 0, 0, 0]))
        members.append(dict(nodes=[2*i, 2*i+1], material=int(i >= 2), section=0))
        nodal.append([2*i+1, [-1, 0, 0, 0, 0, 0]])
    return dict(nodes=nodes, members=members, cases=[dict(name="P", nodal=nodal)],
                materials=[dict(e=e, g=e/2.5, nu=.25, density=0) for e in (1e6, 1e8)],
                sections=[dict(a=1, iy=.001, iz=.002, j=.003)], modes=2,
                spectrum=dict(table=[[0, 1]], directions=[2], damping=.05))


for size in (100, 1000, 8333):
    data = json.dumps(frame(size)).encode()
    for name in ("buckling", "spectrum"):
        start = time.perf_counter()
        subprocess.run([sys.argv[1], "--analysis", name], input=data, stdout=subprocess.DEVNULL, check=True)
        print(6*size, name, round(time.perf_counter()-start, 4), flush=True)
