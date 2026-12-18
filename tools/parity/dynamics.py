"""Time connected five-by-five building grids.
Include serialization, process startup and response recovery. Report wall seconds.
"""
import json
import subprocess
import sys
import time


from models import building


def frame(levels):
    data = building(levels)
    data.update(modes=2, spectrum=dict(table=[[0, 1]], directions=[2], damping=.05))
    return data


for size in (1, 5, 20, 80, 332):
    data = json.dumps(frame(size)).encode()
    for name in ("buckling", "spectrum"):
        start = time.perf_counter()
        subprocess.run([sys.argv[1], "--analysis", name], input=data, stdout=subprocess.DEVNULL, check=True)
        print(150*(size+1), name, round(time.perf_counter()-start, 4), flush=True)
