"""Wall times including JSON I/O, excluding grid generation.
Use the profile argument for a single large linear solve.
"""
import json
import os
import subprocess
import sys
import time
from models import building


def timed(size, analysis, threads):
    data = building(size)
    data["modes"] = 3
    raw = json.dumps(data).encode()
    env = dict(os.environ, RAYON_NUM_THREADS=str(threads))
    start = time.perf_counter()
    subprocess.run([sys.argv[1], "--analysis", analysis], input=raw,
                   stdout=subprocess.DEVNULL, env=env, check=True)
    print(size, (size+1)*150, analysis, threads, time.perf_counter()-start, flush=True)


if __name__ == "__main__":
    count = len(os.sched_getaffinity(0))
    if sys.argv[-1] == "profile":
        timed(332, "linear", count)
    else:
        for levels in (1, 5, 20, 80, 332, 1332):
            for workers in (1, count):
                timed(levels, "linear", workers)
            if levels <= 20:
                for kind in ("pdelta", "modal"):
                    timed(levels, kind, count)
