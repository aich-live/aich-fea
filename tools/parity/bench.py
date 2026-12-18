"""Wall time for complete single-case building analyses.
Run each reference size in a child with a two-minute deadline.
"""

import itertools
import json
import platform
import subprocess
import sys
import time
from models import building


def timed(size):
    model = building(size)
    data = json.dumps(model).encode()
    start = time.perf_counter()
    result = subprocess.run([sys.argv[1]], input=data, stdout=subprocess.PIPE, check=True)
    elapsed = time.perf_counter()-start
    analysis = json.loads(result.stdout)[0]
    forces = [sum(v[i] for v in analysis["reactions"]) for i in range(3)]
    for actual, load in zip(forces, [1,-10,2]):
        if abs(actual + load*25*size) > 1e-4 * size:
            raise ValueError(forces)
    return elapsed


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[2].isdigit():
        from compare import reference
        data = building(int(sys.argv[2]))
        start = time.perf_counter()
        frame = reference(data)
        print(time.perf_counter()-start)
        sys.exit()
    print(platform.platform(), platform.python_version(), flush=True)
    active = True
    sizes = (1, 5, 10, 20, 40, 80, 160, 240, 332)
    if sys.argv[-1] == "--extend":
        sys.argv.pop()
        sizes = itertools.count(360, 40)
    for levels in sizes:
        elapsed = timed(levels) if levels <= 332 else "-"
        other = "-"
        if active:
            try:
                output = subprocess.check_output([sys.executable, *sys.argv, str(levels)], timeout=120)
                other = output.decode().strip()
            except subprocess.TimeoutExpired:
                active = False
                other = "timeout"
        print(levels, (levels+1)*150, elapsed, other, flush=True)
        if levels > 332 and not active:
            break
