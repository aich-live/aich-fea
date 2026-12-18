"""Time the same generated buildings through both named APIs and serial WASM.
Run from the repository root with the wheel installed and npm package built.
"""
import json
import subprocess
from time import perf_counter

from aich_fea.compat import FEModel3D
from compare import building, reference


def elapsed(data, **options):
    start = perf_counter()
    reference(data, **options)
    return perf_counter()-start


def wasm(data):
    script = """
    import {solve} from './crates/aich-fea-wasm/index.js'
    import {readFileSync} from 'node:fs'
    const model = JSON.parse(readFileSync(0, 'utf8'))
    const start = performance.now()
    const results = solve(model)
    const seconds = (performance.now()-start)/1000
    if (!results[0].members.length) throw Error('missing results')
    console.log(seconds)
    """
    return float(subprocess.check_output(["node", "--input-type=module", "-e", script],
                                         input=json.dumps(data).encode()))


if __name__ == "__main__":
    print("levels reference facade wasm")
    for levels in [1, 5, 10, 20, 40, 80]:
        data = building(levels)
        print(levels, elapsed(data), elapsed(data, factory=FEModel3D), wasm(data), flush=True)
