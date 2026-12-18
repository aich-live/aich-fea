"""Exercise the release tests against the installed facade.
Only the model import and graphical operations are changed.
"""
import hashlib
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.request import urlopen

import pytest

REV = "601eabc8c2e0d861e3dcede2e99c00e6a2793ab4"
ROOT = f"https://raw.githubusercontent.com/JWock82/Pynite/{REV}/Testing/"


def fetch(line):
    digest, filename = line.split()
    with urlopen(ROOT + filename, timeout=60) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(filename)
    source = data.decode("utf-8-sig")
    source = source.replace("from Pynite import FEModel3D, Section",
                            "from Pynite import Section\nfrom Pynite import FEModel3D")
    source = re.sub(r"from Pynite(?:\.FEModel3D)? import FEModel3D",
                    "from aich_fea.compat import FEModel3D", source)
    lines = [s for s in source.splitlines() if not s.strip().startswith(
        ("from Pynite.Rendering import Renderer", "from Pynite.Visualization import Renderer",
         "matplotlib.use(", "rndr = Renderer(", "rndr."))]
    return filename, "\n".join(lines)


if __name__ == "__main__":
    manifest = Path(__file__).with_suffix(".sha256").read_text().splitlines()
    with TemporaryDirectory() as directory, ThreadPoolExecutor(5) as pool:
        for name, source in pool.map(fetch, manifest):
            Path(directory, name).write_text(source, encoding="utf8")
        sys.exit(pytest.main([directory, "-q", "--tb=short", *sys.argv[1:]]))
