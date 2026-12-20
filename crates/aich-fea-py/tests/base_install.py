"""Exercise the installed wheel before any test dependencies are installed.
Run directly in an isolated environment without NumPy.
"""
import sys
from importlib import import_module
from importlib.util import find_spec
from pathlib import Path

assert find_spec("numpy") is None

import aich_fea
from aich_fea.elastic import Elastic

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "tools/parity"))
from models import building

frame = building(1, 2)
assert aich_fea.solve(frame)[0]["name"] == "Case 1"
assert aich_fea.pdelta(frame)[0]["members"]
assert aich_fea.pdelta(frame, chord_only=True)[0]["members"]
assert len(aich_fea.modal(frame, 2)) == 2

for module in ("sections", "editing", "surfaces", "compat", "member", "generators", "elastic"):
    try:
        if module == "elastic":
            Elastic().D()
        else:
            import_module(f"aich_fea.{module}")
    except ImportError as error:
        assert "aich-fea[numpy]" in str(error), error
    else:
        raise AssertionError(f"{module} did not require NumPy")
