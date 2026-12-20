"""Run the Python example shared by the README and documentation.
Compare its full standard output with the displayed result.
"""
import re
import subprocess
import sys
from pathlib import Path

readme = Path("README.md").read_text(encoding="utf-8")
pairs = re.findall(r"^```python\n(.*?)^```\n\n```text\n(.*?)^```$", readme, re.M | re.S)
assert len(pairs) == readme.count("```python") == 1
for code, expected in pairs:
    actual = subprocess.check_output([sys.executable, "-c", code], text=True)
    assert actual == expected, (actual, expected)
