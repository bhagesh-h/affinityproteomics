"""Every package that the scripts load has a row in docs/development/licences.md."""

import re
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
# Part of R itself
BASE_R = {"stats", "utils", "tools", "parallel", "splines", "methods", "grid", "base", "graphics", "grDevices", "stats4"}
# Name in Python: name of the package
PYTHON = {"yaml": "PyYAML", "pyarrow": "Apache Arrow", "numpy": "NumPy"}
R = {"arrow": "Apache Arrow"}


def listed():
    text = (ROOT / "docs/development/licences.md").read_text(encoding="utf-8").split("## Data that the pipeline downloads")[0]
    rows = [line.split("|") for line in text.splitlines() if line.startswith("| ") and not line.startswith("| ---")]
    return {name.strip(): row[2].strip() for row in rows for name in row[1].split(",")}


class Licences(unittest.TestCase):
    def test_python(self):
        own = {path.stem for path in (ROOT / "bin").glob("*.py")}
        used = {name for path in (ROOT / "bin").glob("*.py") for name in re.findall(r"^\s*(?:import|from) (\w+)", path.read_text(encoding="utf-8"), re.M)}
        used = {PYTHON.get(name, name) for name in used - own - sys.stdlib_module_names}
        self.assertGreater(len(used), 3)
        self.assertEqual(used - set(listed()), set())

    def test_r(self):
        files = [*(ROOT / "bin").glob("*.R"), *(ROOT / "assets").glob("*.qmd"), *(ROOT / "modules/local").rglob("*.R")]
        used = set()
        for path in files:
            code = re.sub(r"#.*", "", path.read_text(encoding="utf-8"))
            used |= set(re.findall(r"(?:library|requireNamespace)\([\"']?([A-Za-z][\w.]+)", code)) | set(re.findall(r"\b([A-Za-z][A-Za-z0-9.]+):::?[A-Za-z]", code))
        used = {R.get(name, name) for name in used - BASE_R}
        self.assertGreater(len(used), 15)
        self.assertEqual(used - set(listed()), set())

    def test_every_row_has_a_licence(self):
        self.assertEqual([name for name, licence in listed().items() if not licence], [])


if __name__ == "__main__":
    unittest.main()
