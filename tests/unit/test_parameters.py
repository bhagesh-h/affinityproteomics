"""The names that an option accepts are the names that the pipeline knows."""

import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


class Parameters(unittest.TestCase):
    def test_gene_set_collections(self):
        known = set(re.findall(r"^(\w+):", (ROOT / "assets/gene_set_sources.yml").read_text(encoding="utf-8"), re.M))
        self.assertGreater(len(known), 5)
        groups = json.loads((ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))["$defs"].values()
        option = next(group["properties"]["gene_set_collections"] for group in groups if "gene_set_collections" in group["properties"])
        self.assertEqual({name for name in known if not re.search(option["pattern"], name)}, set())
        self.assertRegex(",".join(sorted(known)), option["pattern"])
        self.assertNotRegex("other", option["pattern"])
        for name in known:
            self.assertIn(name, option["description"])


if __name__ == "__main__":
    unittest.main()
