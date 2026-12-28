"""No step can write into a file of the user.

Nextflow puts a link to each input into the folder of the task. If an output has the name of an input,
the step writes through the link into the original file. So files of the user get a folder of their own.
"""

import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
# Files that come directly from the user
USER = {
    "npx/inspect": {"npx_file"},
    "npx/harmonise": {"npx_file", "panel_annotation"},
    "npx/massspec": {"peptides"},
    "olinkanalyze/readwide": {"npx_file"},
    "olinkanalyze/lod": {"lod_file"},
    "npx/check": {"samples"},
    "npx/bridgeplan": {"id_map"},
    "npx/interpret": {"replication"},
    "npx/context": {"annotation"},
    "npx/compare": {"profiles"},
    "npx/genesets": {"gene_sets"},
    "npx/scores": {"chosen", "models"},
    "npx/activity": {"signatures"},
    "npx/omics": {"tables"},
    "npx/genetics": {"proteins", "outcome", "linkage"},
    "npx/positions": {"positions"},
    "npx/phenotypes": {"genotype_samples"},
    "npx/genotypes": {"genotypes"},
    "npx/pqtl": {"consequences", "published"},
}
# Files of the pipeline itself or of an earlier step. The names are fixed there
OWN = set(
    "platforms synonyms rules guidance markers sources notebook inspect npx samples features matrix rna blocks experiment members context links "
    "plan bridges shifts results model_json design robustness gene_sets vendor_lod vendor_status vendor_default assay_metrics sample_metrics identity flags "
    "people covariates positions phenotypes proteins predictions loco pgen pvar psam".split()
)


def inputs(path):
    """Name of each input file, and whether it has a folder of its own."""
    text = path.read_text(encoding="utf-8")
    text = re.sub(r"//.*", "", text[text.index("input:") : text.index("output:")])
    return {match[1]: "/" in (match[2] or "") for match in re.finditer(r"\bpath[ (]\s*(\w+)\s*(?:,\s*stageAs:\s*'([^']+)')?", text)}


class Inputs(unittest.TestCase):
    def test_files_of_the_user_have_their_own_folder(self):
        modules = {str(path.parent.relative_to(ROOT / "modules/local")): inputs(path) for path in (ROOT / "modules/local").glob("*/*/main.nf")}
        self.assertGreater(len(modules), 30)
        for name, own in USER.items():
            with self.subTest(name):
                self.assertEqual(own - set(modules[name]), set(), "not an input of this step")
                self.assertEqual({file for file in own if not modules[name][file]}, set())
        for name, found in modules.items():
            with self.subTest(name):
                # A new input: give it a folder with stageAs, or add its name to OWN if it never comes from the user
                self.assertEqual({file for file, folder in found.items() if not folder} - OWN, set())


if __name__ == "__main__":
    unittest.main()
