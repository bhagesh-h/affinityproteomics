#!/usr/bin/env python3
"""Unit tests of the grades and of the comparison of models, with small made-up result tables."""

import itertools
import json
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_npx_reader import REPO, main, script  # noqa: E402


class Results(unittest.TestCase):
    """Six proteins and one comparison. The first five are significant."""

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        self.results = pd.DataFrame({
            "analysis": "study", "model": "group", "contrast": "case-control", "kind": "main", "feature_id": [f"OID{n}" for n in range(6)], "uniprot": [f"P{n}" for n in range(6)], "assay": [f"GENE{n}" for n in range(6)],
            "direction": "higher in cases", "effect": 1.0, "ci_low": 0.5, "ci_high": 1.5, "p": 0.001, "fdr": 0.01, "significant": ["yes"] * 5 + ["no"], "percent_below_lod": 0.0, "lod_check": "not_needed",
        })  # fmt: skip
        self.robust = pd.DataFrame({"model": "group", "contrast": "case-control", "feature_id": [f"OID{n}" for n in range(5)], "check": "ranks", "result": "pass"})
        self.context = pd.DataFrame({"analysis": "study", "model": "group", "contrast": ["case-control"], "tested": 6, "significant": 5, "up": 5, "down": 0, "detectable_effect": 0.5, "p_values": "The P values are distributed as expected."})
        self.design = pd.DataFrame(columns=["check", "status", "detail"])
        self.model = {"analysis": "study", "name": "group", "question": "Do protein levels differ?", "status": "done", "reason": "", "sentence": "", "trait": "group", "trait_type": "binary", "unit_size": 1}

    def interpret(self, study=None):
        for name in ("results", "robust", "context", "design"):
            getattr(self, name).to_csv(self.work / f"{name}.tsv", sep="\t", index=False)
        (self.work / "model.json").write_text(json.dumps(self.model))
        extra = []
        if study is not None:
            study.to_csv(self.work / "other.csv", index=False)
            extra = ["--replication", "other.csv"]
        result = script("npx_interpret.py", "--results", "results.tsv", "--model", "model.json", "--design", "design.tsv", "--context", "context.tsv", "--robustness", "robust.tsv", "--rules", REPO / "assets/evidence_rules.yml", "--prefix", "out", *extra, cwd=self.work)
        self.assertEqual(result.returncode, 0, result.stderr)
        return pd.read_csv(self.work / "out_graded.tsv", sep="\t", keep_default_na=False), json.loads((self.work / "out_summary.json").read_text())

    def test_no_grade_a_without_an_independent_study(self):
        graded, _ = self.interpret()
        self.assertEqual(graded["evidence"].tolist(), ["B"] * 5 + [""])
        self.assertNotIn("replicated", graded)

    def test_independent_study(self):
        self.robust.loc[4, "result"] = "fail"
        other = pd.DataFrame({"uniprot": ["P0", "P1", "P2", "P4"], "effect": [0.9, 0.1, -0.8, 0.9], "se": 0.2})
        graded, summary = self.interpret(other)
        self.assertEqual(graded["replicated"].tolist(), ["yes", "same_direction", "opposite_direction", "not_measured", "yes", "not_measured"])
        self.assertEqual(graded["evidence"].tolist(), ["A", "C", "C", "B", "C", ""])
        self.assertIn("opposite direction", graded.loc[2, "reasons"])
        self.assertAlmostEqual(float(graded.loc[1, "replication_p"]), 0.617075, places=5)
        text = summary["comparisons"][0]["summary"]
        self.assertIn("4 of the 5 were measured in the independent study. 2 of these were found again", text)
        self.assertEqual(summary["warnings"], [])

    def test_rows_of_other_models_are_left_out(self):
        other = pd.DataFrame({"model": ["group", "age"], "uniprot": ["P0", "P1"], "effect": 0.9, "se": 0.2})
        graded, _ = self.interpret(other)
        self.assertEqual(graded["evidence"].tolist(), ["A"] + ["B"] * 4 + [""])

    def test_comparison_that_is_not_clear(self):
        second = self.results.assign(contrast="other-control")
        self.results = pd.concat([self.results, second], ignore_index=True)
        self.context = pd.concat([self.context, self.context.assign(contrast="other-control")], ignore_index=True)
        self.robust = pd.concat([self.robust, self.robust.assign(contrast="other-control")], ignore_index=True)
        other = pd.DataFrame({"uniprot": ["P0"], "effect": 0.9, "se": 0.2})
        graded, summary = self.interpret(other)
        self.assertNotIn("A", graded["evidence"].tolist())
        self.assertIn("must name one of them", summary["warnings"][0])
        graded, summary = self.interpret(other.assign(contrast="other-control"))
        self.assertEqual(graded.loc[graded["evidence"] == "A", "contrast"].tolist(), ["other-control"])
        _, summary = self.interpret(other.assign(contrast="wrong"))
        self.assertIn("None of its comparisons is part of this model: wrong", summary["warnings"][0])


class Compare(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)

    def compare(self, results, samples, traits):
        for number, table in enumerate(results):
            table.to_csv(self.work / f"r{number}.tsv", sep="\t", index=False)
        samples.to_csv(self.work / "samples.tsv", sep="\t", index=False)
        result = script("npx_compare.py", "--results", *(f"r{number}.tsv" for number in range(len(results))), "--samples", "samples.tsv", "--traits", *traits, cwd=self.work)
        self.assertEqual(result.returncode, 0, result.stderr)
        return pd.read_csv(self.work / "model_comparison.tsv", sep="\t"), pd.read_csv(self.work / "trait_links.tsv", sep="\t")

    def test_models(self):
        def one(model, sign, hits):
            return pd.DataFrame({"analysis": "study", "model": model, "contrast": "x", "kind": "main", "feature_id": [f"O{n:02d}" for n in range(20)], "uniprot": [f"P{n:02d}" for n in range(20)], "effect": [sign * (n - 9.5) for n in range(20)], "significant": ["yes" if n in hits else "no" for n in range(20)], "percent_below_lod": 0})

        models, traits = self.compare([one("a", 1, {0, 1, 2}), one("b", 1, {1, 2, 3}), one("c", -1, {0})], pd.DataFrame({"subject_id": ["1"], "a": ["2"]}), ["a", "b"])
        self.assertEqual(models[["model_1", "model_2", "significant_in_both", "same_direction_percent", "correlation_of_effects"]].to_numpy().tolist(), [["a", "b", 2, 100, 1], ["a", "c", 1, 0, -1], ["b", "c", 0, 0, -1]])
        self.assertEqual(len(traits), 0)

    def test_traits(self):
        rows = [{"subject_id": f"S{n}{m}", "group": "case" if n % 2 else "control", "again": "yes" if n % 2 else "no", "other": "x" if m else "y", "age": 30 + 10 * (n % 2) + m + n / 100, "score": -n - m / 10} for n, m in itertools.product(range(20), range(2))]
        samples = pd.DataFrame(rows)
        # The second visit of a person must not count
        samples = pd.concat([samples, samples.assign(again="no")], ignore_index=True)
        _, traits = self.compare([pd.DataFrame({"analysis": ["s"]})], samples, ["group", "again", "other", "age", "score"])
        found = traits.set_index(["trait_1", "trait_2"])
        self.assertAlmostEqual(found.loc[("again", "group"), "strength"], 1, places=6)
        self.assertAlmostEqual(found.loc[("group", "other"), "strength"], 0, places=6)
        self.assertGreater(found.loc[("age", "group"), "strength"], 0.8)
        self.assertEqual(found.loc[("age", "group"), "measure"], "correlation ratio of ranks")
        self.assertEqual(found.loc[("group", "other"), "related"], "no")
        self.assertEqual(found.loc[("age", "score"), "measure"], "rank correlation")
        self.assertTrue(found["people"].eq(40).all())


if __name__ == "__main__":
    main()
