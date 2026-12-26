#!/usr/bin/env python3
"""Unit tests of the grades and of the comparison of models, with small made-up result tables."""

import csv
import gzip
import io
import itertools
import json
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

import pandas as pd
import yaml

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


class Scores(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        base = [0.0, 1.0, 2.0, 3.0]
        samples = [f"s|{n}" for n in range(4)]
        # C has two assays. The second one has fewer values below the limit of detection
        rows = {"O1": base, "O2": [10 * x for x in base], "O3": base[::-1], "O4": base, "O5": [1.0] * 4}
        pd.DataFrame.from_dict(rows, orient="index", columns=samples).rename_axis("feature_id").to_csv(self.work / "matrix.tsv", sep="\t")
        pd.DataFrame({"feature_id": list(rows), "uniprot": ["A", "B_X", "C", "C", "D"], "assay": ["GA", "GB", "GC", "GC", "GD"], "percent_below_lod": [0, 0, 60, 10, 0]}).to_csv(self.work / "features.tsv", sep="\t", index=False)
        pd.DataFrame({"sample": samples, "dataset": "s", "sample_id": list("0123"), "plate": "P"}).to_csv(self.work / "samples.tsv", sep="\t", index=False)
        (self.work / "own.gmt").write_text("UP\tx\tA\tX\tC\tNOT_MEASURED\nFEW\tx\tA\tD\n")
        (self.work / "all.gmt").write_text("FOUND\tx\tGA\tGB\tGC\nNOT_CHOSEN\tx\tGA\tGB\tGC\n")
        pd.DataFrame({"set": ["NOT_CHOSEN", "FOUND"], "fdr": [0.01, 0.02], "representative": ["no", "yes"]}).to_csv(self.work / "tested.tsv", sep="\t", index=False)

    def scores(self, *extra):
        result = script("npx_scores.py", "--matrix", "matrix.tsv", "--features", "features.tsv", "--samples", "samples.tsv", "--prefix", "out", *extra, cwd=self.work)
        self.assertEqual(result.returncode, 0, result.stderr)
        return pd.read_csv(self.work / "out_scored_sets.tsv", sep="\t").set_index("set"), pd.read_csv(self.work / "out_scores.tsv", sep="\t")

    def test_scores(self):
        sets, scores = self.scores("--chosen", "own.gmt", "--collections", "all.gmt", "--gene_sets", "tested.tsv")
        self.assertEqual(sets["measured"].to_dict(), {"UP": 3, "FEW": 1, "FOUND": 3})
        self.assertEqual(sets["origin"].to_dict(), {"UP": "chosen_before", "FEW": "chosen_before", "FOUND": "found_in_this_data"})
        self.assertIn("fewer than 3", sets.loc["FEW", "scored"])
        self.assertEqual(scores.columns.tolist(), ["sample", "dataset", "sample_id", "set", "origin", "score"])
        up = scores.loc[scores["set"] == "UP", "score"]
        self.assertAlmostEqual(up.std(), 1, places=5)
        self.assertTrue(up.is_monotonic_increasing)
        # Only the sets that were chosen before go to the models
        self.assertEqual(pd.read_parquet(self.work / "out_scores.parquet")["feature_id"].unique().tolist(), ["UP"])

    def test_set_that_was_chosen_and_found(self):
        (self.work / "both.gmt").write_text("FOUND\tx\tGA\tGB\tGC\n")
        sets, scores = self.scores("--chosen", "both.gmt", "--collections", "all.gmt", "--gene_sets", "tested.tsv")
        self.assertEqual(sets["origin"].to_dict(), {"FOUND": "chosen_before"})
        self.assertEqual(len(scores), 4)

    def test_only_found_sets(self):
        self.scores("--collections", "all.gmt", "--gene_sets", "tested.tsv")
        self.assertFalse((self.work / "out_scores.parquet").exists())


class Context(unittest.TestCase):
    """Small copies of the public files, with the same columns."""

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        names = ["Gene", "Gene description", "Uniprot", "Protein class", "RNA tissue specificity", "RNA tissue specific nTPM", "RNA blood cell specificity", "RNA blood cell specific nTPM", "Secretome location"]
        rows = [
            ["AAA", "Protein a", "P1", "Plasma proteins, Predicted secreted proteins", "Tissue enriched", "kidney: 3.5;liver: 47.6", "Not detected in immune cells", "", "Secreted to blood"],
            ["BBB", 'Protein "b"', "P2, P9", "FDA approved drug targets, Predicted membrane proteins", "Low tissue specificity", "", "Immune cell enriched", "T-cells: 5.0", ""],
            ["CCC", "Protein c", "P3", "Predicted intracellular proteins", "Tissue enhanced", "liver: 2.0", "Low immune cell specificity", "", ""],
            ["DDD", "Protein d", "P4", "Predicted intracellular proteins", "Group enriched", "brain: 4.0;eye: 3.0;lung: 1.0;skin: 2.0", "Low immune cell specificity", "", ""],
        ]
        text = io.StringIO()
        writer = csv.writer(text, delimiter="\t", lineterminator="\n")
        writer.writerows([names, *rows])
        with zipfile.ZipFile(self.work / "atlas.zip", "w") as archive:
            archive.writestr("atlas.tsv", text.getvalue())
        with gzip.open(self.work / "info.gz", "wt") as handle:
            handle.write("#id\tname\tsize\tannotation\n1\tAAA\t9\tProtein a; Carries things (By similarity). " + "Very long text. " * 30 + "\n2\tBBB\t9\tProtein b\n3\tCCC\t9\tProtein c; Short.\n4\tDDD\t9\tProtein d\n")
        with gzip.open(self.work / "links.gz", "wt") as handle:
            handle.write("protein1 protein2 combined_score\n1 2 900\n2 1 900\n1 4 950\n4 1 950\n1 3 699\n3 1 699\n")
        files = {"human_protein_atlas": "atlas.zip", "string_proteins": "info.gz", "string_links": "links.gz"}
        self.sources = {name: {"version": "1", "licence": "CC BY 4.0", "url": (self.work / file).as_uri(), "pause": 0} for name, file in files.items()}
        pd.DataFrame({"uniprot": ["P2", "P8_P1_P4", "P7"], "assay": ["BBB", "COMPLEX", "ZZZ"]}).to_csv(self.work / "features.tsv", sep="\t", index=False)

    def context(self, *extra):
        (self.work / "sources.yml").write_text(yaml.safe_dump(self.sources))
        return script("npx_context.py", "--features", "features.tsv", "--sources", "sources.yml", *extra, cwd=self.work)

    def test_download(self):
        result = self.context()
        self.assertEqual(result.returncode, 0, result.stderr)
        table = pd.read_csv(self.work / "protein_context.tsv", sep="\t", keep_default_na=False).set_index("uniprot")
        self.assertEqual(table.index.tolist(), ["P2", "P7", "P8_P1_P4"])
        one = table.loc["P8_P1_P4"]
        self.assertEqual(one[["name", "location", "tissues", "drug_target", "linked_to"]].tolist(), ["Protein a", "released into the blood", "liver, kidney", "no", "BBB"])
        self.assertTrue(one["function"].startswith("Carries things. Very long text."))
        self.assertLessEqual(len(one["function"]), 220)
        self.assertEqual(table.loc["P2", ["name", "function", "location", "blood_cells", "drug_target", "linked_to"]].tolist(), ['Protein "b"', "", "in the membrane of cells", "T-cells", "yes", "COMPLEX"])
        self.assertEqual("".join(table.loc["P7"].tolist()), "ZZZ")
        self.assertEqual((self.work / "protein_links.tsv").read_text(), "protein_1\tprotein_2\tscore\nBBB\tCOMPLEX\t900\n")
        # The table can be used again without a download
        (self.work / "protein_context.tsv").rename(self.work / "own.tsv")
        self.sources = {}
        self.assertEqual(self.context("--annotation", "own.tsv").returncode, 0)
        self.assertEqual((self.work / "protein_context.tsv").read_text(), (self.work / "own.tsv").read_text())

    def test_tissues_as_gene_sets(self):
        atlas = {**self.sources["human_protein_atlas"], "format": "human_protein_atlas"}
        (self.work / "sets.yml").write_text(yaml.safe_dump({"tissue": atlas, "blood_cells": atlas}))
        result = script("npx_genesets.py", "--sources", "sets.yml", "--collections", "tissue,blood_cells", cwd=self.work)
        self.assertEqual(result.returncode, 0, result.stderr)
        # CCC is only a little more active in the liver. DDD belongs to a group of four tissues, and none of them is left out
        inside = [[f"{name} (from inside or the surface of cells)", "DDD"] for name in ("brain", "eye", "lung", "skin")]
        self.assertEqual(sorted(line.split("\t")[0::2] for line in (self.work / "tissue.gmt").read_text().splitlines()), sorted([["kidney (released)", "AAA"], ["liver (released)", "AAA"], *inside]))
        self.assertEqual((self.work / "blood_cells.gmt").read_text(), "T-cells (from inside or the surface of cells)\tmainly made here, Human Protein Atlas\tBBB\n")

    def test_changed_or_missing_files(self):
        self.sources["string_links"]["sha256"] = "0"
        self.assertRegex(self.context().stderr, "ERROR: The file of 'string_links' is not the expected one .* --context_annotation")
        self.sources["string_links"]["url"] += "x"
        self.assertRegex(self.context().stderr, "ERROR: 'string_links' could not be downloaded .* --skip_context")


if __name__ == "__main__":
    main()
