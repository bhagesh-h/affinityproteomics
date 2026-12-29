#!/usr/bin/env python3
"""Unit tests of the grades and of the comparison of models, with small made-up result tables."""

import csv
import gzip
import hashlib
import io
import itertools
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

import numpy as np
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

    def test_step_of_a_trait(self):
        """The text must not call one step of a logarithm one unit."""
        self.model |= {"trait": "dose", "trait_type": "continuous", "unit": None}
        words = {None: "for each unit", "log2": "for each doubling of dose", "log10": "for each tenfold rise of dose", "log1p": "for each step of 1 in the natural logarithm of dose + 1", "zscore": "for each 1 standard deviation of dose"}
        for how, text in words.items():
            self.model["transform"] = how
            self.interpret()
            self.assertIn(text, (self.work / "out_summary.md").read_text())

    def test_several_assays_of_one_protein(self):
        """They are one line of the short result, and separate rows of the table."""
        self.results.loc[:2, "uniprot"] = "P0"
        graded, answer = self.interpret()
        lines = answer["comparisons"][0]["top"]
        self.assertEqual([line.split(":")[0] for line in lines], ["GENE0", "GENE3", "GENE4"])
        self.assertTrue(lines[0].endswith("2 other assays of this protein found the same direction."))
        self.assertEqual((graded["significant"] == "yes").sum(), 5)

    def test_every_sentence_agrees_with_the_table(self):
        """Direction, size, interval, detection limit and grade of each sentence are read again and compared with the numbers."""
        rng = np.random.default_rng(7)
        count = 300
        effect = rng.normal(0, 1.2, count)
        half = rng.uniform(0.05, 0.9, count)
        sure = np.abs(effect) > half
        ids = [f"OID{n}" for n in range(count)]
        self.results = self.results.iloc[[0] * count].reset_index(drop=True).assign(
            feature_id=ids, uniprot=[f"P{n}" for n in range(count)], assay=[f"GENE{n}" for n in range(count)], effect=effect, ci_low=effect - half, ci_high=effect + half,
            direction=np.where(effect > 0, "higher in cases", "lower in cases"), significant=np.where(sure, "yes", "no"), fdr=np.where(sure, 0.01, 0.4), percent_below_lod=rng.choice([0.0, 12.0, 37.0, 80.0], count),
        )  # fmt: skip
        self.robust = pd.DataFrame({"model": "group", "contrast": "case-control", "feature_id": ids, "check": "ranks", "result": rng.choice(["pass", "fail"], count, p=[0.8, 0.2])})
        graded, answer = self.interpret()
        pattern = re.compile(r"^(GENE\d+): (higher|lower) in cases, ([\d.]+) times \(95% interval ([\d.]+) to ([\d.]+)\)\. (\d+)% of values were below the detection limit\. Evidence: ([A-D]), ")
        told = graded[graded["significant"] == "yes"]
        self.assertEqual(len(told), sure.sum())
        self.assertGreater(told["evidence"].nunique(), 1)
        for row in told.itertuples():
            with self.subTest(row.assay):
                name, direction, size, low, high, below, grade = pattern.match(row.sentence).groups()
                self.assertEqual((name, direction, grade), (row.assay, "higher" if row.effect > 0 else "lower", row.evidence))
                limits = sorted(2 ** (value if row.effect > 0 else -value) for value in (row.ci_low, row.ci_high))
                for written, true in zip((size, low, high), (2 ** abs(row.effect), *limits), strict=True):
                    # Written with one decimal place, from 10 on as a whole number
                    self.assertAlmostEqual(float(written), true, delta=0.051 if true < 9.95 else 0.51)
                self.assertEqual(float(below), row.percent_below_lod)
                self.assertNotRegex(row.sentence, r"\b(cause[sd]?|because of|due to|leads? to|effect of|driv(es|en))\b")
        self.assertEqual({line.split(":")[0] for line in answer["comparisons"][0]["top"]} - set(told["assay"]), set())

    def test_nothing_differs(self):
        """The short result is empty, and the step does not stop."""
        self.results["significant"] = "no"
        _, answer = self.interpret()
        self.assertEqual(answer["comparisons"][0]["top"], [])
        self.assertIn("no protein passed the limit", answer["comparisons"][0]["summary"])

    def test_without_uniprot(self):
        """Scores and some assays have no UniProt ID. Each of them is a line of its own."""
        self.results["uniprot"] = None
        _, answer = self.interpret()
        self.assertEqual(len(answer["comparisons"][0]["top"]), 5)

    def test_no_grade_a_without_an_independent_study(self):
        graded, _ = self.interpret()
        self.assertEqual(graded["evidence"].tolist(), ["B"] * 5 + [""])
        self.assertNotIn("replicated", graded)

    def test_failed_checks_count_more_than_low_values(self):
        """Low values make the size uncertain. A failed check often means that the result is wrong."""
        self.results["percent_below_lod"] = [20.0, 30.0, 90.0, 0.0, 0.0, 0.0]
        self.results.loc[4, "lod_check"] = "attenuated"
        self.robust.loc[3, "result"] = "fail"
        graded, _ = self.interpret()
        self.assertEqual(graded["evidence"].tolist(), ["B", "C", "C", "D", "D", ""])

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

    def test_binding_pairs_and_diseases(self):
        number = range(20)
        table = pd.DataFrame({"analysis": "study", "model": "a", "contrast": "x", "kind": "main", "feature_id": [f"O{n:02d}" for n in number], "uniprot": [f"P{n:02d}" for n in number], "assay": [f"G{n}" for n in number], "effect": [n - 9.5 for n in number], "fdr": 0.01, "significant": ["yes" if n in (0, 1, 19) else "no" for n in number], "percent_below_lod": 0})
        table.to_csv(self.work / "r.tsv", sep="\t", index=False)
        pd.DataFrame({"protein_1": ["G0", "G0", "G0", "G5", "G0"], "protein_2": ["G1", "G19", "G5", "G6", "missing"], "score": 900, "signal": ["G1", "", "", "", ""], "receptor": ["G0", "", "", "", ""]}).to_csv(self.work / "links.tsv", sep="\t", index=False)
        # P00 changes in 4 of 6 diseases, in d1 in the other direction. P01 changes in 1 of 6, and P19 was measured in 2 only
        rows = [(f"d{one}", f"P{n:02d}", (n - 9.5) * (-1 if one == 1 else 1), 0.01 if (n == 0 and one < 4) or (n == 1 and one == 2) else 0.5) for one in range(6) for n in number if n != 19 or one < 2]
        pd.DataFrame(rows, columns=["profile", "uniprot", "effect", "fdr"]).to_csv(self.work / "diseases.csv", index=False)
        result = script("npx_compare.py", "--results", "r.tsv", "--links", "links.tsv", "--profiles", "diseases.csv", cwd=self.work)
        self.assertEqual(result.returncode, 0, result.stderr)
        pairs = pd.read_csv(self.work / "binding_pairs.tsv", sep="\t")
        self.assertEqual(pairs[["protein_1", "protein_2", "pattern"]].to_numpy().tolist(), [["G0", "G1", "same direction"], ["G0", "G19", "opposite direction"], ["G0", "G5", "only one is significant"]])
        self.assertEqual(pairs[["signal", "receptor"]].fillna("").to_numpy().tolist(), [["G1", "G0"], ["", ""], ["", ""]])
        profiles = pd.read_csv(self.work / "disease_profiles.tsv", sep="\t").set_index("profile")
        self.assertEqual(profiles.loc[["d0", "d1", "d2"], ["shared_proteins", "correlation_of_effects", "significant", "same_direction_percent"]].to_numpy().tolist(), [[20, 1, 3, 100], [20, -1, 3, 0], [19, 1, 2, 100]])
        proteins = pd.read_csv(self.work / "disease_specificity.tsv", sep="\t")
        self.assertEqual(proteins[["assay", "profiles_with_protein", "profiles_changed", "profiles_same_direction", "specificity", "changed_in"]].fillna("").to_numpy().tolist(), [["G0", 6, 4, 3, "general", "d0, d2, d3"], ["G1", 6, 1, 1, "in some diseases", "d2"], ["G19", 2, 0, 0, "too few profiles", ""]])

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


class Platforms(unittest.TestCase):
    """The same 12 people measured twice, with the same assays."""

    def agreement(self, platform):
        with tempfile.TemporaryDirectory() as folder:
            work = Path(folder)
            for number, name in enumerate(("one", "two")):
                rows = [{"dataset": name, "platform": platform, "sample_id": f"S{person}", "sample_type": "SAMPLE", "assay_type": "assay", "feature_id": f"A{assay}", "uniprot": f"P{assay // 2}", "assay": f"GENE{assay // 2}", "value": person * (assay + 1.0) + number, "below_lod": False, "use": True} for person in range(12) for assay in range(3)]
                pd.DataFrame(rows).to_parquet(work / f"{name}.parquet")
                pd.DataFrame({"dataset": name, "sample_id": [f"S{person}" for person in range(12)], "subject_id": [f"P{person}" for person in range(12)]}).to_csv(work / f"{name}.tsv", sep="\t", index=False)
            result = script("npx_platforms.py", "--npx", "one.parquet", "two.parquet", "--samples", "one.tsv", "two.tsv", cwd=work)
            self.assertEqual(result.returncode, 0, result.stderr)
            return pd.read_csv(work / "platform_agreement.tsv", sep="\t") if (work / "platform_agreement.tsv").exists() else None

    def test_same_assays(self):
        """Olink products with the same assays are bridged. Two versions of SomaScan cannot be, so they are compared."""
        self.assertIsNone(self.agreement("olink"))
        found = self.agreement("somascan")
        self.assertEqual(found["correlation"].tolist(), [1, 1, 1])
        self.assertEqual(found["feature_id_1"].tolist(), found["feature_id_2"].tolist())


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

    def published(self, rows, *extra):
        pd.DataFrame(rows).to_csv(self.work / "models.csv", index=False)
        return self.scores("--models", "models.csv", "--platform", "olink", "--product", "explore3072", *extra)

    def test_published_score(self):
        row = {"score": "AGE", "platform": "olink", "product": "explore3072", "coefficient": 2, "mean": 1, "sd": 0.5, "intercept": 50, "source": "x", "licence": "y"}
        sets, scores = self.published([{**row, "uniprot": "A"}, {**row, "uniprot": "X", "coefficient": -0.1}])
        # 50 + 2 * (A - 1) / 0.5 - 0.1 * (10 * A - 1) / 0.5
        self.assertEqual(scores["score"].round(4).tolist(), [round(50 + 4 * (a - 1) - 0.2 * (10 * a - 1), 4) for a in range(4)])
        self.assertEqual(sets.loc["AGE", ["origin", "measured", "total", "scored", "scaling"]].tolist(), ["published", 2, 2, "yes", "scaled with the publication"])
        self.assertEqual(pd.read_parquet(self.work / "out_scores.parquet")["feature_id"].unique().tolist(), ["AGE"])

    def test_published_score_that_does_not_fit(self):
        row = {"coefficient": 1, "source": "x", "licence": "y"}
        rows = [{**row, "score": "SOMA", "platform": "somascan", "uniprot": "A"}, {**row, "score": "HT", "platform": "olink", "product": "explore_ht", "uniprot": "A"}]
        rows += [{**row, "score": "FEW", "platform": "olink", "uniprot": name} for name in ("A", "NOT_MEASURED")]
        rows += [{**row, "score": "FITS", "platform": "olink, somascan", "uniprot": name} for name in ("A", "C")]
        sets, scores = self.published(rows)
        self.assertEqual(scores["set"].unique().tolist(), ["FITS"])
        self.assertIn("comparable within it", sets.loc["FITS", "scaling"])
        self.assertIn("made for somascan", sets.loc["SOMA", "scored"])
        self.assertIn("made for explore_ht", sets.loc["HT", "scored"])
        self.assertIn("50% of the proteins", sets.loc["FEW", "scored"])

    def test_age_gap(self):
        """The gap has no relation to the real age, although the estimate does."""
        rng = np.random.default_rng(1)
        age = rng.uniform(30, 70, 40)
        samples = [f"s|{n}" for n in range(40)]
        pd.DataFrame([age / 20 + rng.normal(0, 0.2, 40)], index=["O1"], columns=samples).rename_axis("feature_id").to_csv(self.work / "matrix.tsv", sep="\t")
        pd.DataFrame({"sample": samples, "dataset": "s", "sample_id": range(40), "plate": "P", "age": age}).to_csv(self.work / "samples.tsv", sep="\t", index=False)
        _, scores = self.published([{"score": "AGE", "platform": "olink", "predicts": "age", "uniprot": "A", "coefficient": 5, "source": "x", "licence": "y"}])
        self.assertEqual(scores["set"].unique().tolist(), ["AGE", "AGE (age gap)"])
        estimate, gap = (scores.loc[scores["set"] == name, "score"].to_numpy() for name in ("AGE", "AGE (age gap)"))
        self.assertGreater(np.corrcoef(estimate, age)[0, 1], 0.8)
        self.assertAlmostEqual(np.corrcoef(gap, age)[0, 1], 0, places=4)

    def test_proteins_by_name_or_assay_id(self):
        row = {"platform": "olink", "coefficient": 1, "mean": 0, "sd": 1, "source": "x", "licence": "y"}
        sets, scores = self.published([{**row, "score": "NAME", "assay": "ga"}, {**row, "score": "ID", "feature_id": "O2"}])
        self.assertEqual(sets["measured"].to_dict(), {"NAME": 1, "ID": 1})
        self.assertEqual(scores.loc[scores["set"] == "ID", "score"].tolist(), [0, 10, 20, 30])

    def test_numbers_of_the_product(self):
        """The numbers of the own product are taken, and a table without the column 'product' can be given as well."""
        row = {"platform": "olink", "uniprot": "A", "mean": 0, "sd": 1, "source": "x", "licence": "y"}
        pd.DataFrame([{**row, "score": "ANY", "coefficient": 7}]).to_csv(self.work / "other.csv", index=False)
        pd.DataFrame([{**row, "score": "BOTH", "product": product, "coefficient": n} for product, n in (("explore_ht", 1), ("explore3072", 2))]).to_csv(self.work / "models.csv", index=False)
        _, scores = self.scores("--models", "models.csv", "other.csv", "--platform", "olink", "--product", "explore3072")
        self.assertEqual(scores.groupby("set")["score"].max().to_dict(), {"ANY": 21, "BOTH": 6})
        result = script("npx_scores.py", "--matrix", "matrix.tsv", "--features", "features.tsv", "--samples", "samples.tsv", "--prefix", "out", "--models", "models.csv", "models.csv", cwd=self.work)
        self.assertIn("more than one table: BOTH", result.stderr)

    def test_age_and_sex_as_part_of_a_score(self):
        row = {"score": "S", "platform": "olink", "mean": 0, "sd": 1, "source": "x", "licence": "y"}
        rows = [{**row, "uniprot": "A", "coefficient": 1}, {**row, "uniprot": "@age", "coefficient": 2}, {**row, "uniprot": "@female", "coefficient": 100}]
        sets, _ = self.published(rows)
        self.assertIn("needs the column age and reported_sex", sets.loc["S", "scored"])
        table = pd.read_csv(self.work / "samples.tsv", sep="\t").assign(age=[10, 20, 30, 40], reported_sex=["female", "male", "F", "M"])
        table.to_csv(self.work / "samples.tsv", sep="\t", index=False)
        sets, scores = self.published(rows)
        self.assertEqual(scores["score"].tolist(), [120, 41, 162, 83])
        self.assertEqual(sets.loc["S", ["measured", "total"]].tolist(), [1, 1])

    def test_sample_without_most_of_the_weight(self):
        table = pd.read_csv(self.work / "matrix.tsv", sep="\t", index_col=0)
        table.iloc[0, 0] = np.nan
        table.iloc[1, 1] = np.nan
        table.to_csv(self.work / "matrix.tsv", sep="\t")
        row = {"score": "S", "platform": "olink", "mean": 0, "sd": 1, "source": "x", "licence": "y"}
        _, scores = self.published([{**row, "uniprot": "A", "coefficient": 100}, {**row, "uniprot": "X", "coefficient": 1}])
        # The first sample lacks the heavy protein. The second one gets the mean of the light one: (0 + 20 + 30) / 3
        self.assertTrue(np.isnan(scores["score"].iloc[0]))
        self.assertAlmostEqual(scores["score"].iloc[1], 100 + 50 / 3, places=3)

    def test_only_found_sets(self):
        self.scores("--collections", "all.gmt", "--gene_sets", "tested.tsv")
        self.assertFalse((self.work / "out_scores.parquet").exists())


class Clocks(unittest.TestCase):
    """Small made-up files in the layouts of the authors."""

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        self.sources = {}

    def add(self, name, layout, product, files, commercial=True):
        parts = {}
        for part, text in files.items():
            path = self.work / f"{name}_{part}"
            path.write_text(text)
            parts[part] = [path.name, hashlib.sha256(text.encode()).hexdigest()]
        platform = "somascan" if "somascan" in product else "olink"
        self.sources[name] = {"title": name, "platform": platform, "product": product, "licence": "L", "commercial": commercial, "source": "doi", "format": layout, "base": self.work.as_uri() + "/", "files": parts}

    def clocks(self, *extra, stored="nothing"):
        (self.work / "sources.yml").write_text(yaml.safe_dump(self.sources))
        command = [sys.executable, str(REPO / "bin" / "npx_clocks.py"), "--sources", "sources.yml", *extra]
        return subprocess.run(command, cwd=self.work, capture_output=True, text=True, check=False, env={**os.environ, "AGING_CLOCKS": str(self.work / stored)})

    def table(self, *extra, **options):
        result = self.clocks(*extra, **options)
        self.assertEqual(result.returncode, 0, result.stderr)
        return pd.read_csv(self.work / "aging_clocks.tsv", sep="\t", keep_default_na=False)

    def test_age_with_the_same_risk(self):
        numbers = {"shape": 0.1, "rate": 1e-6, "shape0": 0.09, "rate0": 2e-5, "beta_age": 0.1}
        text = 'f=function(d){\n predictors=c("age","il6",\n"crp")\n betas=c(0.05,0.3,\n-0.2)\n' + "".join(f" {name}={value}\n" for name, value in numbers.items()) + "}\n"
        self.add("pac", "pac", "explore3072", {"weights": text})
        table = self.table("--clocks", "pac")
        self.assertEqual((table["uniprot"] + table["assay"]).tolist(), ["@age", "IL6", "CRP"])
        values = [50, 1.5, 2.5]
        estimate = table["intercept"].iloc[0] + (table["coefficient"] * values).sum()

        def risk(shape, rate, total):
            return rate * math.exp(total) * math.expm1(10 * shape) / shape

        own = risk(numbers["shape"], numbers["rate"], 0.05 * 50 + 0.3 * 1.5 - 0.2 * 2.5)
        self.assertAlmostEqual(own / risk(numbers["shape0"], numbers["rate0"], numbers["beta_age"] * estimate), 1, places=9)

    def test_first_fold(self):
        self.add("organs", "organage_olink", "explore3072", {"Liver": "Intercept,ALB,IL6,CRP\n40,1.5,0,-2\n99,9,9,9\n", "Heart": "NPPB,TNNI3\n1,2\n9,9\n"})
        table = self.table("--clocks", "organs").set_index(["score", "assay"])
        self.assertEqual(table["coefficient"].to_dict(), {("organs Liver", "ALB"): 1.5, ("organs Liver", "CRP"): -2, ("organs Heart", "NPPB"): 1, ("organs Heart", "TNNI3"): 2})
        self.assertEqual(table["intercept"].groupby("score").first().to_dict(), {"organs Heart": 0, "organs Liver": 40})

    def test_mean_of_many_models(self):
        """The weights for log2 values give the same as the steps of the authors, one after the other."""
        models = "organ,bootstrap_seed,y_intercept,Sex_F,X100.1,X200.22\nLiver,1,[50],2,1,0\nLiver,2,[60],4,3,-1\n"
        scaling = "organ,protein_seqid,kadrc_mean,kadrc_std\nLiver,100-1,3,0.5\nLiver,200-22,2,0.25\nHeart,100-1,9,9\n"
        self.add("soma", "organage_somascan", "somascan5k, somascan7k", {"Liver": models, "scaling": scaling, "somascan5k": '{"100-1": 1.5, "200-22": 0.8}', "somascan11k": "{}"})
        table = self.table("--clocks", "soma")
        signal, female = {"100-1": 2000.0, "200-22": 150.0}, 1
        for product, factors in (("somascan5k", {"100-1": 1.5, "200-22": 0.8}), ("somascan7k", {"100-1": 1, "200-22": 1})):
            scaled = [(math.log10(signal[one] * factors[one]) - mean) / sd for one, mean, sd in (("100-1", 3, 0.5), ("200-22", 2, 0.25))]
            expected = np.mean([50 + 2 * female + scaled[0], 60 + 4 * female + 3 * scaled[0] - scaled[1]])
            own = table[table["product"] == product]
            values = [female if row.uniprot == "@female" else math.log2(signal[row.feature_id]) for row in own.itertuples()]
            self.assertAlmostEqual(own["intercept"].iloc[0] + ((values - own["mean"]) / own["sd"] * own["coefficient"]).sum(), expected, places=9)

    def test_weights_in_the_container(self):
        self.add("organs", "organage_olink", "explore3072", {"Liver": "Intercept,ALB\n40,1.5\n"})
        first = self.table("--clocks", "all", "--store", "stored")
        (self.work / "organs_Liver").unlink()
        self.assertTrue(first.equals(self.table("--clocks", "organs", stored="stored")))
        self.assertEqual(pd.read_csv(self.work / "aging_clocks_sources.tsv", sep="\t")["weights_from"].tolist(), ["container"])
        # Weights that were stored for another version are not used
        self.sources["organs"]["licence"] = "changed"
        self.assertIn("could not be downloaded", self.clocks("--clocks", "organs", stored="stored").stderr)

    def test_refused(self):
        self.add("organs", "organage_olink", "explore3072", {"Liver": "Intercept,ALB\n40,1.5\n"}, commercial=False)
        self.assertIn("unknown names: other", self.clocks("--clocks", "other").stderr)
        self.assertIn("must not be used for commercial purposes: organs", self.clocks("--clocks", "organs").stderr)
        self.table("--clocks", "organs", "--accept_noncommercial")
        (self.work / "organs_Liver").write_text("Intercept,ALB\n40,1.6\n")
        self.assertIn("not the expected one", self.clocks("--clocks", "organs", "--accept_noncommercial").stderr)


class Joint(unittest.TestCase):
    """Results of the proteins and of the RNA side by side."""

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)

    def results(self, name, genes, below=0):
        columns = ["feature_id", "uniprot", "assay", "effect", "p", "fdr"]
        pd.DataFrame(genes, columns=columns).assign(contrast="x", percent_below_lod=below).to_csv(self.work / name, sep="\t", index=False)

    def sets(self, name, rows):
        pd.DataFrame(rows, columns=["set", "direction", "p", "fdr"]).assign(contrast="x", collection="own", measured=9, carried_by="A, B").to_csv(self.work / name, sep="\t", index=False)

    def joint(self, *extra):
        result = script("npx_joint.py", "--protein_results", "p.tsv", "--rna_results", "r.tsv", "--analysis", "study", "--model", "m", "--data", "blood", "--prefix", "out", *extra, cwd=self.work)
        self.assertEqual(result.returncode, 0, result.stderr)
        read = lambda name: pd.read_csv(self.work / f"out_joint_{name}.tsv", sep="\t")
        return read("genes"), read("sets"), json.loads((self.work / "out_joint.json").read_text())

    def test_genes_and_sets(self):
        # B is measured twice, and C is a protein with two genes
        self.results("p.tsv", [["1", "P1", "A", 1, 0.001, 0.01], ["2", "P2", "B", -1, 0.001, 0.01], ["3", "P2", "B", 5, 0.0001, 0.001], ["4", "P3_P4", "C_D", 1, 0.001, 0.01], ["5", "P5", "E", 1, 0.5, 0.6]], [0, 0, 60, 0, 0])
        self.results("r.tsv", [[gene, gene, gene, effect, p, 2 * p] for gene, effect, p in (("A", 2, 0.001), ("B", 2, 0.001), ("D", 1, 0.4), ("E", 1, 0.001), ("ZZZ", 1, 0.001))])
        self.sets("ps.tsv", [["agree", "higher", 0.001, 0.01], ["disagree", "higher", 0.001, 0.01], ["weak", "lower", 0.01, 0.06], ["no", "higher", 0.9, 0.9], ["only here", "higher", 0.001, 0.01]])
        self.sets("rs.tsv", [["agree", "higher", 0.001, 0.01], ["disagree", "lower", 0.001, 0.01], ["weak", "lower", 0.01, 0.06], ["no", "lower", 0.9, 0.9]])
        genes, sets, answer = self.joint("--protein_sets", "ps.tsv", "--rna_sets", "rs.tsv")
        self.assertEqual(dict(zip(genes["gene"], genes["agreement"], strict=True)), {"A": "same direction", "B": "opposite direction", "D": "protein only", "E": "RNA only"})
        self.assertEqual(genes.set_index("gene").loc["B", "protein_effect"], -1)
        found = sets.set_index("set")
        self.assertEqual(found["supported_by"].to_dict(), {"agree": "proteins and RNA", "weak": "only both together", "disagree": "opposite directions", "no": "not shown"})
        # Opposite results cancel each other. With few gene sets the careful dependence is used: z = 2 * 3.29 / sqrt(3)
        self.assertAlmostEqual(found.loc["disagree", "p_joint"], 1, places=4)
        self.assertAlmostEqual(found.loc["agree", "p_joint"], 0.0001449, places=6)
        self.assertEqual(found.loc["weak", "direction"], "lower")
        self.assertIn("With opposite directions: 1", answer["results"][0]["sentence"])
        self.assertIn("For 1 of them the RNA differs in the same direction, and for 1 in the opposite one", answer["results"][0]["sentence"])

    def test_dependence(self):
        # The same 200 people-like scores with a known relation. Clear opposite results must not hide it, and tiny P values stay above 0
        numbers = np.random.default_rng(4)
        z = numbers.multivariate_normal([0, 0], [[1, 0.5], [0.5, 1]], 400)
        z[:40] += [6, -6]
        z[40] = [15, 15]
        rows = [[[f"S{index}", "higher" if one > 0 else "lower", math.erfc(abs(one) / math.sqrt(2)), 1] for index, one in enumerate(column)] for column in z.T]
        self.results("p.tsv", [["1", "P1", "A", 1, 0.001, 0.01]])
        self.results("r.tsv", [["A", "A", "A", 1, 0.001, 0.01]])
        self.sets("ps.tsv", rows[0])
        self.sets("rs.tsv", rows[1])
        _, sets, _ = self.joint("--protein_sets", "ps.tsv", "--rna_sets", "rs.tsv")
        self.assertGreater(sets["dependence"].iloc[0], 0.4)
        self.assertLess(sets["dependence"].iloc[0], 0.7)
        self.assertEqual(sets["set"].iloc[0], "S40")
        self.assertGreater(sets["p_joint"].min(), 0)

    def test_without_results(self):
        self.results("p.tsv", [["1", "P1", "A", 1, 0.001, 0.01]])
        (self.work / "r.tsv").write_text("feature_id\tuniprot\tassay\tcontrast\n")
        genes, sets, answer = self.joint()
        self.assertEqual((len(genes), len(sets), answer["results"]), (0, 0, []))

    def test_format_of_the_rna(self):
        (self.work / "rna.tsv").write_text("feature\tgene\tstudy|1\tstudy|2\nE1\tNA\t1\t2\nE2\tB\t5\t\nE3\tB\t1\t1\nE4\t\t1\t1\n")
        (self.work / "samples.tsv").write_text("sample\tdataset\tsample_id\tplate\nstudy|2\tstudy\t2\tP2\nstudy|1\tstudy\t1\tP1\n")
        self.assertEqual(script("npx_rna.py", "--rna", "rna.tsv", "--samples", "samples.tsv", "--output", "rna.parquet", cwd=self.work).returncode, 0)
        table = pd.read_parquet(self.work / "rna.parquet")
        self.assertEqual(table[["feature_id", "sample_id", "plate_id", "use"]].to_numpy().tolist(), [["B", "1", "P1", True], ["B", "2", "P2", False], ["NA", "1", "P1", True], ["NA", "2", "P2", True]])
        self.assertEqual(table["value"].iloc[[0, 2, 3]].tolist(), [5, 1, 2])


class Context(unittest.TestCase):
    """Small copies of the public files, with the same columns."""

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        names = ["Gene", "Gene description", "Uniprot", "Protein class", "RNA tissue specificity", "RNA tissue specific nTPM", "RNA blood cell specificity", "RNA blood cell specific nTPM", "Secretome location", "Chromosome", "Position", "Ensembl"]
        rows = [
            ["AAA", "Protein a", "P1", "Plasma proteins, Predicted secreted proteins", "Tissue enriched", "kidney: 3.5;liver: 47.6", "Not detected in immune cells", "", "Secreted to blood", "7", "100-900", "E1"],
            ["BBB", 'Protein "b"', "P2, P9", "FDA approved drug targets, Predicted membrane proteins", "Low tissue specificity", "", "Immune cell enriched", "T-cells: 5.0", "", "X", "50-60", "E2"],
            ["CCC", "Protein c", "P3", "Predicted intracellular proteins", "Tissue enhanced", "liver: 2.0", "Low immune cell specificity", "", "", "Unmapped", "", "E3"],
            ["DDD", "Protein d", "P4", "Predicted intracellular proteins", "Group enriched", "brain: 4.0;eye: 3.0;lung: 1.0;skin: 2.0", "Low immune cell specificity", "", "", "2", "5-9", "E4"],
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
        # Protein 1 acts on the receptor of the proteins 2 and 5. Protein 7 blocks protein 2. Protein 4 stands for a small molecule
        head = "partner_a,partner_b,is_ppi,directionality,modulatory_effect\n"
        (self.work / "signals.csv").write_text(head + "P1,double,True,Ligand-Receptor,\nP7,P2,True,Ligand-Receptor,Inhibitory\nmolecule,P7,False,Ligand-Receptor,\nP2,P4,True,Adhesion-Adhesion,\n")
        (self.work / "complexes.csv").write_text("complex_name,uniprot_1,uniprot_2,uniprot_3\ndouble,P2,P5,\nmolecule,P4,,\n")
        drugs = [["D1", "E2", ["T1"]], ["D2", "E2", ["T2", "T1"]], ["D3", "E2", []], ["D4", "E2", []], ["D5", "E2", []], ["D1", "E1", [None]]]
        pd.DataFrame([[drug, gene, "WITHDRAWAL", [one and {"diseaseId": one} for one in tested]] for drug, gene, tested in drugs], columns=["drugId", "targetId", "maxClinicalStage", "diseases"]).to_parquet(self.work / "drugs.parquet")
        pd.DataFrame({"id": ["D1", "D2", "D3", "D4", "D5"], "name": ["AB-1", "GOODDRUG", "GOODDRUG SODIUM", "OTHER", "NOBODY KNOWS"], "parentId": [None, None, "D2", None, None], "maximumClinicalStage": ["PHASE_2", "APPROVAL", "PHASE_1", "PHASE_1", "UNKNOWN"]}).to_parquet(self.work / "molecules.parquet")
        pd.DataFrame({"id": ["T1", "T2"], "name": ["asthma", "psoriasis"]}).to_parquet(self.work / "names.parquet")
        rows = [["AAA", "E1", "Flu", "Infection", "Healthy", "1.5", "1E-3"], ["AAA", "E1", "Flu", "Infection", "Class", "9", "1E-9"], ["AAA", "E1", "Child flu", "Pediatric", "Healthy", "2", "1E-3"], ["BBB", "E2", "Flu", "Infection", "Healthy", "-0.5", "2E-1"], ["CCC", "E3", "Flu", "Infection", "Healthy", "1", "1E-3"]]
        with zipfile.ZipFile(self.work / "diseases.zip", "w") as archive:
            archive.writestr("de.tsv", pd.DataFrame(rows, columns=["Gene", "ENSG ID", "Disease", "Class", "Control", "logFC", "p-value adjusted"]).to_csv(sep="\t", index=False))
        files = {"human_protein_atlas": "atlas.zip", "string_proteins": "info.gz", "string_links": "links.gz", "cellphonedb_interactions": "signals.csv", "cellphonedb_complexes": "complexes.csv", "open_targets_drugs": "drugs.parquet", "open_targets_molecules": "molecules.parquet", "open_targets_diseases": "names.parquet", "disease_atlas": "diseases.zip"}
        self.sources = {name: {"version": "1", "licence": "CC BY 4.0", "url": (self.work / file).as_uri(), "pause": 0, "optional": "drug_information" if name.startswith("open_targets") else "disease_atlas" if name == "disease_atlas" else None} for name, file in files.items()}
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
        self.assertEqual(table.loc["P2", ["name", "function", "location", "blood_cells", "drug_target", "linked_to"]].tolist(), ['Protein "b"', "", "in the membrane of cells", "T-cells", "yes", "COMPLEX, ZZZ"])
        self.assertEqual("".join(table.loc["P7"].tolist()), "ZZZBBB")
        self.assertEqual((self.work / "protein_links.tsv").read_text(), "protein_1\tprotein_2\tscore\tsignal\treceptor\tblocks_receptor\nBBB\tCOMPLEX\t900\tCOMPLEX\tBBB\tno\nBBB\tZZZ\t\tZZZ\tBBB\tyes\n")
        self.assertFalse(table["drugs"].any())
        self.assertNotIn("open_targets", (self.work / "protein_context_sources.tsv").read_text())
        # The table can be used again without a download
        (self.work / "protein_context.tsv").rename(self.work / "own.tsv")
        self.sources = {}
        self.assertEqual(self.context("--annotation", "own.tsv").returncode, 0)
        self.assertEqual((self.work / "protein_context.tsv").read_text(), (self.work / "own.tsv").read_text())

    def test_drugs(self):
        result = self.context("--drug_information")
        self.assertEqual(result.returncode, 0, result.stderr)
        table = pd.read_csv(self.work / "protein_context.tsv", sep="\t", keep_default_na=False).set_index("uniprot")
        # The salt is the same drug, and a drug without a known stage is left out
        self.assertEqual(table.loc["P2", ["drugs", "drug_stage", "drug_diseases"]].tolist(), ["gooddrug (approved), AB-1 (phase 2), other (phase 1)", "approved", "psoriasis, asthma"])
        self.assertEqual(table.loc["P8_P1_P4", ["drugs", "drug_stage", "drug_diseases"]].tolist(), ["AB-1 (phase 2)", "phase 2", ""])
        self.assertEqual("".join(table.loc["P7", ["drugs", "drug_stage", "drug_diseases"]]), "")

    def test_diseases(self):
        result = self.context("--disease_atlas")
        self.assertEqual(result.returncode, 0, result.stderr)
        # Only against healthy people, only adults, and only measured proteins. A part of a complex stands for the complex
        self.assertEqual((self.work / "disease_atlas.tsv").read_text().splitlines(), ["profile\tuniprot\teffect\tfdr\tsource", "Flu\tP2\t-0.5\t2E-1\tHuman Disease Blood Atlas", "Flu\tP8_P1_P4\t1.5\t1E-3\tHuman Disease Blood Atlas"])
        self.assertIn("disease_atlas", (self.work / "protein_context_sources.tsv").read_text())
        self.assertNotIn("open_targets", (self.work / "protein_context_sources.tsv").read_text())

    def test_tissues_as_gene_sets(self):
        atlas = {**self.sources["human_protein_atlas"], "format": "human_protein_atlas"}
        (self.work / "sets.yml").write_text(yaml.safe_dump({"tissue": atlas, "blood_cells": atlas}))
        result = script("npx_genesets.py", "--sources", "sets.yml", "--collections", "tissue,blood_cells", cwd=self.work)
        self.assertEqual(result.returncode, 0, result.stderr)
        # CCC is only a little more active in the liver. DDD belongs to a group of four tissues, and none of them is left out
        inside = [[f"{name} (from inside or the surface of cells)", "DDD"] for name in ("brain", "eye", "lung", "skin")]
        self.assertEqual(sorted(line.split("\t")[0::2] for line in (self.work / "tissue.gmt").read_text().splitlines()), sorted([["kidney (released)", "AAA"], ["liver (released)", "AAA"], *inside]))
        self.assertEqual((self.work / "blood_cells.gmt").read_text(), "T-cells (from inside or the surface of cells)\tmainly made here, Human Protein Atlas\tBBB\n")

    def test_complexes_as_gene_sets(self):
        lines = ["#Complex ac\tRecommended name\tAliases\tTaxonomy\tIdentifiers", "CPX-1\tFirst\t-\t9606\tP84022-2(1)|A0A075B6H7(2)|CHEBI:29105(0)", "CPX-2\tSame protein twice\t-\t9606\tP84022(2)", "CPX-3\tOne of two\t-\t9606\tQ13485(1)|[P15313,P21281](1)|URS00000B15DA_9606(1)|P02741-PRO_0000023526(1)"]
        (self.work / "complexes.tsv").write_text("\n".join(lines) + "\n")
        (self.work / "sets.yml").write_text(yaml.safe_dump({"complexes": {"version": "1", "licence": "CC0 1.0", "url": (self.work / "complexes.tsv").as_uri(), "format": "complex_portal"}}))
        result = script("npx_genesets.py", "--sources", "sets.yml", "--collections", "complexes", cwd=self.work)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.work / "complexes.gmt").read_text(), "First (CPX-1)\tComplex Portal\tA0A075B6H7\tP84022\nOne of two (CPX-3)\tComplex Portal\tP02741\tP15313\tP21281\tQ13485\n")

    def test_changed_or_missing_files(self):
        self.sources["string_links"]["sha256"] = "0"
        self.assertRegex(self.context().stderr, "ERROR: The file of 'string_links' is not the expected one .* --context_annotation")
        self.sources["string_links"]["url"] += "x"
        self.assertRegex(self.context().stderr, "ERROR: 'string_links' could not be downloaded .* --skip_context")


class GenePositions(unittest.TestCase):
    """Where the gene of each protein lies."""

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        (self.work / "sources.yml").write_text("{}\n")
        (self.work / "features.tsv").write_text("feature_id\tuniprot\n1\tP1\n2\tP2\n3\tP3_P4\n4\tP1\n5\tP5\n6\tP6\n")

    def positions(self, table):
        (self.work / "own.csv").write_text(table)
        return script("npx_positions.py", "--features", "features.tsv", "--sources", "sources.yml", "--positions", "own.csv", cwd=self.work)

    def test_own_table(self):
        # P2 has two genes, P3 and P4 are one assay with genes in two places, P5 is not in the table, P6 has no place
        result = self.positions("uniprot,chromosome,start,end\nP1,chr1,100,200\nP1,1,100,200\nP2,2,5,9\nP2,X,5,9\nP3,3,1,2\nP4,4,1,2\nP6,Unmapped,,\n")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((self.work / "gene_positions.tsv").read_text(), "uniprot\tchromosome\tstart\tend\nP1\t1\t100\t200\nP2\t\t\t\nP3_P4\t\t\t\nP5\t\t\t\nP6\t\t\t\n")

    def test_missing_column(self):
        self.assertRegex(self.positions("uniprot,start,end\nP1,1,2\n").stderr, "ERROR: The table own.csv has no column chromosome")


class Evidence(unittest.TestCase):
    """Observed, genetic and mediation results of the same outcome, side by side."""

    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)
        questions = {
            "genetics": [{"proteins": "plasma", "protein_n": "1000", "outcome": "disease", "outcome_n": "5000", "outcome_type": "binary", "case_fraction": "0.1", "people": "separate", "model": "cases"}],
            "models": [{"name": "cases", "trait": "disease_group"}, {"name": "weight", "trait": "bmi", "mediation": {"outcome": "disease_group"}}, {"name": "other", "trait": "bmi", "mediation": {"outcome": "pressure"}}],
        }
        (self.work / "questions.json").write_text(json.dumps(questions))
        genes = [
            # uniprot, support, effect, F, share a variant, epitope
            ["AGREE", "supported", 0.3, 50, 0.95, "no"], ["DIFFER", "supported", -0.3, 50, 0.95, ""], ["ONLY", "supported", 0.3, 50, 0.95, ""], ["WEAK", "weak", 0.3, 5, 0.2, "yes"], ["NOTHING", "no effect found", 0.01, 50, "", ""], ["SILENT", "no effect found", 0.01, 50, "", ""],
        ]  # fmt: skip
        self.table("genetics.tsv", pd.DataFrame([["plasma", "disease", name, name.title(), support, effect, 0, 1, 0.01, 1, f, "yes", same, epitope, "", ""] for name, support, effect, f, same, epitope in genes], columns=["protein_study", "outcome", "uniprot", "protein", "support", "effect", "ci_low", "ci_high", "fdr", "variants", "smallest_f", "right_direction", "same_variant", "epitope", "variants_disagree_p", "egger_intercept_p"]))
        seen = [["AGREE", 1, "yes"], ["DIFFER", 1, "yes"], ["ONLY", -1, "no"], ["NOTHING", 1, "yes"], ["SILENT", 1, "no"], ["MISSING", 1, "yes"], ["BETWEEN", 1, "no"]]
        self.table("graded.tsv", pd.DataFrame([["cases", "main", f"F{name}", name, name.title(), "higher in cases", effect, 0.01 if hit == "yes" else 0.5, hit, "B" if hit == "yes" else ""] for name, effect, hit in seen], columns=["model", "kind", "feature_id", "uniprot", "assay", "direction", "effect", "fdr", "significant", "evidence"]))
        self.table("mediation.tsv", pd.DataFrame([["weight", "BETWEEN", "possible"], ["weight", "AGREE", "possible"], ["weight", "SILENT", "not shown"], ["other", "SILENT", "possible"]], columns=["model", "uniprot", "on_the_way"]))
        self.table("regions.tsv", pd.DataFrame([["AGREE", "cis", "no"], ["ONLY", "trans", "yes"]], columns=["uniprot", "type", "protein_changed"]))
        self.table("context.tsv", pd.DataFrame([["AGREE", "yes"], ["ONLY", "no"]], columns=["uniprot", "drug_target"]))

    def table(self, name, frame):
        frame.to_csv(self.work / name, sep="\t", index=False)

    def evidence(self, *more):
        result = script("npx_evidence.py", "--questions", "questions.json", "--genetics", "genetics.tsv", *more, cwd=self.work)
        self.assertEqual(result.returncode, 0, result.stderr)
        read = [pd.read_csv(self.work / name, sep="\t", keep_default_na=False, dtype=str).set_index("uniprot") for name in ("causal_evidence.tsv", "causal_assumptions.tsv")]
        return *read, (self.work / "strobe_mr.md").read_text()

    def test_all_lines_of_evidence(self):
        table, assumed, strobe = self.evidence("--graded", "graded.tsv", "--mediation", "mediation.tsv", "--regions", "regions.tsv", "--context", "context.tsv")
        # Results that disagree come first. SILENT has no evidence, and its mediation belongs to another outcome
        expected = {"DIFFER": "results disagree", "AGREE": "results agree", "ONLY": "genetics only", "WEAK": "weak genetics", "NOTHING": "not supported by genetics", "MISSING": "genetics not available", "BETWEEN": "mediation only"}
        self.assertEqual(table["conclusion"].to_dict(), expected)
        self.assertEqual(list(table.index), list(expected))
        self.assertEqual(table.loc["AGREE", ["same_direction", "on_the_way_from", "own_variants", "drug_target", "passed", "failed", "cannot_be_tested"]].tolist(), ["yes", "bmi", "cis", "yes", "4", "0", "3"])
        self.assertEqual(table.loc["DIFFER", ["same_direction", "own_variants", "drug_target"]].tolist(), ["no", "none found", "not known"])
        states = assumed.groupby("uniprot")["state"].agg(list).to_dict()
        self.assertEqual(sorted(states), ["AGREE", "DIFFER", "ONLY", "WEAK"])
        unknown = "cannot be tested"
        self.assertEqual(states["WEAK"], ["failed", "passed", "failed", "failed", unknown, unknown, unknown])
        self.assertEqual(states["ONLY"], ["passed", "passed", "passed", "failed", unknown, unknown, unknown])
        self.assertIn("plasma (1000 people) and disease (5000 people, part with the disease: 0.1). People in both studies: separate", strobe)

    def test_without_the_other_results(self):
        table, _, _ = self.evidence()
        self.assertEqual(table["conclusion"].to_dict(), {"AGREE": "genetics only", "DIFFER": "genetics only", "ONLY": "genetics only", "WEAK": "weak genetics"})
        self.assertEqual(set(table["own_variants"]), {"not tested"})

    def test_genotypes_of_the_same_people_are_not_a_second_proof(self):
        questions = json.loads((self.work / "questions.json").read_text())
        questions["genetics"][0]["own"] = True
        (self.work / "questions.json").write_text(json.dumps(questions))
        table, _, strobe = self.evidence("--regions", "regions.tsv")
        self.assertEqual(table.loc[["AGREE", "ONLY", "DIFFER"], "own_variants"].tolist(), ["cis (same data as the genetics)", "trans (same data as the genetics)", "none found"])
        self.assertIn("plasma (the genotypes of this study, 1000 people)", strobe)

    def test_words_do_not_claim_a_cause(self):
        for text in [*pd.read_csv(io.StringIO((self.evidence("--graded", "graded.tsv")[0]).to_csv()))["sentence"]]:
            self.assertNotRegex(text, "causes|drives|activates|proves")


class Containers(unittest.TestCase):
    def test_every_module_has_complete_addresses(self):
        """A wrong address for Singularity is not noticed by the tests, because they run with Docker."""
        for path in sorted((REPO / "modules/local").glob("*/*/main.nf")):
            text = path.read_text()
            with self.subTest(module=path.parent.relative_to(REPO)):
                block = text[text.index("    container ") : text.index("    input:")]
                hashed = r"[\w./-]+(:[\w.-]*|@sha256:|/)[0-9a-f]{12,}"
                if "?" in block:
                    singularity, docker = re.findall(r"'([^']+)'", block.split("?", 1)[1])
                    self.assertRegex(singularity, rf"^(oras|docker|https)://{hashed}(/data)?$")
                else:
                    # An image of Docker Hub, which Singularity can also use
                    docker = re.search(r'container "([^"]+)"', block)[1]
                self.assertRegex(docker, rf"^{hashed}$")


if __name__ == "__main__":
    main()
