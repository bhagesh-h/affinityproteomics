#!/usr/bin/env python3
"""Tests of the quality control (bin/npx_*_qc.py) on an artificial study with known problems.

The problems are listed in quality_study() in tests/data/make_cases.py.
"""

import math
import re
import sys
import tempfile
import unittest
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_npx_reader import CASES, REPO, script  # noqa: E402

RULES = yaml.safe_load((REPO / "assets" / "qc_rules.yml").read_text())
SCRIPTS = ["npx_assay_qc.py", "npx_sample_qc.py", "npx_identity.py"]


class Study(unittest.TestCase):
    """Reads the study once. Every test then runs one step on it."""

    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.work = Path(folder.name)
        export = CASES / "quality.csv.gz"
        cls.step("npx_inspect.py", "--input", export, "--output", "i.json")
        cls.step("npx_harmonise.py", "--input", export, "--inspect", "i.json", "--dataset", "quality", "--prefix", "h", "--platforms", REPO / "assets/platforms.yml", "--synonyms", REPO / "assets/column_synonyms.tsv")
        cls.step(
            "npx_check.py", "--npx", "h.parquet", "--logs", "h_harmonise_log.tsv", "--inspect", "i.json", "--dataset", "quality", "--product", "explore384", "--matrix", "serum",
            "--platforms", REPO / "assets/platforms.yml", "--rules", REPO / "assets/check_rules.yml", "--samples", CASES / "quality_samples.csv", "--prefix", "quality",
        )  # fmt: skip
        cls.step("npx_lod.py", "--npx", "quality.parquet", "--dataset", "quality", "--prefix", "lod")
        cls.data = pd.read_parquet(cls.work / "lod.parquet")

    @classmethod
    def step(cls, name, *args):
        result = script(name, *args, cwd=cls.work)
        if result.returncode:
            raise AssertionError(result.stderr)
        return result.stderr

    @classmethod
    def table(cls, name):
        return pd.read_csv(cls.work / name, sep="\t", dtype={"sample_id": "str", "block": "str"}, keep_default_na=False, na_values=[""])

    def with_values(self, change):
        """Writes the values after a change to a new file."""
        data = self.data.copy()
        change(data)
        data.to_parquet(self.work / "changed.parquet")
        return "changed.parquet"


class AssayQuality(Study):
    def assays(self, npx="lod.parquet", *extra):
        self.step("npx_assay_qc.py", "--npx", npx, "--detectability", "lod_detectability.tsv", "--dataset", "quality", "--prefix", "a", *extra)
        return self.table("a_assay_metrics.tsv").set_index("assay", drop=False), self.table("a_assay_flags.tsv")

    def test_vendor_warning_only_on_its_plate(self):
        metrics, flags = self.assays()
        self.assertEqual(flags[["rule", "plate_id", "value"]].values.tolist(), [["assay_vendor_warning", "Plate2", "WARN"]])
        self.assertEqual(metrics.loc["FST", ["vendor_status", "plates", "plates_with_warning"]].tolist(), ["WARN", 2, 1])
        self.assertEqual(metrics.loc["TNF", "vendor_status"], "PASS")

    def test_cv_of_known_values(self):
        def change(data):
            controls = (data["assay"] == "TNF") & (data["sample_type"] == "SAMPLE_CONTROL")
            order = data[controls].groupby("plate_id").cumcount()
            data.loc[controls, "value"] = 3 + (order - 1) * 0.5 + (data["plate_id"] == "Plate2")

        metrics, flags = self.assays(self.with_values(change), "--max_intra_cv", 30, "--max_inter_cv", 40)
        within = 100 * math.sqrt(math.exp((math.log(2) * 0.5) ** 2) - 1)
        self.assertAlmostEqual(metrics.loc["TNF", "intra_cv"], within, places=2)
        values = pd.Series([2.5, 3, 3.5, 3.5, 4, 4.5])
        self.assertAlmostEqual(metrics.loc["TNF", "inter_cv"], 100 * math.sqrt(math.exp((math.log(2) * values.std()) ** 2) - 1), places=2)
        self.assertEqual(flags.loc[flags["feature_id"] == metrics.loc["TNF", "feature_id"], "rule"].tolist(), ["high_inter_cv", "high_intra_cv"])

    def test_no_cv_without_repeated_controls(self):
        data = self.data[self.data["sample_type"] != "SAMPLE_CONTROL"]
        data.to_parquet(self.work / "no_controls.parquet")
        metrics, flags = self.assays("no_controls.parquet", "--max_intra_cv", 1)
        self.assertTrue(metrics[["intra_cv", "inter_cv"]].isna().all(axis=None))
        self.assertEqual(metrics["control_measurements"].max(), 0)
        self.assertEqual(set(flags["rule"]), {"assay_vendor_warning"})

    def test_assays_of_the_same_protein(self):
        metrics, _ = self.assays()
        self.assertEqual(metrics.loc["IL6", "other_assays_of_protein"].tolist(), [1, 1])
        self.assertGreater(metrics.loc["IL6", "correlation_with_them"].min(), 0.8)
        self.assertTrue(metrics.loc[metrics["other_assays_of_protein"] == 0, "correlation_with_them"].isna().all())


class SampleQuality(Study):
    def samples(self, npx="lod.parquet", *extra):
        self.step("npx_sample_qc.py", "--npx", npx, "--detectability", "lod_detectability.tsv", "--dataset", "quality", "--prefix", "s", *extra)
        return self.table("s_sample_metrics.tsv").set_index("sample_id"), self.table("s_sample_flags.tsv")

    def test_planted_problems_and_nothing_else(self):
        metrics, flags = self.samples()
        found = {(row.sample_id, row.rule, row.block) for row in flags.itertuples()}
        self.assertEqual({(sample, rule) for sample, rule, _ in found}, {("0607", "sample_vendor_fail"), ("0611", "unusual_spread"), ("0611", "pca_outlier"), ("0616", "control_deviates")})
        self.assertEqual({block for sample, _, block in found if sample in ("0607", "0616")}, {"1", "2"})
        self.assertEqual(metrics.loc["0607", ["blocks", "failed_blocks", "percent_failed"]].tolist(), [2, 1, 50])
        self.assertEqual(len(metrics), 40)

    def test_detected_assays(self):
        metrics, _ = self.samples()
        samples = self.data[(self.data["sample_type"] == "SAMPLE") & (self.data["assay_type"] == "assay") & (self.data["sample_id"] == "0601")]
        self.assertEqual(metrics.loc["0601", "assays_detected"], int((samples["value"] >= samples["lod"]).sum()))

    def test_too_few_samples_for_the_limit(self):
        few = self.data[(self.data["sample_type"] != "SAMPLE") | self.data["sample_id"].between("0607", "0616")]
        few.to_parquet(self.work / "few.parquet")
        metrics, flags = self.samples("few.parquet")
        self.assertEqual(len(metrics), 10)
        self.assertTrue(metrics[["iqr_distance", "median_distance", "pc1_distance"]].isna().all(axis=None))
        self.assertFalse(set(flags["rule"]) & {"unusual_spread", "unusual_median", "pca_outlier"})
        metrics, _ = self.samples("few.parquet", "--outlier_sd", 2)
        self.assertTrue(metrics["iqr_distance"].notna().all())

    def test_rejected_values_do_not_count(self):
        def change(data):
            block = (data["sample_id"] == "0601") & (data["block"] == "1") & (data["assay_type"] == "assay")
            data.loc[block, "sample_qc"] = "FAIL"
            data.loc[block, "value"] = 50

        metrics, flags = self.samples(self.with_values(change))
        self.assertLess(metrics.loc["0601", "median"], 10)
        self.assertEqual(set(flags.loc[flags["sample_id"] == "0601", "rule"]), {"sample_vendor_fail"})


class Identity(Study):
    def identity(self, npx="lod.parquet", samples="quality_samples.tsv"):
        extra = ["--samples", samples] if samples else []
        self.step("npx_identity.py", "--npx", npx, "--markers", REPO / "assets/identity_markers.yml", "--dataset", "quality", "--prefix", "i", *extra)
        return self.table("i_identity.tsv").set_index("sample_id"), self.table("i_identity_checks.tsv").set_index("check"), self.table("i_identity_flags.tsv")

    def test_planted_problems_and_nothing_else(self):
        table, checks, flags = self.identity()
        self.assertEqual(set(checks["possible"]), {"yes"})
        found = {rule: set(group["sample_id"]) for rule, group in flags.groupby("rule")}
        # 0624 and 0631 are swapped. With two samples per person their partners fit just as badly
        self.assertEqual(found["matches_another_person"], {"0623", "0624", "0631", "0632"})
        self.assertEqual(table.loc[["0624", "0631"], "closest_other_person"].tolist(), ["P16", "P12"])
        self.assertEqual(found["red_cell_proteins"], {"0619"})
        # The entry of the person P03 is wrong. The swapped people have the same sex
        self.assertEqual(found["sex_disagrees"], {"0605", "0606"})

    def test_without_a_sample_table(self):
        table, checks, flags = self.identity(samples=None)
        self.assertEqual(checks["possible"].to_dict(), {"reported sex": "no", "same person": "no", "haemolysis": "yes"})
        self.assertEqual(set(flags["rule"]), {"red_cell_proteins"})
        self.assertNotIn("subject_id", table)

    def test_too_few_people_or_reported_sexes(self):
        people = pd.read_csv(self.work / "quality_samples.tsv", sep="\t", dtype="str")
        people["subject_id"] = people["sample_id"].where(people["subject_id"] > "P04", people["subject_id"])
        people.loc[people["subject_id"] != "P01", "reported_sex"] = "female"
        people.to_csv(self.work / "few.tsv", sep="\t", index=False)
        table, checks, _ = self.identity(samples="few.tsv")
        self.assertEqual(checks["possible"].to_dict(), {"reported sex": "no", "same person": "no", "haemolysis": "yes"})
        self.assertIn("at least 5 people", checks.loc["same person", "detail"])
        self.assertTrue(table["sex_check"].isna().all())

    def test_markers_that_do_not_separate(self):
        def change(data):
            markers = data["assay"].isin(["KLK3", "INSL3"])
            data.loc[markers, "value"] = data.loc[markers, "source_row"] % 7

        _, checks, flags = self.identity(self.with_values(change))
        self.assertIn("do not separate", checks.loc["reported sex", "detail"])
        self.assertNotIn("sex_disagrees", set(flags["rule"]))


class QcRules(unittest.TestCase):
    def test_every_rule_is_explained_used_and_documented(self):
        code = "".join((REPO / "bin" / name).read_text() for name in SCRIPTS)
        page = (REPO / "docs" / "output.md").read_text()
        for rule, text in RULES.items():
            with self.subTest(rule):
                self.assertIn(f'"{rule}"', code)
                self.assertEqual(set(text), {"level", "meaning", "what_to_do"})
                self.assertIn(text["level"], ("assay", "assay_plate", "sample", "sample_panel", "sample_block"))
                self.assertRegex(page, rf"\| `{rule}` +\| `{text['level']}` +\| {re.escape(text['meaning'])} +\| {re.escape(text['what_to_do'])} +\|")
        self.assertLessEqual(set(re.findall(r'"rule": "(\w+)"', code)), set(RULES))


if __name__ == "__main__":
    unittest.main(verbosity=2)
