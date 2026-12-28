#!/usr/bin/env python3
"""Tests of the quality control (bin/npx_*_qc.py) on an artificial study with known problems.

The problems are listed in quality_study() in tests/data/make_cases.py.
"""

import io
import json
import math
import re
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_npx_reader import CASES, REPO, main, script  # noqa: E402

RULES = yaml.safe_load((REPO / "assets" / "qc_rules.yml").read_text())
SCRIPTS = ["npx_bamboo.py", "npx_bridge.py", "npx_bridge_plan.py", "npx_assay_qc.py", "npx_sample_qc.py", "npx_identity.py", "npx_qc_summary.py"]


class Study(unittest.TestCase):
    """Reads the study once. Every test then runs one step on it."""

    @classmethod
    def setUpClass(cls):
        folder = tempfile.TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.work = Path(folder.name)
        cls.data = cls.read("quality", CASES / "quality_samples.csv")

    @classmethod
    def read(cls, name, samples, export=None, quant_type="NPX"):
        export = CASES / f"{export or name}.csv.gz"
        cls.step("npx_inspect.py", "--input", export, "--output", "i.json")
        cls.step("npx_harmonise.py", "--input", export, "--inspect", "i.json", "--dataset", name, "--prefix", "h", "--quant_type", quant_type, "--platforms", REPO / "assets/platforms.yml", "--synonyms", REPO / "assets/column_synonyms.tsv")
        cls.step(
            "npx_check.py", "--npx", "h.parquet", "--logs", "h_harmonise_log.tsv", "--inspect", "i.json", "--dataset", name, "--product", "explore384", "--matrix", "serum",
            "--platforms", REPO / "assets/platforms.yml", "--rules", REPO / "assets/check_rules.yml", "--samples", samples, "--prefix", name,
        )  # fmt: skip
        cls.step("npx_lod.py", "--npx", f"{name}.parquet", "--dataset", name, "--prefix", "lod")
        return pd.read_parquet(cls.work / "lod.parquet")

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

    def test_cv_without_plate_names(self):
        """Mass spectrometry files have no plates. All controls count as one plate."""

        def change(data):
            controls = (data["assay"] == "TNF") & (data["sample_type"] == "SAMPLE_CONTROL")
            data.loc[controls, "value"] = 3 + data[controls].groupby("assay").cumcount() * 0.1
            data["plate_id"] = None

        metrics, _ = self.assays(self.with_values(change))
        values = pd.Series(range(int(metrics.loc["TNF", "control_measurements"]))) * 0.1
        self.assertGreaterEqual(len(values), 6)
        self.assertAlmostEqual(metrics.loc["TNF", "intra_cv"], 100 * math.sqrt(math.exp((math.log(2) * values.std()) ** 2) - 1), places=2)
        self.assertTrue(math.isnan(metrics.loc["TNF", "inter_cv"]))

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


class Concentrations(Study):
    """The same study as concentrations (2 to the power of the NPX) must give the same results: the logarithm is taken once."""

    def results(self, quant_type):
        self.step("npx_assay_qc.py", "--npx", "lod.parquet", "--detectability", "lod_detectability.tsv", "--dataset", "quality", "--prefix", "a")
        self.step("npx_sample_qc.py", "--npx", "lod.parquet", "--detectability", "lod_detectability.tsv", "--dataset", "quality", "--quant_type", quant_type, "--prefix", "s")
        self.step("npx_identity.py", "--npx", "lod.parquet", "--samples", "quality_samples.tsv", "--markers", REPO / "assets/identity_markers.yml", "--dataset", "quality", "--prefix", "i")
        pd.read_parquet(self.work / "lod.parquet").assign(use=True).to_parquet(self.work / "used.parquet")
        self.step("npx_normalise.py", "--npx", "used.parquet", "--dataset", "quality", "--quant_type", quant_type, "--prefix", "n")
        return {file.name: pd.read_csv(file, sep="\t", dtype="str") for file in sorted(self.work.glob("[asin]_*.tsv")) if not file.stem.endswith("_mqc")}

    def test_same_results_as_npx(self):
        npx = self.data[self.data["assay_type"] == "assay"].reset_index(drop=True)
        npx.to_parquet(self.work / "lod.parquet")
        expected = self.results("NPX")
        amounts = self.read("quality", CASES / "quality_samples.csv", export="concentrations", quant_type="QUANT")
        self.assertEqual(set(amounts["unit"]), {"log2 pg/mL"})
        pd.testing.assert_series_equal(amounts["value"], npx["value"], atol=1e-6)
        pd.testing.assert_series_equal(amounts["lod"], npx["lod"], atol=1e-6)
        found = self.results("QUANT")
        self.assertGreater(len(expected), 6)
        self.assertEqual(list(found), list(expected))
        for name, table in expected.items():
            with self.subTest(name):
                self.assertEqual(found[name].shape, table.shape)
                for column in table:
                    one, two = (pd.to_numeric(part[column], errors="coerce") for part in (table, found[name]))
                    pd.testing.assert_series_equal(two, one, atol=2e-3, rtol=1e-3)
                    pd.testing.assert_series_equal(found[name][column].where(two.isna()), table[column].where(one.isna()))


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

    def test_children_are_not_checked(self):
        """Before puberty boys have as little of these proteins as girls."""
        people = pd.read_csv(self.work / "quality_samples.tsv", sep="\t", dtype="str").drop(columns="age", errors="ignore")
        boys = people["subject_id"].isin(["P01", "P02", "P03"])
        people.assign(age=np.where(boys, "7.5", "40")).to_csv(self.work / "children.tsv", sep="\t", index=False)
        table, checks, flags = self.identity(samples="children.tsv")
        self.assertEqual(set(table.loc[people["sample_id"][boys], "sex_check"]), {"too young"})
        self.assertIn("6 samples of people below 14 years are not checked", checks.loc["reported sex", "detail"])
        self.assertNotIn("sex_disagrees", set(flags["rule"]))
        # Without the column the table says so
        people.to_csv(self.work / "no_age.tsv", sep="\t", index=False)
        _, checks, flags = self.identity(samples="no_age.tsv")
        self.assertIn("The sample table has no column age", checks.loc["reported sex", "detail"])
        self.assertEqual(set(flags.loc[flags["rule"] == "sex_disagrees", "sample_id"]), {"0605", "0606"})

    def test_markers_that_do_not_separate(self):
        def change(data):
            markers = data["assay"].isin(["KLK3", "INSL3"])
            data.loc[markers, "value"] = data.loc[markers, "source_row"] % 7

        _, checks, flags = self.identity(self.with_values(change))
        self.assertIn("do not separate", checks.loc["reported sex", "detail"])
        self.assertNotIn("sex_disagrees", set(flags["rule"]))


class Summary(Study):
    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        (cls.work / "vendor.tsv").write_text("samples\tassays\tvalues\tdetail\n40\t39\t1560\tdefault settings\n")
        cls.checks("lod.parquet")

    @classmethod
    def checks(cls, npx, detectability="lod_detectability.tsv"):
        common = ["--npx", npx, "--dataset", "quality", "--prefix", "q"]
        cls.step("npx_assay_qc.py", *common, "--detectability", detectability)
        cls.step("npx_sample_qc.py", *common, "--detectability", detectability)
        cls.step("npx_identity.py", *common, "--samples", "quality_samples.tsv", "--markers", REPO / "assets/identity_markers.yml")

    def summary(self, *extra, npx="lod.parquet", samples="quality_samples.tsv"):
        table = ["--samples", samples] if samples else []
        self.step(
            "npx_qc_summary.py", "--npx", npx, "--flags", "q_assay_flags.tsv", "q_sample_flags.tsv", "q_identity_flags.tsv", "--assay_metrics", "q_assay_metrics.tsv", "--sample_metrics", "q_sample_metrics.tsv",
            "--identity", "q_identity.tsv", "--vendor_default", "vendor.tsv", "--rules", REPO / "assets/qc_rules.yml", "--dataset", "quality", "--prefix", "o", *table, *extra,
        )  # fmt: skip
        data = pd.read_parquet(self.work / "o.parquet")
        steps = self.table("o_attrition.tsv")
        # In every run: no row is lost, values stay as they were, and each step adds up
        before, after = (pq.read_table(self.work / name).replace_schema_metadata(None) for name in (npx, "o.parquet"))
        self.assertTrue(after.select(before.column_names).equals(before))
        self.assertTrue((data["excluded_by"].isna() == data["use"]).all())
        self.assertEqual((steps["values"].shift().iloc[1:] - steps["values_removed"].iloc[1:]).tolist(), steps["values"].iloc[1:].tolist())
        self.assertEqual(steps["values"].iloc[-1], data["use"].sum())
        self.assertFalse(data.loc[data["use"], "value"].isna().any())
        self.assertEqual(steps.set_index("step")["values_removed"].iloc[1:].loc[lambda n: n > 0].to_dict(), data["excluded_by"].value_counts().to_dict())
        counts = self.table("o_exclusions.tsv").groupby("rule")["values_removed"].sum().to_dict()
        self.assertEqual(counts, data["excluded_by"].value_counts().drop(["control", "not_measured"], errors="ignore").to_dict())
        return data, self.table("o_sample_qc.tsv").set_index("sample_id"), self.table("o_assay_qc.tsv").set_index("feature_id"), self.table("o_findings.tsv")

    def by_rule(self, data, rule, column="sample_id"):
        return set(data.loc[data["excluded_by"] == rule, column])

    def test_plate_layout(self):
        """The samples in column 3 of the plates are 2 NPX higher. The test data have no wells, so they are added here."""
        data = pq.read_table(self.work / "lod.parquet").to_pandas()
        order = {sample: number for number, sample in enumerate(data["sample_uid"].unique())}
        place = data["sample_uid"].map(order)
        data["well_id"] = [f"{'ABCDEFGH'[number % 8]}{number // 8 % 12 + 1}" for number in place]
        data.loc[data["well_id"].str.endswith("3") & (data["sample_type"] == "SAMPLE"), "value"] += 2
        pq.write_table(pa.Table.from_pandas(data, schema=pq.read_schema(self.work / "lod.parquet"), preserve_index=False), self.work / "wells.parquet")
        self.summary(npx="wells.parquet")
        lines = [line for line in (self.work / "o_plate_layout_mqc.tsv").read_text().splitlines() if not line.startswith("#")]
        table = pd.read_csv(io.StringIO("\n".join(lines)), sep="\t", index_col="Well")
        self.assertEqual(list(table.columns), [f"col {number}" for number in range(1, 13)])
        middle = table.median()
        self.assertGreater(middle["col 3"], 1.5)
        self.assertLess(middle.drop("col 3").abs().max(), 0.5)
        blocks = pd.read_csv(self.work / "o_blocks_mqc.tsv", sep="\t", comment="#", index_col="Block")
        self.assertEqual(blocks.loc["quality: Inflammation, block 2", ["PASS", "WARN", "FAIL"]].tolist(), [39, 0, 1])

    def test_default_actions(self):
        data, samples, assays, findings = self.summary()
        out = {rule: self.by_rule(data, rule) for rule in data["excluded_by"].dropna().unique()}
        self.assertEqual(out.pop("sample_vendor_fail"), {"0607"})
        self.assertEqual(out.pop("excluded_by_user"), {"0640"})
        self.assertEqual(len(out.pop("replicate_not_used") & {"0609", "0610"}), 1)
        self.assertEqual(set(out), {"control"})
        self.assertEqual(set(data.loc[data["excluded_by"] == "sample_vendor_fail", "block"]), {"2"})
        self.assertEqual(samples.loc[["0607", "0640", "0611", "0601"], "status"].tolist(), ["FLAG", "FAIL", "FLAG", "PASS"])
        self.assertEqual(samples.loc[["0607", "0640", "0611"], "used"].tolist(), ["partly", "no", "yes"])
        self.assertEqual(samples.loc["0611", "findings"], "pca_outlier; unusual_spread")
        low = assays[assays["findings"].str.contains("low_detectability")]
        self.assertIn("LIF", set(low["assay"]))
        self.assertEqual(set(low["used"]), {"yes"})
        self.assertEqual(findings.loc[findings["rule"] == "excluded_by_user", "value"].tolist(), ["consent withdrawn"])
        self.assertFalse(findings[["meaning", "what_to_do", "action"]].isna().any(axis=None))

    def test_failed_samples(self):
        data, samples, _, _ = self.summary("--sample_fail_action", "exclude")
        self.assertEqual(samples.loc["0607", "used"], "no")
        data, samples, _, _ = self.summary("--sample_fail_action", "flag")
        self.assertEqual(self.by_rule(data, "not_measured"), {"0607"})
        self.assertEqual(samples.loc["0607", ["status", "used", "findings"]].tolist(), ["FLAG", "yes", "sample_vendor_fail"])
        data, samples, _, _ = self.summary("--max_failed_fraction", 0.4)
        self.assertEqual(self.by_rule(data, "too_many_failed"), {"0607"})
        self.assertEqual(samples.loc["0607", ["status", "findings"]].tolist(), ["FAIL", "sample_vendor_fail; too_many_failed"])

    def test_outliers_and_identity(self):
        data, samples, _, _ = self.summary("--outlier_action", "exclude", "--identity_action", "exclude")
        self.assertEqual(self.by_rule(data, "unusual_spread"), {"0611"})
        self.assertEqual(self.by_rule(data, "sex_disagrees"), {"0605", "0606"})
        self.assertEqual(self.by_rule(data, "matches_another_person"), {"0623", "0624", "0631", "0632"})
        # Haemolysis and control findings only flag
        self.assertEqual(samples.loc[["0616", "0619"], "used"].tolist(), ["yes", "yes"])

    def test_replicates(self):
        def used(*extra, **files):
            _, samples, _, _ = self.summary(*extra, **files)
            return samples.loc[["0609", "0610"], "used"].tolist()

        self.assertEqual(used("--replicate_handling", "first"), ["yes", "no"])
        self.assertEqual(used("--replicate_handling", "keep"), ["yes", "yes"])
        # A finding counts more than the order, and an excluded replicate is never chosen
        flags = self.table("q_sample_flags.tsv")
        try:
            pd.concat([flags, flags[flags["sample_id"] == "0616"].assign(sample_id="0609")]).to_csv(self.work / "q_sample_flags.tsv", sep="\t", index=False)
            self.assertEqual(used(), ["no", "yes"])
        finally:
            flags.to_csv(self.work / "q_sample_flags.tsv", sep="\t", index=False)
        people = pd.read_csv(self.work / "quality_samples.tsv", sep="\t", dtype="str", keep_default_na=False)
        people.loc[people["sample_id"] == "0609", ["exclude", "exclude_reason"]] = ["true", "broken tube"]
        people.to_csv(self.work / "excluded.tsv", sep="\t", index=False)
        self.assertEqual(used("--replicate_handling", "first", samples="excluded.tsv"), ["no", "yes"])

    def test_assay_warnings(self):
        data, _, assays, _ = self.summary("--assay_warn_action", "mask")
        out = data[data["excluded_by"] == "assay_vendor_warning"]
        self.assertEqual((set(out["assay"]), set(out["plate_id"])), ({"FST"}, {"Plate2"}))
        self.assertEqual(assays.loc[assays["assay"] == "FST", ["status", "used"]].values.tolist(), [["FLAG", "partly"]])
        data, _, assays, _ = self.summary("--assay_warn_action", "exclude")
        self.assertEqual(set(data.loc[data["excluded_by"] == "assay_vendor_warning", "plate_id"]), {"Plate1", "Plate2"})
        self.assertEqual(assays.loc[assays["assay"] == "FST", ["status", "used"]].values.tolist(), [["FAIL", "no"]])

    def test_detectability(self):
        def change(data):
            # TNF is below the LOD in all controls and in no case, EGF in 20% of the samples
            controls = data["sample_id"].between("0621", "0640")
            data.loc[data["assay_type"].eq("assay") & data["sample_type"].eq("SAMPLE"), "below_lod"] = False
            data.loc[controls & (data["assay"] == "TNF"), "below_lod"] = True
            data.loc[data["sample_id"].between("0601", "0608") & (data["assay"] == "EGF"), "below_lod"] = True

        npx = self.with_values(change)

        def removed(*extra):
            data, *_ = self.summary("--lod_action", "exclude", *extra, npx=npx)
            return self.by_rule(data, "low_detectability", "assay")

        self.assertEqual(removed(), {"TNF"})
        self.assertEqual(removed("--max_below_lod", 0.1), {"TNF", "EGF"})
        self.assertEqual(removed("--lod_group", "group"), set())
        self.assertEqual(removed("--lod_group", "group", "--lod_group_rule", "any"), {"TNF", "EGF"})
        with self.assertRaisesRegex(AssertionError, "has no such column"):
            removed("--lod_group", "absent")

    def test_nothing_to_judge(self):
        """No status, no LOD and too few samples: the result is not PASS."""
        few = self.data[self.data["sample_id"].isin(["0601", "0602", "0603"])].copy()
        few[["sample_qc", "assay_qc"]] = "NOT_AVAILABLE"
        few["lod"], few["below_lod"] = float("nan"), pd.array([None] * len(few), dtype="boolean")
        few.loc[few["sample_id"] == "0603", "value"] = float("nan")
        few.to_parquet(self.work / "few.parquet")
        self.step("npx_lod.py", "--npx", "few.parquet", "--lod_method", "none", "--dataset", "quality", "--prefix", "none")
        try:
            self.checks("few.parquet", "none_detectability.tsv")
            _, samples, assays, _ = self.summary(npx="few.parquet", samples=None)
        finally:
            self.checks("lod.parquet")
        self.assertEqual(samples["status"].tolist(), ["NOT_AVAILABLE", "NOT_AVAILABLE", "FAIL"])
        self.assertEqual(samples.loc["0603", "findings"], "not_measured")
        self.assertEqual(set(assays["status"]), {"NOT_AVAILABLE"})


class Bridge(Study):
    """Second batch with 12 samples of the first. Every assay of it is shifted by a known amount."""

    @classmethod
    def setUpClass(cls):
        super().setUpClass()
        both = cls.read("quality", CASES / "bridge_samples.csv"), cls.read("quality2", CASES / "bridge_samples.csv")
        cls.both = [data.assign(use=(data["sample_type"] == "SAMPLE") & (data["assay_type"] == "assay") & data["value"].notna(), excluded_by=pd.Series(pd.NA, index=data.index, dtype="str"), plate_shift=0.0) for data in both]

    def setUp(self):
        self.first, self.second = (data.copy() for data in self.both)
        self.meta = [{"id": name, "product": "explore384", "matrix": "serum", "quant_type": "NPX"} for name in ("quality", "quality2")]

    def plan(self, *extra, samples=CASES / "bridge_samples.csv"):
        self.first.to_parquet(self.work / "one.parquet")
        self.second.to_parquet(self.work / "two.parquet")
        (self.work / "meta.json").write_text(json.dumps(self.meta))
        self.step("npx_bridge_plan.py", "--npx", "one.parquet", "two.parquet", "--meta", "meta.json", "--samples", samples, "--guidance", REPO / "assets/bridge_guidance.yml", "--prefix", "b", *extra)
        return self.table("b_bridge_plan.tsv").iloc[0], pd.read_csv(self.work / "b_bridges.tsv", sep="\t", dtype="str")

    def join(self, *options, extra=()):
        """In the pipeline the shifts come from OlinkAnalyze."""
        _, pairs = self.plan()
        one, two = (data[data["use"]].pivot(index="feature_id", columns="sample_id", values="value") for data in (self.first, self.second))
        shift = (one[pairs["sample_id_reference"]].to_numpy() - two.reindex(one.index)[pairs["sample_id"]].to_numpy()).tolist()
        rows = [("quality2", name, name, float(pd.Series(values).median()), "test") for name, values in zip(one.index, shift, strict=True)]
        pd.DataFrame([*rows, *extra], columns=["dataset", "feature_id", "reference_feature_id", "shift", "method"]).to_parquet(self.work / "shifts.parquet")
        self.step("npx_bridge.py", "--npx", "one.parquet", "two.parquet", "--plan", "b_bridge_plan.tsv", "--bridges", "b_bridges.tsv", "--shifts", "shifts.parquet", "--prefix", "b", *options)
        return pd.read_parquet(self.work / "b.parquet"), self.table("b_bridge_quality.tsv"), self.table("b_bridge_summary.tsv").iloc[0]

    def test_plan(self):
        plan, pairs = self.plan()
        self.assertEqual(plan[["reference", "kind", "bridge_samples", "connected"]].tolist(), ["quality", "same product", 12, "yes"])
        self.assertEqual(pairs.loc[0, ["subject_id", "sample_id_reference", "sample_id"]].tolist(), ["P01", "0601", "0801"])
        plan, pairs = self.plan("--reference", "quality2")
        self.assertEqual([plan["dataset"], pairs.loc[0, "sample_id_reference"]], ["quality", "0801"])

    def test_datasets_that_cannot_be_connected(self):
        for key, value, reason in (("matrix", "csf", "Different sample materials"), ("quant_type", "QUANT", "Concentrations are not bridged"), ("product", "target96", "has no method")):
            before, self.meta[1][key] = self.meta[1][key], value
            plan, pairs = self.plan()
            self.meta[1][key] = before
            self.assertEqual([plan["connected"], len(pairs)], ["no", 0])
            self.assertIn(reason, plan["detail"])
        with self.assertRaisesRegex(AssertionError, "share 12 samples .* --min_bridges is 13. Use --skip_bridging"):
            self.plan("--min_bridges", 13)
        with self.assertRaisesRegex(AssertionError, "other is not a dataset of the samplesheet"):
            self.plan("--reference", "other")

    def test_only_marked_samples_are_bridges(self):
        people = pd.read_csv(CASES / "bridge_samples.csv", dtype="str", keep_default_na=False)
        people["is_bridge"] = (~people["sample_id"].isin(["0601", "0803"])).astype(str)
        people.to_csv(self.work / "marked.csv", index=False)
        _, pairs = self.plan(samples="marked.csv")
        self.assertEqual(len(pairs), 10)

    def test_join(self):
        data, quality, summary = self.join()
        # No value is lost, and the shift gives the old values back
        second = data[data["dataset"] == "quality2"]
        old = self.second.set_index(["feature_id", "sample_id"])["value"]
        pd.testing.assert_series_equal(second.set_index(["feature_id", "sample_id"]).eval("value - bridge_shift").sort_index(), old[old.index.isin(second.set_index(["feature_id", "sample_id"]).index)].sort_index(), check_names=False)
        self.assertTrue((data.loc[data["dataset"] == "quality", "bridge_shift"] == 0).all())
        # Material that was measured twice counts once
        twice = second[second["excluded_by"] == "measured_in_reference"]
        self.assertEqual(twice["sample_id"].nunique(), 12)
        self.assertFalse(twice["use"].any())
        self.assertEqual(quality["used"].unique().tolist(), ["yes"])
        self.assertLess(summary["Difference in new samples"], 0.1)
        self.assertGreater(summary["Difference before"], 0.3)
        self.assertLess(summary["Variance by dataset after"], summary["Variance by dataset before"])

    def test_assay_that_does_not_agree(self):
        bad = self.second["assay"] == "TNF"
        self.second.loc[bad, "value"] = self.second.loc[bad, "value"].to_numpy()[::-1]
        _, quality, summary = self.join()
        self.assertEqual(quality.set_index("assay").loc["TNF", "result"], "poor")
        self.assertGreaterEqual(summary["Poorly bridged"], 1)

    def test_linked_samples(self):
        def linked(*rows):
            (self.work / "map.csv").write_text("\n".join(["dataset_1,sample_id_1,dataset_2,sample_id_2", *rows]) + "\n")
            return self.plan("--id_map", "map.csv")

        # One new pair, in the other order, and one that replaces the pair with the same person
        plan, pairs = linked("quality2,0914,quality,0640", "quality,0604,quality2,0801")
        self.assertEqual([plan["bridge_samples"], len(pairs)], [13, 13])
        names = dict(zip(pairs["sample_id"], pairs["sample_id_reference"], strict=True))
        self.assertEqual([names["0914"], names["0801"], names["0802"]], ["0640", "0604", "0603"])
        self.assertNotIn("0601", names.values())
        with self.assertRaisesRegex(AssertionError, "not in the sample table: quality2: 9999"):
            linked("quality,0601,quality2,9999")
        # A linked sample that did not pass the quality control
        self.second.loc[self.second["sample_id"] == "0914", "use"] = False
        plan, pairs = linked("quality,0640,quality2,0914")
        self.assertEqual(len(pairs), 12)
        self.assertIn("1 of 1 pairs of --id_map were not used", plan["detail"])

    def test_bamboo(self):
        # The second batch is built from the first one, so that the right answer is known
        _, pairs = self.plan()
        random = np.random.default_rng(1)
        names = sorted(self.first.loc[self.first["use"], "feature_id"].unique())
        factor = pd.Series(random.normal(0, 0.05, len(names)), names)
        values = self.first[self.first["use"]].set_index(["feature_id", "sample_id"])["value"]
        true = dict(zip(pairs["sample_id"], pairs["sample_id_reference"], strict=True))
        rows = self.second["use"] & self.second["sample_id"].isin(true)
        reference = [values.get((row.feature_id, true[row.sample_id]), np.nan) for row in self.second[rows].itertuples()]
        # reference = 0.4 + 1.1 x value + factor. One bridge sample is 3 lower in all assays
        changed = (np.array(reference) - 0.4 - self.second.loc[rows, "feature_id"].map(factor)) / 1.1 + random.normal(0, 0.02, rows.sum())
        self.second.loc[rows, "value"] = changed - 3 * (self.second.loc[rows, "sample_id"] == "0805")
        self.second.loc[rows, "below_lod"] = False
        self.first["below_lod"] = False
        assay = names[0]
        self.second.loc[rows & (self.second["feature_id"] == assay) & (self.second["sample_id"] < "0809"), "below_lod"] = True
        data, quality, summary = self.join("--method", "bamboo")

        intercept, slope = (float(number) for number in re.search(r"new value = (\S+) \+ (\S+) x value", summary["Note"]).groups())
        self.assertAlmostEqual(slope, 1.1, delta=0.03)
        self.assertRegex(summary["Note"], "left out because they differ from the others: 0805")
        self.assertRegex(summary["Note"], r"With the median, the difference in new samples would be 0\.\d+\.")
        usual = float(re.search(r"would be (\S+)\.$", summary["Note"]).group(1))
        self.assertLess(summary["Difference in new samples"], usual)
        self.assertEqual(set(quality["method"]), {"BAMBOO"})
        # Fewer than 6 bridge samples above the limit of detection
        self.assertEqual(quality.set_index("feature_id").loc[assay, "result"], "poor")
        # The values are right again, and the limit of detection is on the same scale
        second = data[(data["dataset"] == "quality2") & data["sample_id"].isin(true) & (data["sample_id"] != "0805") & data["value"].notna()]
        error = second["value"] - [values.get((row.feature_id, true[row.sample_id]), np.nan) for row in second.itertuples()]
        self.assertLess(error.abs().quantile(0.95), 0.15)
        old = self.second.set_index(["feature_id", "sample_id"])
        new = data[data["dataset"] == "quality2"].set_index(["feature_id", "sample_id"])
        old = old.loc[new.index]
        pd.testing.assert_series_equal(new["value"] - new["bridge_shift"], old["value"], check_names=False)
        distance = (new["value"] - new["lod"]).dropna()
        np.testing.assert_allclose(distance, (old["value"] - old["lod"]).loc[distance.index] * slope, atol=0.01)

    def test_bamboo_needs_ten_bridges(self):
        people = pd.read_csv(CASES / "bridge_samples.csv", dtype="str", keep_default_na=False)
        people["is_bridge"] = (~people["sample_id"].isin(["0801", "0802", "0803"])).astype(str)
        people.to_csv(self.work / "marked.csv", index=False)
        with self.assertRaisesRegex(AssertionError, "bamboo needs at least 10 bridge samples, but 'quality' and 'quality2' share 9"):
            self.plan("--method", "bamboo", samples="marked.csv")

    def test_every_assay_is_used_once(self):
        ids = self.first.loc[self.first["assay"] == "TNF", "feature_id"].iloc[0], self.first.loc[self.first["assay"] == "CRP", "feature_id"].iloc[0]
        data, quality, _ = self.join(extra=[("quality2", ids[0], ids[1], 0.0, "test"), ("quality2", ids[1], ids[0], 0.0, "test")])
        used = quality[quality["used"] == "yes"]
        self.assertFalse(used.duplicated("feature_id").any() or used.duplicated("reference_feature_id").any())
        self.assertFalse(data.duplicated(["dataset", "sample_id", "feature_id"]).any())


class Plates(Study):
    """Comparison and normalisation of the plates. Cases are on plate 1 and controls on plate 2, both sexes are on both plates."""

    def setUp(self):
        self.study = self.data.assign(use=(self.data["sample_type"] == "SAMPLE") & (self.data["assay_type"] == "assay") & self.data["value"].notna(), excluded_by=None)

    def plates(self, *extra, traits=("reported_sex:categorical",), shifts=False, samples="quality_samples.tsv"):
        self.study.to_parquet(self.work / "p.parquet")
        if shifts:
            # In the pipeline this comes from OlinkAnalyze
            used = self.study[self.study["use"] & ~self.study["sample_qc"].isin(["WARN", "FAIL"])]
            plate = used.groupby(["feature_id", "plate_id"])["value"].median().rename("shift").reset_index()
            plate["shift"] = plate["feature_id"].map(used.groupby("feature_id")["value"].median()) - plate["shift"]
            plate.to_parquet(self.work / "shifts.parquet")
            extra = ("--shifts", "shifts.parquet", "--min_plate_samples", 15, *extra)
        self.step("npx_normalise.py", "--npx", "p.parquet", "--samples", samples, "--traits", *traits, "--dataset", "quality", "--prefix", "n", *extra)
        return pd.read_parquet(self.work / "n.parquet"), self.table("n_plate_effects.tsv").set_index("assay"), self.table("n_plate_balance.tsv").set_index("trait")

    def test_nothing_is_changed_by_default(self):
        data, effects, balance = self.plates(traits=("group:categorical", "reported_sex:categorical"))
        self.assertTrue((data["plate_shift"] == 0).all())
        self.assertTrue(data["value"].equals(self.study["value"]))
        self.assertEqual(set(effects["normalised"]), {"no"})
        self.assertEqual(balance["result"].to_dict(), {"group": "differs", "reported_sex": "no sign of a difference"})
        self.assertEqual(balance["strength"].round(6)["group"], 1)
        self.assertEqual(balance["number"].tolist(), [20, 20])
        self.assertIn("@plate", balance.loc["group", "what_to_do"])

    def test_plate_effect_is_removed_and_can_be_undone(self):
        plate = (self.study["assay"] == "TNF") & (self.study["plate_id"] == "Plate2")
        self.study.loc[plate, "value"] += 1.5
        data, effects, _ = self.plates(shifts=True)
        self.assertGreater(effects.loc["TNF", "control_difference"], 1.2)
        self.assertLess(effects.loc["TNF", "control_difference_after"], effects.loc["TNF", "control_difference"] / 2)
        self.assertLess(effects.loc["TNF", "plate_percent_after"], 5)
        self.assertGreater(effects.loc["TNF", "plate_percent"], 20)
        # The limit of detection moves with the values, and the shift gives the old values back
        pd.testing.assert_series_equal(data["value"] - data["plate_shift"], self.study["value"], check_names=False)
        pd.testing.assert_series_equal(data["value"] - data["lod"], self.study["value"] - self.study["lod"], check_names=False)
        self.assertEqual(data["below_lod"].tolist(), self.study["below_lod"].tolist())
        self.assertTrue((data.loc[data["assay_type"] != "assay", "plate_shift"] == 0).all())

    def test_stops_if_the_samples_were_not_randomised(self):
        with self.assertRaisesRegex(AssertionError, r"group: differs \(P = 0.0001\)"):
            self.plates(traits=("group:categorical",), shifts=True)
        with self.assertRaisesRegex(AssertionError, "No trait could be compared"):
            self.plates(traits=(), shifts=True)
        _, effects, _ = self.plates("--allow_unrandomised", traits=("group:categorical",), shifts=True)
        self.assertEqual(set(effects["normalised"]), {"yes"})

    def test_small_plates(self):
        with self.assertRaisesRegex(AssertionError, "needs 24 samples on each plate"):
            self.plates("--min_plate_samples", 24, shifts=True)
        # One assay with too few values keeps the normalisation of the vendor on both plates
        self.study.loc[(self.study["assay"] == "TNF") & (self.study["sample_id"] < "0610"), "use"] = False
        data, effects, _ = self.plates(shifts=True)
        self.assertEqual(effects.loc["TNF", ["normalised", "smallest_plate", "reason"]].tolist(), ["no", 11, "fewer than 15 samples on a plate"])
        self.assertTrue((data.loc[data["assay"] == "TNF", "plate_shift"] == 0).all())

    def test_continuous_traits_and_too_few_people(self):
        people = pd.read_csv(self.work / "quality_samples.tsv", sep="\t", dtype="str", keep_default_na=False)
        number = people["subject_id"].str[1:].astype(int)
        people["age"] = (30 + number).astype(str)
        people["bmi"] = (20 + number * 7 % 11).astype(str)
        people["score"] = number.where(number % 4 == 0).astype("Int64").astype(str).replace("<NA>", "")
        people["visit"] = people["sample_id"].astype(int) % 2
        people.to_csv(self.work / "traits.tsv", sep="\t", index=False)
        _, _, balance = self.plates(traits=("age:continuous", "bmi:continuous", "score:continuous", "visit:categorical"), samples="traits.tsv")
        self.assertEqual(balance["result"].tolist(), ["differs", "no sign of a difference", "not possible", "no sign of a difference"])
        self.assertIn("fewer than 10 people", balance.loc["score", "detail"])
        # A trait that changes within a person is compared between samples
        self.assertEqual(balance.loc["visit", ["compared", "number"]].tolist(), ["samples", 40])


class QcRules(unittest.TestCase):
    def test_every_rule_is_explained_used_and_documented(self):
        code = "".join((REPO / "bin" / name).read_text() for name in SCRIPTS)
        page = (REPO / "docs" / "output.md").read_text()
        for rule, text in RULES.items():
            with self.subTest(rule):
                self.assertIn(f'"{rule}"', code)
                self.assertEqual(set(text), {"level", "meaning", "what_to_do"})
                self.assertIn(text["level"], ("assay", "assay_plate", "sample", "sample_panel", "sample_block", "value"))
                self.assertRegex(page, rf"\| `{rule}` +\| `{text['level']}` +\| {re.escape(text['meaning'])} +\| {re.escape(text['what_to_do'])} +\|")
        self.assertLessEqual(set(re.findall(r'"rule": "(\w+)"', code)), set(RULES))


if __name__ == "__main__":
    main()
