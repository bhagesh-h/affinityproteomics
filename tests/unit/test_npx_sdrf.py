"""Draft of the sample table for a submission to PRIDE."""

import tempfile
import unittest
from pathlib import Path

import pandas as pd
from test_npx_reader import main, script  # noqa: E402

FIXED = {"platform": "olink", "unit": "NPX", "normalization": "Plate control", "source_file": "a.csv"}


class Sdrf(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)

    def draft(self, rows, people=None, *extra, product="target96", matrix="plasma_edta"):
        """rows: sample_id, sample_type, plate_id, panel, and changes of the fixed columns."""
        table = pd.DataFrame([{**FIXED, "sample_id": one[0], "sample_type": one[1], "plate_id": one[2], "sample_uid": f"d::{one[0]}::{one[2]}", "panel": one[3], **(one[4] if len(one) > 4 else {})} for one in rows])
        table.to_parquet(self.work / "npx.parquet")
        if people is not None:
            pd.DataFrame(people).to_csv(self.work / "people.tsv", sep="\t", index=False)
            extra = ("--samples", "people.tsv", *extra)
        result = script("npx_sdrf.py", "--npx", "npx.parquet", "--product", product, "--matrix", matrix, "--pipeline_version", "1.0.0", "--output", "out.sdrf.tsv", *extra, cwd=self.work)
        self.assertEqual(result.returncode, 0, result.stderr)
        # Two columns have the same name, so the header is read as a row
        lines = [line.split("\t") for line in (self.work / "out.sdrf.tsv").read_text().splitlines()]
        self.assertEqual({len(line) for line in lines}, {len(lines[0])})
        self.assertFalse([cell for line in lines for cell in line if not cell or cell != cell.strip()])
        return lines[0], [dict(zip(lines[0], line, strict=True)) for line in lines[1:]]

    def test_people_and_controls(self):
        rows = [("s1", "SAMPLE", "P1", "Inflammation"), ("s1", "SAMPLE", "P1", "Oncology"), ("s1", "SAMPLE", "P2", "Oncology"), ("s2", "SAMPLE", "P1", "Inflammation"), ("NC", "NEGATIVE_CONTROL", "P1", "Inflammation")]
        people = {"sample_id": ["s1", "s2", "NC"], "subject_id": ["A", "B", "C"], "age": ["45", "", "50"], "reported_sex": ["F", "male", "male"], "smoker  now": ["yes", "no", "no"], "disease": ["normal", "", "x"]}
        names, out = self.draft(rows, people, "--traits", "age", "smoker  now", "not_there")
        self.assertEqual([one["source name"] for one in out], ["s1", "s1", "s2", "NC"])
        self.assertEqual([one["comment[technical replicate]"] for one in out], ["1", "2", "1", "1"])
        self.assertEqual(len({one["assay name"] for one in out}), 4)
        self.assertEqual(out[0]["comment[panel name]"], "Inflammation; Oncology")
        self.assertEqual([one["characteristics[age]"] for one in out], ["45Y", "45Y", "not available", "not available"])
        self.assertEqual([one["characteristics[sex]"] for one in out], ["female", "female", "male", "not applicable"])
        self.assertEqual([one["characteristics[disease]"] for one in out], ["normal", "normal", "not available", "not applicable"])
        self.assertEqual([one["characteristics[individual]"] for one in out], ["A", "A", "B", "not applicable"])
        self.assertEqual([one["characteristics[organism part]"] for one in out], ["blood plasma"] * 3 + ["not applicable"])
        self.assertEqual([one["factor value[smoker  now]"] for one in out], ["yes", "yes", "no", "not applicable"])
        # Properties of the sample come first, then the measurement, and the studied traits at the end
        self.assertLess(max(k for k, name in enumerate(names) if name.startswith("characteristics")), names.index("assay name"))
        self.assertLess(names.index("technology type"), min(k for k, name in enumerate(names) if name.startswith("comment")))
        self.assertEqual(names[-2:], ["factor value[age]", "factor value[smoker  now]"])

    def test_without_sample_table(self):
        rows = [("s1", "SAMPLE", "P1", None, {"platform": "somascan", "unit": "log2 RFU", "normalization": None, "source_file": file}) for file in ("a.adat", "b.adat")]
        names, out = self.draft(rows, product="somascan7k", matrix="other")
        self.assertEqual((len(out), len({one["assay name"] for one in out})), (2, 2))
        self.assertEqual([out[0][name] for name in ("technology type", "comment[platform]", "comment[quantification unit]", "comment[panel name]", "characteristics[organism part]", "characteristics[disease]")], ["protein expression profiling by aptamer array", "SomaScan 7K", "RFU", "not available", "not available", "not available"])
        self.assertFalse([name for name in names if name.startswith("factor")])

    def test_ages(self):
        people = {"sample_id": [f"s{n}" for n in range(6)], "age": ["45.5", "40-49", "80+", ">=80", "old", "0.25"]}
        out = self.draft([(one, "SAMPLE", "P1", "x") for one in people["sample_id"]], people)[1]
        self.assertEqual([one["characteristics[age]"] for one in out], ["45Y6M", "40Y-49Y", ">=80Y", ">=80Y", "not available", "0Y3M"])


if __name__ == "__main__":
    main()
