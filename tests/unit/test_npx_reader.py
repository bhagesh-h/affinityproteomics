#!/usr/bin/env python3
"""Tests of the reading and checking rules (bin/npx_*.py) on the files in tests/data.

Runs the scripts as the pipeline does. Needs only the image of the NPX modules:
    dev/nfdev unit
"""

import gzip
import json
import re
import signal
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

import pandas as pd
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
import npx_common  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
CASES = REPO / "tests" / "data" / "cases"
RULES = yaml.safe_load((REPO / "assets" / "check_rules.yml").read_text())


def script(name, *args, cwd, limit=120):
    """Runs a script of the pipeline. A script that does not end is stopped, and the error says where it was."""
    command = [sys.executable, "-X", "faulthandler", REPO / "bin" / name, *map(str, args)]
    with subprocess.Popen(command, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True) as process:
        try:
            out, err = process.communicate(timeout=limit)
        except subprocess.TimeoutExpired:
            # With this signal Python prints the stack of every thread
            process.send_signal(signal.SIGABRT)
            try:
                _, err = process.communicate(timeout=10)
            except subprocess.TimeoutExpired:
                process.kill()
                _, err = process.communicate()
            raise AssertionError(f"{name} did not end within {limit} seconds:\n{err}") from None
    return subprocess.CompletedProcess(command, process.returncode, out, err)


class Reader(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.work = Path(folder.name)

    def read(self, *files, product="explore3072", dataset="cases", samples=None, id_match="exact", harmonise=(), platform="olink"):
        """Inspect, harmonise and check. Returns data, findings by rule, and the inspection of the last file."""
        parts = []
        for number, file in enumerate(files):
            result = script("npx_inspect.py", "--input", file, "--output", f"{number}.json", cwd=self.work)
            self.assertEqual(result.returncode, 0, result.stderr)
            result = script(
                "npx_harmonise.py", "--input", file, "--inspect", f"{number}.json", "--dataset", dataset, "--prefix", f"part{number}", "--platform", platform,
                "--platforms", REPO / "assets/platforms.yml", "--synonyms", REPO / "assets/column_synonyms.tsv", *harmonise, cwd=self.work,
            )  # fmt: skip
            self.assertEqual(result.returncode, 0, result.stderr)
            parts.append(number)
        extra = ["--samples", samples, "--id_match", id_match] if samples else []
        result = script(
            "npx_check.py", "--npx", *[f"part{n}.parquet" for n in parts], "--logs", *[f"part{n}_harmonise_log.tsv" for n in parts],
            "--inspect", *[f"{n}.json" for n in parts], "--dataset", dataset, "--product", product, "--matrix", "serum", "--platform", platform,
            "--platforms", REPO / "assets/platforms.yml", "--rules", REPO / "assets/check_rules.yml", "--prefix", "out", *extra, cwd=self.work,
        )  # fmt: skip
        self.assertEqual(result.returncode, 0, result.stderr)
        self.output = result.stdout + result.stderr
        findings = pd.read_csv(self.work / "out_check.tsv", sep="\t", keep_default_na=False).set_index("rule")
        return pd.read_parquet(self.work / "out.parquet"), findings, json.loads((self.work / f"{parts[-1]}.json").read_text())

    def refused(self, file, step="npx_inspect.py", **options):
        """Message of a file that must stop the run."""
        result = script("npx_inspect.py", "--input", CASES / file, "--output", "i.json", cwd=self.work)
        if step == "npx_harmonise.py":
            self.assertEqual(result.returncode, 0, result.stderr)
            arguments = [item for key, value in options.items() for item in (f"--{key}", value)]
            result = script(
                step, "--input", CASES / file, "--inspect", "i.json", "--dataset", "cases", "--prefix", "x",
                "--platforms", REPO / "assets/platforms.yml", "--synonyms", REPO / "assets/column_synonyms.tsv", *arguments, cwd=self.work,
            )  # fmt: skip
        self.assertEqual(result.returncode, 2)  # a mistake in the input always stops the run
        self.assertTrue(result.stderr.startswith("ERROR: "), result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        return result.stderr


class SameContent(Reader):
    """The form of the file must not change the result."""

    def test_every_form_gives_the_same_table(self):
        columns = ["source_file", "source_row"]
        plain, findings, info = self.read(CASES / "plain.csv")
        self.assertEqual(len(plain), 105)
        self.assertFalse(set(findings["severity"]) & {"error", "warning"})
        self.assertEqual((info["delimiter"], info["line_ends"], info["encoding"]), (",", "LF", "utf-8"))
        forms = {
            "carriage_return.csv": {"line_ends": "CR"},
            "semicolon_decimal_comma.csv": {"delimiter": ";"},
            "tab_windows_line_ends.txt": {"delimiter": "\t", "line_ends": "CRLF", "encoding": "utf-8 with byte order mark"},
            "export.zip": {"compression": "zip", "inner_file": "project_NPX.csv", "notes": ["checksum in checksum_sha256.txt matches"]},
            "plain.csv.gz": {"compression": "gzip"},
        }
        for file, expected in forms.items():
            with self.subTest(file):
                data, _, info = self.read(CASES / file)
                pd.testing.assert_frame_equal(data.drop(columns=columns), plain.drop(columns=columns))
                self.assertEqual({key: info[key] for key in expected}, expected)
        with self.subTest("one file per panel"):
            data, _, _ = self.read(CASES / "panel_inflammation.csv", CASES / "panel_oncology.csv")
            pd.testing.assert_frame_equal(data.drop(columns=columns), plain.drop(columns=columns))

    def test_parquet_and_excel(self):
        plain, _, _ = self.read(CASES / "plain.csv")
        table = pd.read_csv(CASES / "plain.csv", dtype="str", keep_default_na=False)
        for column in ("NPX", "LOD"):
            table[column] = table[column].astype("float64")
        table.to_parquet(self.work / "export.parquet")
        table.to_excel(self.work / "export.xlsx", index=False)
        # Some programs write "A1" as the size of the table, whatever its size
        with zipfile.ZipFile(self.work / "export.xlsx") as source, zipfile.ZipFile(self.work / "wrong_size.xlsx", "w") as target:
            for name in source.namelist():
                content = source.read(name).decode()
                changed = re.sub(r'<dimension ref="[^"]+"', '<dimension ref="A1"', content)
                self.assertEqual(changed != content, name == "xl/worksheets/sheet1.xml")
                target.writestr(name, changed)
        for file, form in (("export.parquet", "parquet"), ("export.xlsx", "excel"), ("wrong_size.xlsx", "excel")):
            with self.subTest(file):
                data, _, info = self.read(self.work / file)
                self.assertEqual(info["format"], form)
                pd.testing.assert_frame_equal(data.drop(columns="source_file"), plain.drop(columns="source_file"))

    def test_same_input_gives_same_file(self):
        self.read(CASES / "plain.csv")
        first = (self.work / "out.parquet").read_bytes()
        self.read(CASES / "plain.csv")
        self.assertEqual(first, (self.work / "out.parquet").read_bytes())


class Content(Reader):
    def test_types_and_ids(self):
        data, _, _ = self.read(CASES / "plain.csv")
        self.assertIn("0012", set(data["sample_id"]))
        self.assertEqual(data.groupby("sample_type")["sample_id"].nunique().to_dict(), {"NEGATIVE_CONTROL": 1, "PLATE_CONTROL": 1, "SAMPLE": 12, "SAMPLE_CONTROL": 1})
        self.assertEqual(set(data.loc[data["feature_id"] == "OID20104", "uniprot"]), {"Q14213;Q8NEV9"})
        self.assertEqual(set(data["platform"]), {"olink"})
        self.assertEqual(set(data["unit"]), {"NPX"})

    def test_two_qc_columns(self):
        data, findings, _ = self.read(CASES / "two_qc_columns.csv")
        self.assertEqual(findings.loc["qc_columns_disagree", "count"], 3)
        self.assertEqual(set(data.loc[data["sample_qc"] == "WARN", "sample_id"]), {"0045"})

    def test_sample_type_that_is_no_type(self):
        data, findings, _ = self.read(CASES / "sample_type_plasma.csv")
        self.assertEqual(findings.loc["sample_type_from_name", "count"], 3)
        self.assertEqual(data.loc[data["sample_type"] == "SAMPLE", "sample_id"].nunique(), 12)

    def test_no_qc_columns_is_not_passed(self):
        data, findings, _ = self.read(CASES / "no_qc_columns.csv")
        self.assertEqual(set(data["sample_qc"]) | set(data["assay_qc"]), {"NOT_AVAILABLE"})
        self.assertIn("qc_not_available", findings.index)
        self.assertIn("sample_type_unknown", findings.index)

    def test_mixed_normalisation(self):
        _, findings, _ = self.read(CASES / "mixed_normalisation.csv")
        self.assertEqual(findings.loc["mixed_normalisation", "severity"], "warning")

    def test_incomplete_panel_ignores_controls(self):
        _, findings, _ = self.read(CASES / "incomplete_panel.csv")
        self.assertEqual(findings.loc["incomplete_panels", ["count", "examples"]].to_list(), [1, "78"] if findings.loc["incomplete_panels", "examples"] == 78 else [1, "0078"])
        table = pd.read_csv(self.work / "out_completeness.tsv", sep="\t", dtype="str")
        self.assertEqual(table.loc[table["status"] == "missing", ["sample_id", "panel"]].values.tolist(), [["0078", "Oncology"]])

    def test_panel_annotation(self):
        (self.work / "names.csv").write_text("OlinkID,UniProt,Assay\nOID20101,P00001,NEW\n")
        data, _, _ = self.read(CASES / "plain.csv", harmonise=["--panel_annotation", "names.csv"])
        self.assertEqual(data.loc[data["feature_id"] == "OID20101", ["uniprot", "assay"]].drop_duplicates().values.tolist(), [["P00001", "NEW"]])

    def test_reveal_subset(self):
        data, findings, _ = self.read(REPO / "tests/data/reveal_subset.csv.gz", product="reveal")
        self.assertEqual((len(data), data["feature_id"].nunique()), (8250, 150))
        self.assertEqual(data["assay_type"].value_counts().to_dict(), {"assay": 8085, "ext_ctrl": 55, "inc_ctrl": 55, "amp_ctrl": 55})
        self.assertEqual(findings.loc["few_negative_controls", "count"], 4)
        self.assertEqual(data["count"].isna().sum(), 0)


class SampleTable(Reader):
    def table(self, change):
        text = change((CASES / "samples.csv").read_text())
        (self.work / "samples.csv").write_text(text)
        return self.work / "samples.csv"

    def test_exact_match(self):
        _, findings, _ = self.read(CASES / "plain.csv", samples=CASES / "samples.csv")
        self.assertFalse(set(findings["severity"]) & {"error", "warning"})
        matched = pd.read_csv(self.work / "out_samples.tsv", sep="\t", dtype="str")
        self.assertEqual((len(matched), set(matched["match"])), (12, {"exact"}))

    def test_lost_zeros_stop_and_explain(self):
        _, findings, _ = self.read(CASES / "zeros_lost.csv", samples=CASES / "samples.csv")
        self.assertEqual(findings.loc["ids_match_only_after_trimming", ["severity", "count"]].to_list(), ["error", 12])
        status = json.loads((self.work / "out_status.json").read_text())
        self.assertIn("--id_match relaxed", status["errors"][0])

    def test_lost_zeros_relaxed(self):
        _, findings, _ = self.read(CASES / "zeros_lost.csv", samples=CASES / "samples.csv", id_match="relaxed")
        self.assertNotIn("error", set(findings["severity"]))
        matched = pd.read_csv(self.work / "out_samples.tsv", sep="\t", dtype="str").set_index("sample_id")
        self.assertEqual(matched.loc["12", ["sample_id_table", "subject_id"]].to_list(), ["0012", "S1"])

    def test_ambiguous_ids_are_never_matched(self):
        samples = self.table(lambda text: text + "cases,012,S9,V1,female,case,50\n")
        _, findings, _ = self.read(CASES / "zeros_lost.csv", samples=samples, id_match="relaxed")
        matched = pd.read_csv(self.work / "out_samples.tsv", sep="\t", dtype="str").set_index("sample_id")
        self.assertEqual(matched.loc["12", "match"], "not in table")
        self.assertEqual(findings.loc["samples_not_in_table", "count"], 1)

    def test_differences_in_both_directions(self):
        samples = self.table(lambda text: text.replace("cases,0045", "cases,9999"))
        _, findings, _ = self.read(CASES / "plain.csv", samples=samples)
        self.assertEqual(findings.loc[["samples_not_in_table", "table_rows_without_data"], "count"].to_list(), [1, 1])

    def test_nothing_shared(self):
        samples = self.table(lambda text: re.sub(r"cases,(\d+)", r"cases,X\1", text))
        _, findings, _ = self.read(CASES / "plain.csv", samples=samples)
        self.assertEqual(findings.loc["no_shared_samples", "severity"], "error")

    def test_dataset_without_rows(self):
        _, findings, _ = self.read(CASES / "plain.csv", samples=CASES / "samples.csv", dataset="other")
        self.assertEqual(findings.loc["dataset_not_in_table", "severity"], "warning")

    def test_template_of_the_sample_table(self):
        data, _, _ = self.read(CASES / "plain.csv")
        template = pd.read_csv(self.work / "out_sample_table_template.csv", dtype="str", keep_default_na=False)
        self.assertEqual(template["sample_id"].tolist(), sorted(data.loc[data["sample_type"] == "SAMPLE", "sample_id"].unique()))
        self.assertTrue(template["sample_id"].str.startswith("0").all())
        self.assertEqual(set(template["dataset"]), {"cases"})
        self.assertTrue((template.drop(columns=["dataset", "sample_id"]) == "").all(axis=None))

    def test_phenotypes_are_not_printed(self):
        samples = self.table(lambda text: text.replace(",case,", ",SECRETVALUE,"))
        self.read(CASES / "plain.csv", samples=samples)
        self.assertNotIn("SECRETVALUE", self.output)
        self.assertNotIn("SECRETVALUE", (self.work / "out_check.tsv").read_text())


class Errors(Reader):
    def test_duplicates(self):
        _, findings, _ = self.read(CASES / "duplicated.csv")
        self.assertEqual(findings.loc["duplicate_measurement", ["severity", "count"]].to_list(), ["error", 3])

    def repeated_wells(self, control, number):
        """The control of plain.csv once more on its plates, with the column 'Index' in place of wells."""
        frame = pd.read_csv(CASES / "plain.csv", dtype="str", keep_default_na=False)
        frame.insert(1, "Index", (frame.groupby("OlinkID").cumcount() + 1).astype("str"))
        again = frame[frame["SampleID"] == control]
        again = again.assign(Index=[number(row) for row in range(len(again))])
        pd.concat([frame, again]).to_csv(self.work / "wells.csv", index=False)
        return self.read(self.work / "wells.csv")

    def test_control_wells_with_one_id(self):
        """Some laboratories give two control wells of a plate the same ID. Only 'Index' tells them apart."""
        data, findings, _ = self.repeated_wells("CONTROL_SAMPLE_AS 1", lambda row: "99")
        self.assertNotIn("duplicate_measurement", findings.index)
        self.assertEqual(data.loc[data["sample_id"] == "CONTROL_SAMPLE_AS 1", "sample_uid"].nunique(), 2)
        self.assertEqual(data.duplicated(["sample_uid", "feature_id"]).sum(), 0)

    def test_index_that_is_no_well(self):
        """An index that changes from assay to assay cannot tell wells apart."""
        _, findings, _ = self.repeated_wells("CONTROL_SAMPLE_AS 1", lambda row: str(100 + row))
        self.assertEqual(findings.loc["duplicate_measurement", "severity"], "error")

    def test_people_with_one_id(self):
        """Two wells of a person with the same ID stay an error."""
        _, findings, _ = self.repeated_wells("0012", lambda row: "99")
        self.assertEqual(findings.loc["duplicate_measurement", "severity"], "error")

    def test_wrong_product(self):
        _, findings, _ = self.read(CASES / "plain.csv", product="explore_ht")
        self.assertEqual(findings.loc["product_differs", "severity"], "error")

    def test_refused_files(self):
        expected = {
            "wide_ct.csv": ("npx_inspect.py", "Ct values"),
            "no_npx_column.csv": ("npx_inspect.py", "no column 'NPX'"),
            "export_damaged.zip": ("npx_inspect.py", "does not match the checksum"),
            "linear_values.csv": ("npx_harmonise.py", "linear scale"),
            "not_numbers.csv": ("npx_harmonise.py", "not numbers: > LOD"),
        }
        for file, (step, message) in expected.items():
            with self.subTest(file):
                self.assertIn(message, self.refused(file, step))

    def test_damaged_files(self):
        """All of these were found in public records."""
        table = pd.read_csv(CASES / "plain.csv", dtype="str", keep_default_na=False)
        # Numbers after a spreadsheet program with another language, and a single lost decimal sign
        table.assign(NPX="1.474.607").to_csv(self.work / "grouped.csv", index=False)
        self.assertIn("are not numbers: 1.474.607.", message := self.refused(self.work / "grouped.csv", "npx_harmonise.py"))
        self.assertIn("A spreadsheet program has changed them", message)
        many = pd.concat([table.assign(SampleID=f"S{n}") for n in range(1 + 200 // len(table))], ignore_index=True)
        many.loc[7, "NPX"] = "242578.0"
        many.to_csv(self.work / "one.csv", index=False)
        self.assertRegex(self.refused(self.work / "one.csv", "npx_harmonise.py"), r"1 of \d+ values cannot be NPX, .*\(S\d+, OID\d+: 242578\)\. The other values look right")
        # A wide export without its first lines, and one with two tables
        lines = (CASES / "wide_npx.csv").read_text().splitlines(keepends=True)
        (self.work / "cut.csv").write_text("".join(lines[2:]))
        self.assertIn("wide export without the line 'NPX data'", self.refused(self.work / "cut.csv"))
        with pd.ExcelWriter(self.work / "two.xlsx") as book:
            for name in ("Cells", "Sera"):
                table.to_excel(book, sheet_name=name, index=False)
            pd.DataFrame({"Note": ["made up"]}).to_excel(book, sheet_name="Notes", index=False)
        self.assertIn("two.xlsx has 2 worksheets with measurements: Cells, Sera.", self.refused(self.work / "two.xlsx"))

    def test_wrong_quant_type(self):
        self.assertIn("quant_type", self.refused("plain.csv", "npx_harmonise.py", quant_type="QUANT"))


class Platforms(Reader):
    """SomaScan and NULISA files of the quality study, compared with its Olink file."""

    def study(self, *files, **options):
        data, findings, info = self.read(*files, dataset="quality", **options)
        return data[(data["sample_type"] == "SAMPLE") & (data["assay_type"] == "assay")], data, findings, info

    def expected(self):
        olink = self.study(CASES / "quality.csv.gz", product="explore384")[0]
        return olink[olink["sample_id"] != "0607"]

    def assert_same_values(self, found, shift, tolerance):
        """The same values for every sample and protein. A protein can have several assays."""
        tables = [table[["sample_id", "assay", "value"]].sort_values(["sample_id", "assay", "value"], ignore_index=True) for table in (found, self.expected())]
        pd.testing.assert_frame_equal(tables[0], tables[1].assign(value=tables[1]["value"] + shift), check_exact=False, rtol=0, atol=tolerance)

    def test_somascan(self):
        found, data, findings, info = self.study(CASES / "somascan.adat.gz", product="somascan7k", platform="somascan")
        self.assertEqual([info["format"], info["quant_type"]], ["adat", "RFU"])
        self.assertEqual(data["sample_type"].value_counts().to_dict(), {"SAMPLE": 39 * 42, "SAMPLE_CONTROL": 6 * 42, "PLATE_CONTROL": 4 * 42, "NEGATIVE_CONTROL": 6 * 42})
        self.assertEqual(data.drop_duplicates("feature_id")["assay_type"].value_counts().to_dict(), {"assay": 40, "other": 1, "hyb_ctrl": 1})
        self.assertEqual(set(data["unit"]), {"log2 RFU"})
        # One decimal place of a linear value of 256 and more
        self.assert_same_values(found, 8, 2e-2)
        self.assertEqual(set(found.loc[found["sample_qc"] == "WARN", "sample_id"]), {"0611"})
        self.assertEqual(set(found.loc[found["assay_qc"] == "WARN", "assay"]), {"FST"})
        self.assertEqual(findings.loc["scaled_to_reference", "severity"], "warning")
        self.assertFalse(set(findings.index[findings["severity"] == "error"]), findings.to_string())

    def test_somascan_limit(self):
        """Median and 3.3 times the scaled median absolute deviation of the buffer wells, on the linear scale."""
        data = self.study(CASES / "somascan.adat.gz", product="somascan7k", platform="somascan")[1]
        one = data[data["feature_id"] == "10000-1"]
        buffer = 2 ** one.loc[one["sample_type"] == "NEGATIVE_CONTROL", "value"]
        limit = buffer.median() + 3.3 * 1.4826 * (buffer - buffer.median()).abs().median()
        self.assertAlmostEqual(2 ** one["lod_imported"].iloc[0], limit, places=6)

    def test_nulisa(self):
        found, data, findings, info = self.study(CASES / "nulisa.csv.gz", product="nulisa", platform="nulisa")
        self.assertEqual([info["quant_type"], *set(data["unit"])], ["NPQ", "NPQ"])
        self.assertEqual(set(data["sample_type"]), {"SAMPLE", "SAMPLE_CONTROL", "PLATE_CONTROL"})
        self.assert_same_values(found, 9, 1e-6)
        self.assertIn("no_protein_ids", findings.index)
        self.assertTrue((found["uniprot"] == found["assay"]).all())
        self.assertGreater(data["count"].min(), 0)

    def test_nulisa_with_protein_table(self):
        found, _, findings, _ = self.study(CASES / "nulisa.csv.gz", product="nulisa", platform="nulisa", harmonise=("--panel_annotation", CASES / "nulisa_proteins.csv"))
        self.assertNotIn("no_protein_ids", findings.index)
        self.assertEqual(set(found["uniprot"]), set(self.expected()["uniprot"]))

    def test_pooled_controls_of_mass_spectrometry(self):
        """Runs of a pooled sample are known by their name, and a name that only contains the letters is a person."""
        names = {"QC01": "SAMPLE_CONTROL", "240617_pooled_QC_2": "SAMPLE_CONTROL", "batch1-QC": "SAMPLE_CONTROL", "P01": "SAMPLE", "FQC1": "SAMPLE", "QC1_P02": "SAMPLE"}
        rows = [[name, "P70001;P70002", "P70001", "MS1", "mass spectrometry", 20.0 + index, 19.0, 3] for index, name in enumerate(names)]
        table = pd.DataFrame(rows, columns=["SampleID", "ProteinGroup", "UniProt", "Assay", "Panel", "Log2Intensity", "LOD", "Count"])
        table.to_parquet(self.work / "liver_1_proteins.parquet", index=False)
        data = self.read(self.work / "liver_1_proteins.parquet", product="massspec", platform="massspec")[0]
        self.assertEqual(data.set_index("sample_id")["sample_type"].to_dict(), names)

    def test_incomplete_adat(self):
        text = gzip.decompress((CASES / "somascan.adat.gz").read_bytes()).decode()
        for name, content in (("header_only.adat", text.split("^TABLE_BEGIN")[0]), ("cut.adat", text[:-200])):
            (self.work / name).write_text(content)
            with self.subTest(name):
                self.assertIn("not complete", self.refused(self.work / name))

    def test_wrong_product(self):
        findings = self.study(CASES / "somascan.adat.gz", product="somascan11k", platform="somascan")[2]
        self.assertEqual(findings.loc["product_differs", "severity"], "error")


class Lod(Reader):
    """The choice of the LOD source. The calculation itself is done by OlinkAnalyze."""

    def lod(self, file, method="auto", vendor=None, product="explore3072", expect=0):
        self.read(CASES / file, product=product)
        extra = []
        if vendor:
            data = pd.read_parquet(self.work / "out.parquet")
            table = pd.DataFrame({"row_id": range(1, len(data) + 1)})
            for name in ("negative_controls", "fixed"):
                table[name] = data["feature_id"].map(vendor.get(name, {})).astype("float64")
            table.sample(frac=1, random_state=1).to_parquet(self.work / "vendor.parquet")  # the order of the rows must not matter
            lines = [f"{name}\t{'yes' if name in vendor else 'no'}\tmade up" for name in ("negative_controls", "fixed")]
            (self.work / "vendor.tsv").write_text("source\tpossible\tdetail\n" + "\n".join(lines) + "\n")
            extra = ["--vendor_lod", "vendor.parquet", "--vendor_status", "vendor.tsv"]
        result = script("npx_lod.py", "--npx", "out.parquet", "--lod_method", method, "--dataset", "cases", "--prefix", "lod", *extra, cwd=self.work)
        self.assertEqual(result.returncode, expect, result.stderr)
        if expect:
            return result.stderr
        table = pd.read_csv(self.work / "lod_detectability.tsv", sep="\t", keep_default_na=False).set_index("feature_id")
        return pd.read_parquet(self.work / "lod.parquet"), table

    def test_imported(self):
        data, table = self.lod("plain.csv")
        self.assertEqual(set(data["lod_source"]), {"imported"})
        self.assertTrue((data["lod"] == data["lod_imported"]).all())
        self.assertEqual(table["samples_measured"].unique().tolist(), [12])
        samples = data[data["sample_type"] == "SAMPLE"]
        below = (samples["value"] < samples["lod_imported"]).groupby(samples["feature_id"]).sum()
        self.assertEqual(below.to_dict(), table["samples_below_lod"].to_dict())

    def test_order_of_sources(self):
        both = {"negative_controls": {"OID40001": 1.0}, "fixed": {"OID40001": 2.0}}
        data, table = self.lod("negative_controls.csv", vendor=both, product="explore_ht")
        self.assertEqual(data.loc[data["feature_id"] == "OID40001", "lod"].unique().tolist(), [1.0])
        self.assertEqual(table.loc["OID40002", "detectability"], "no LOD")
        self.assertTrue(data.loc[data["feature_id"] == "OID40002", "below_lod"].isna().all())
        data, _ = self.lod("negative_controls.csv", vendor={"fixed": {"OID40001": 2.0}}, product="explore_ht")
        self.assertEqual(set(data["lod_source"].dropna()), {"fixed"})
        data, _ = self.lod("negative_controls.csv", vendor=both, product="explore_ht", method="fixed")
        self.assertEqual(data["lod"].max(), 2.0)

    def test_no_source(self):
        data, table = self.lod("negative_controls.csv", product="explore_ht")
        self.assertEqual(set(table["detectability"]), {"no LOD"})
        self.assertEqual(set(table["percent_below_lod"]), {""})
        self.assertTrue(data["below_lod"].isna().all())

    def test_requested_source_that_is_not_possible(self):
        message = self.lod("negative_controls.csv", product="explore_ht", method="imported", expect=2)
        self.assertIn("--lod_method imported is not possible: the export has no LOD values", message)

    def test_no_value_is_changed(self):
        data, _ = self.lod("plain.csv")
        before = pd.read_parquet(self.work / "out.parquet")
        pd.testing.assert_frame_equal(data[before.columns], before)


class Rules(unittest.TestCase):
    def test_every_rule_in_the_code_is_explained(self):
        code = "".join((REPO / "bin" / name).read_text() for name in ("npx_check.py", "npx_harmonise.py"))
        for rule, text in RULES.items():
            with self.subTest(rule):
                self.assertIn(f'"{rule}"', code)
                self.assertEqual(set(text), {"severity", "unit", "meaning", "what_to_do"})
                self.assertIn(text["severity"], ("error", "warning", "note"))
        used = set(re.findall(r'report\.add\(\s*"(\w+)"', code))
        self.assertLessEqual(used, set(RULES))

    def test_every_rule_and_column_is_documented(self):
        page = (REPO / "docs" / "output.md").read_text()
        for rule, text in RULES.items():
            with self.subTest(rule):
                self.assertRegex(page, rf"\| `{rule}` +\| {text['severity']} +\| {re.escape(text['meaning'])} +\| {re.escape(text['what_to_do'])} +\|")
        for column in [*npx_common.CANONICAL, "lod", "lod_source", "below_lod"]:
            with self.subTest(column):
                self.assertIn(f"`{column}`", page)


class Programs(unittest.TestCase):
    def test_every_script_ends_safely(self):
        """run() ends the program without the clean-up in which pyarrow can wait forever."""
        for path in (REPO / "bin").glob("npx_*.py"):
            # These two only have functions for the others
            if path.name not in ("npx_common.py", "npx_bamboo.py"):
                with self.subTest(path.name):
                    self.assertTrue(path.read_text().endswith("\n\nrun(main)\n"))

    def test_exit_codes(self):
        with tempfile.TemporaryDirectory() as folder:
            for body, code, message in (("print('done')", 0, ""), ("raise InputError('wrong file')", 2, "ERROR: wrong file\n"), ("raise SourceError('no network')", 1, "ERROR: no network\n"), ("raise ValueError('bug')", 1, "ValueError: bug\n")):
                path = Path(folder) / "program.py"
                path.write_text(f"import sys\nsys.path.insert(0, {str(REPO / 'bin')!r})\nfrom npx_common import InputError, SourceError, run\n\n\ndef main():\n    {body}\n\n\nrun(main)\n")
                result = subprocess.run([sys.executable, path], capture_output=True, text=True, check=False, timeout=60)
                self.assertEqual(result.returncode, code)
                self.assertTrue(result.stderr.endswith(message), result.stderr)
                self.assertEqual(result.stdout, "" if code else "done\n")


def main():
    """The tests read Parquet files themselves, so they end in the same way as the scripts."""
    result = unittest.main(module="__main__", verbosity=2, exit=False).result
    # 5 means that the class has no tests, as in unittest
    npx_common.leave(5 if not result.testsRun else 0 if result.wasSuccessful() else 1)


if __name__ == "__main__":
    main()
