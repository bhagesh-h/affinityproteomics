#!/usr/bin/env python3
"""Make the small files in tests/data/cases. One file for each difficulty that was
seen in public exports or that must be refused. All values are made up.

Usage: make_cases.py <output folder>
"""

import csv
import gzip
import io
import random
import sys
import zipfile
from hashlib import sha256
from pathlib import Path

FOLDER = Path(sys.argv[1])
rng = random.Random(7)

# Explore-like panels. IL6 is measured on both panels, one assay measures two proteins
ASSAYS = [
    ("OID20101", "P05231", "IL6", "Inflammation"), ("OID20102", "P01375", "TNF", "Inflammation"),
    ("OID20103", "P01579", "IFNG", "Inflammation"), ("OID20104", "Q14213_Q8NEV9", "EBI3_IL27", "Inflammation"),
    ("OID21101", "P05231", "IL6", "Oncology"), ("OID21102", "P15692", "VEGFA", "Oncology"),
    ("OID21103", "P01133", "EGF", "Oncology"),
]  # fmt: skip
SAMPLES = [f"{number:04d}" for number in (12, 45, 78, 101, 133, 160, 187, 214, 241, 268, 295, 322)]
CONTROLS = ["CONTROL_SAMPLE_AS 1", "PLATE_CONTROL 1", "NEG_CONTROL 1"]
TYPES = {"CON": "SAMPLE_CONTROL", "PLA": "PLATE_CONTROL", "NEG": "NEGATIVE_CONTROL"}
BASE = {assay[0]: rng.uniform(-1, 6) for assay in ASSAYS}
VALUES = {(s, a[0]): round(BASE[a[0]] + rng.gauss(0, 0.8), 4) for s in SAMPLES + CONTROLS for a in ASSAYS}


def rows(samples=None, assays=None):
    """Long table with the columns of an Explore export."""
    table = []
    for oid, uniprot, name, panel in assays or ASSAYS:
        for sample in samples or SAMPLES + CONTROLS:
            table.append({
                "SampleID": sample, "SampleType": TYPES.get(sample[:3], "SAMPLE"), "OlinkID": oid, "UniProt": uniprot,
                "Assay": name, "MissingFreq": "0", "Panel": panel, "Panel_Lot_Nr": "B1", "PlateID": "Plate1", "QC_Warning": "PASS",
                "LOD": f"{BASE[oid] - 2:.4f}", "NPX": f"{VALUES[sample, oid]}", "Normalization": "Plate control", "Assay_Warning": "PASS",
            })  # fmt: skip
    return table


def text(table, delimiter=",", newline="\n", drop=()):
    names = [name for name in table[0] if name not in drop]
    handle = io.StringIO()
    writer = csv.DictWriter(handle, names, delimiter=delimiter, lineterminator=newline, extrasaction="ignore")
    writer.writeheader()
    writer.writerows(table)
    return handle.getvalue()


def write(name, content):
    (FOLDER / name).write_bytes(content if isinstance(content, bytes) else content.encode())


def changed(change, table=None):
    table = table or rows()
    for row in table:
        change(row)
    return table


def wide(kind, qc=True):
    """Layout of a wide export of NPX Signature: assays in columns, one panel."""
    panel = "Olink Target 96 Inflammation(v.3021)"
    names = [f"A{number}" for number in range(1, 93)]
    values = random.Random(11)
    lines = [["Made-up project", "Olink NPX Signature 1.17.0"], [f"{kind} data"]]
    extra = ["Plate ID", "QC Warning"] if qc else ["Plate ID"]
    lines.append(["Panel"] + [panel] * (92 + len(extra)))
    lines.append(["Assay"] + names + extra)
    lines.append(["Uniprot ID"] + [f"P{10000 + number}" for number in range(92)] + [""] * len(extra))
    lines.append(["OlinkID"] + [f"OID{number:05d}" for number in range(501, 593)] + [""] * len(extra))
    lines.append([])
    for sample in SAMPLES:
        lines.append([sample] + [f"{values.uniform(0, 9):.5f}" for _ in names] + ["Plate1"] + (["Pass"] if qc else []))
    lines.append([])
    lines.append(["LOD"] + [f"{values.uniform(-1, 1):.5f}" for _ in names])
    lines.append(["Missing Data freq."] + ["0.00%" for _ in names])
    lines.append(["Normalization"] + ["Plate control" for _ in names])
    handle = io.StringIO()
    csv.writer(handle, lineterminator="\n").writerows(lines)
    return handle.getvalue()


def main():
    FOLDER.mkdir(parents=True, exist_ok=True)
    # --- read without loss ---
    write("plain.csv", text(rows()))
    write("carriage_return.csv", text(rows(), newline="\r"))
    write("semicolon_decimal_comma.csv", text(changed(lambda r: r.update(NPX=r["NPX"].replace(".", ","), LOD=r["LOD"].replace(".", ","))), ";"))
    write("tab_windows_line_ends.txt", b"\xef\xbb\xbf" + text(rows(), "\t", "\r\n").encode())
    write("panel_inflammation.csv", text(rows(assays=ASSAYS[:4])))
    write("panel_oncology.csv", text(rows(assays=ASSAYS[4:])))
    content = text(rows()).encode()
    stamp = (2025, 1, 1, 0, 0, 0)
    for name, digest in (("export.zip", sha256(content).hexdigest()), ("export_damaged.zip", "0" * 64)):
        with zipfile.ZipFile(FOLDER / name, "w", zipfile.ZIP_DEFLATED) as archive:
            archive.writestr(zipfile.ZipInfo("project_NPX.csv", stamp), content)
            archive.writestr(zipfile.ZipInfo("checksum_sha256.txt", stamp), f"{digest}  project_NPX.csv\n")
    # --- read with a log entry, a note or a warning ---
    def two_qc(row):
        row["SampleQC"] = "WARN" if row["SampleID"] == "0045" and row["Panel"] == "Oncology" else "PASS"
        row["DataAnalysisRefID"] = ""

    write("two_qc_columns.csv", text(changed(two_qc)))
    write("sample_type_plasma.csv", text(changed(lambda r: r.update(SampleType="plasma"))))
    write("mixed_normalisation.csv", text(changed(lambda r: r.update(Normalization="Intensity" if r["Panel"] == "Oncology" else "Plate control"))))
    write("no_qc_columns.csv", text(rows(SAMPLES), drop=("SampleType", "QC_Warning", "Assay_Warning")))
    write("incomplete_panel.csv", text([r for r in rows() if not (r["SampleID"] == "0078" and r["Panel"] == "Oncology")]))
    zeros_lost = changed(lambda r: r.update(SampleID=r["SampleID"].lstrip("0")))
    write("zeros_lost.csv", text(zeros_lost))
    write("wide_npx.csv", wide("NPX"))
    # --- refused ---
    write("wide_ct.csv", wide("Ct", qc=False))
    write("linear_values.csv", text(changed(lambda r: r.update(NPX=f"{2 ** (float(r['NPX']) + 5):.3f}"))))
    write("not_numbers.csv", text(changed(lambda r: r.update(NPX="> LOD") if r["SampleID"] == "0078" else None)))
    write("duplicated.csv", text(rows() + rows()[:3]))
    write("no_npx_column.csv", text(rows(), drop=("NPX",)))
    # --- sample tables and models ---
    ages = random.Random(3)
    with open(FOLDER / "samples.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["dataset", "sample_id", "subject_id", "timepoint", "reported_sex", "group", "age"])
        for index, sample in enumerate(SAMPLES):
            writer.writerow(["cases", sample, f"S{index // 2 + 1}", "V1" if index % 2 == 0 else "V2", "female" if index % 4 < 2 else "male", "case" if index < 6 else "control", ages.randint(30, 70)])
    model = """- name: {name}
  question: Do protein levels differ between cases and controls?
  trait: group
  trait_type: binary
  reference: control
  effect_label:
    up: higher in cases
    down: lower in cases
  covariates: [age, reported_sex]
  min_n: 6
{extra}"""
    write("models.yml", model.format(name="group_v1", extra="  subset:\n    column: timepoint\n    equals: V1\n") + model.format(name="group_all", extra="  random: [subject_id]\n"))
    write("models_repeated.yml", model.format(name="group_all", extra=""))
    write("models_wrong_column.yml", model.format(name="group_bmi", extra="  random: [subject_id]\n").replace("[age, reported_sex]", "[bmi]"))
    with open(FOLDER / "plain.csv.gz", "wb") as raw, gzip.GzipFile("", "wb", mtime=0, fileobj=raw) as handle:
        handle.write(content)


main()
