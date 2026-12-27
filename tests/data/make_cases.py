#!/usr/bin/env python3
"""Make the small files in tests/data/cases. One file for each difficulty that was
seen in public exports or that must be refused. All values are made up.

Usage: make_cases.py <output folder>
"""

import csv
import gzip
import io
import math
import random
import sys
import zipfile
from hashlib import sha256
from pathlib import Path
from statistics import NormalDist, fmean, median, pstdev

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


def adat(table):
    """The quality study as a SomaScan file: linear values, reagents in columns, with a mouse protein, a hybridisation control and buffer wells."""
    numbers = random.Random(23)
    assays = list({row["OlinkID"]: (row["UniProt"], row["Assay"]) for row in table}.items())
    reagents = [(f"{10000 + index}-{1 + index % 9}", *entry, "Human", "Protein") for index, (_, entry) in enumerate(assays)]
    reagents += [("4000-1", "P00000", "MOUSE1", "Mouse", "Protein"), ("2171-12", "", "", "Human", "Hybridization Control Elution")]
    kinds = {"SAMPLE": "Sample", "SAMPLE_CONTROL": "QC", "PLATE_CONTROL": "Calibrator"}
    found = {(row["SampleID"], row["OlinkID"]): float(row["NPX"]) for row in table}
    wells = {row["SampleID"]: (row["PlateID"], kinds[row["SampleType"]]) for row in table}
    wells |= {f"Buffer {number}": (f"Plate{1 + number // 4}", "Buffer") for number in range(1, 7)}
    names = ["PlateId", "PlatePosition", "SampleId", "SampleType", "SampleMatrix", "RowCheck"]
    lines = [["!Checksum", "0" * 40], ["^HEADER"], ["!AssayVersion", "v4.1"], ["StudyMatrix", "EDTA Plasma"]]
    lines += [["!ProcessSteps", "Raw RFU, Hyb Normalization, medNormInt (SampleId), plateScale, Calibration, anmlQC, qcCheck, anmlSMP"]]
    lines += [["^COL_DATA"], ["!Name", "SeqId", "UniProt", "EntrezGeneSymbol", "Organism", "Type", "ColCheck"], ["^ROW_DATA"], ["!Name", *names], ["^TABLE_BEGIN"]]
    for index, name in enumerate(["SeqId", "UniProt", "EntrezGeneSymbol", "Organism", "Type"]):
        lines.append([""] * len(names) + [name] + [reagent[index] for reagent in reagents])
    lines.append([""] * len(names) + ["ColCheck"] + ["FLAG" if reagent[2] == "FST" else "PASS" for reagent in reagents])
    lines.append(names + [""] * (1 + len(reagents)))
    for position, (sample, (plate, kind)) in enumerate(wells.items()):
        well = f"{'ABCDEFGH'[position % 8]}{1 + position // 8 % 12}"
        row = [plate, well, {"QC": "200170", "Calibrator": "200169", "Buffer": ""}.get(kind, sample) or f"NB{position}", kind, "Serum" if kind == "Sample" else "", "FLAG" if sample == "0611" else "PASS", ""]
        for oid, _ in assays:
            row.append(f"{2 ** (8 + found[sample, oid]) if kind != 'Buffer' else 60 + numbers.gauss(0, 5):.1f}")
        lines.append([*row, f"{numbers.uniform(50, 90):.1f}", f"{numbers.uniform(900, 990):.1f}"])
    return "\n".join("\t".join(line) for line in lines) + "\n"


def nulisa(table):
    """The quality study as a NULISA export: long, with other names of columns and controls, and without UniProt IDs."""
    kinds = {"SAMPLE": "Sample", "SAMPLE_CONTROL": "SC", "PLATE_CONTROL": "IPC"}
    order = list(dict.fromkeys(row["OlinkID"] for row in table))
    return [
        {
            "Panel": "Inflammation Panel 250 (V2)", "PanelLotNumber": "L1", "PlateID": row["PlateID"], "SampleName": row["SampleID"], "SampleType": kinds[row["SampleType"]],
            "Target": row["Assay"], "AlamarTargetID": f"t{10001 + order.index(row['OlinkID'])}", "LOD": f"{float(row['LOD']) + 9:.4f}", "UnnormalizedCount": str(round(2 ** (float(row["NPX"]) + 6))),
            "NPQ": f"{float(row['NPX']) + 9:.4f}", "Sample_QC_Status": "WARN" if row["SampleID"] == "0611" else "PASS",
        }
        for row in table
    ]  # fmt: skip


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
    # --- limit of detection ---
    controls = negative_controls()
    write("negative_controls.csv", text(controls))
    write("few_negative_controls.csv", text([row for row in controls if row["SampleID"] not in ("NC10", "NC11", "NC12")]))
    # Layout of the fixed LOD file of the vendor, with made-up limits. CRP is missing
    write("fixed_lod.csv", "OlinkID;DataAnalysisRefID;LODNPX;LODCount;LODMethod;Panel;Version\nOID40001;D10001;0.9;800;lod_npx;Explore_HT;6.0.0\nOID40002;D10001;-2;150;lod_count;Explore_HT;6.0.0\n")
    # --- refused ---
    write("wide_ct.csv", wide("Ct", qc=False))
    write("linear_values.csv", text(changed(lambda r: r.update(NPX=f"{2 ** (float(r['NPX']) + 5):.3f}"))))
    write("not_numbers.csv", text(changed(lambda r: r.update(NPX="> LOD") if r["SampleID"] == "0078" else None)))
    write("duplicated.csv", text(rows() + rows()[:3]))
    write("no_npx_column.csv", text(rows(), drop=("NPX",)))
    # --- quality control ---
    table, people = quality_study()
    with open(FOLDER / "quality.csv.gz", "wb") as raw, gzip.GzipFile("", "wb", mtime=0, fileobj=raw) as handle:
        handle.write(text(table).encode())
    write("quality_samples.csv", "\n".join(",".join(row) for row in people) + "\n")
    # The same study as absolute concentrations: 2 to the power of the NPX. Internal controls have no concentration
    amounts = [row | {"Quantified_value": "NA" if row["NPX"] == "NA" else f"{2 ** float(row['NPX']):.10g}", "Unit": "pg/mL", "LOD": f"{2 ** float(row['LOD']):.10g}"} for row in table if row["AssayType"] == "assay"]
    with open(FOLDER / "concentrations.csv.gz", "wb") as raw, gzip.GzipFile("", "wb", mtime=0, fileobj=raw) as handle:
        handle.write(text(amounts).encode())
    write("samplesheet_concentrations.csv", "dataset,npx_file,product,matrix,quant_type\nquality,concentrations.csv.gz,explore384,serum,QUANT\n")
    # The same study on other platforms, without the sample that has no values on one block
    complete = [row for row in table if row["AssayType"] == "assay" and row["SampleID"] != "0607"]
    for name, table_text in (("somascan.adat.gz", adat(complete)), ("nulisa.csv.gz", text(nulisa(complete)))):
        with open(FOLDER / name, "wb") as raw, gzip.GzipFile("", "wb", mtime=0, fileobj=raw) as handle:
            handle.write(table_text.encode())
    proteins = {row["OlinkID"]: row["UniProt"] for row in complete}
    write("nulisa_proteins.csv", "AlamarTargetID,UniProt\n" + "".join(f"t{10001 + index},{uniprot}\n" for index, uniprot in enumerate(proteins.values())))
    both = [people[0]] + [[name, *row[1:]] for name in ("quality", "other") for row in people[1:]]
    write("platform_samples.csv", "\n".join(",".join(row) for row in both) + "\n")
    write("samplesheet_platforms.csv", "dataset,npx_file,product,matrix\nquality,somascan.adat.gz,somascan7k,serum\nother,nulisa.csv.gz,nulisa,serum\n")
    write("samplesheet_quality.csv", "dataset,npx_file,product,matrix\nquality,quality.csv.gz,explore384,serum\n")
    # --- bridging ---
    second, both = second_batch(table, people)
    with open(FOLDER / "quality2.csv.gz", "wb") as raw, gzip.GzipFile("", "wb", mtime=0, fileobj=raw) as handle:
        handle.write(text(second).encode())
    write("bridge_samples.csv", "\n".join(",".join(row) for row in both) + "\n")
    # Two products that are connected with the tables of OlinkAnalyze
    products, people = two_products()
    for name, rows_of_product in products.items():
        with open(FOLDER / f"product_{name}.csv.gz", "wb") as raw, gzip.GzipFile("", "wb", mtime=0, fileobj=raw) as handle:
            handle.write(text(rows_of_product).encode())
    write("products_samples.csv", "\n".join(",".join(row) for row in people) + "\n")
    write("samplesheet_products.csv", "dataset,npx_file,product,matrix\nolder,product_older.csv.gz,explore3072,serum\nnewest,product_newest.csv.gz,explore_ht,serum\n")
    # Independent study for the artificial one: assays 0 to 59 except 5. Number 3 is lower instead of higher, number 7 hardly differs
    other = random.Random(5)
    lines = [("group_v1", f"Q{40000 + assay}", (-0.7 if assay == 3 else 0.1 if assay == 7 else 0.8 * (assay < 20) - 0.6 * (20 <= assay < 30)) + other.gauss(0, 0.05), 0.15) for assay in range(60) if assay != 5]
    write("replication.csv", "model,uniprot,effect,se\n" + "".join(f"{model},{uniprot},{effect:.3f},{se}\n" for model, uniprot, effect, se in lines))
    names = ["P00915", "P00918", "P04040", "P07288", "P32119", "P51460", "Q10000", "Q10001", "Q10002", "Q10003", "Q10005", "Q10006"]
    write("replication_sex.csv", "model,uniprot,effect,se\n" + "".join(f"sex_all,{uniprot},{other.gauss(0, 0.3):.3f},0.2\n" for uniprot in names))

    # Published scores: one that fits, and one table with mistakes
    head = "score,platform,product,assay,coefficient,mean,sd,intercept,predicts,source,licence\n"
    write("score_models.csv", head + "small_score,olink,explore384,KLK3,1.5,,,0,other,artificial,MIT\nsmall_score,olink,explore384,INSL3,-0.5,,,0,other,artificial,MIT\n")
    wrong = ["nameless,olink,,,1,,,,,artificial,MIT", "twice,olink,,KLK3,1,,,,,artificial,MIT", "twice,olink,,KLK3,2,,,,,artificial,MIT", "changing,olink,,KLK3,1,,,,,artificial,MIT", "changing,olink,,FST,1,,,,,other,MIT"]
    write("score_models_wrong.csv", head + "\n".join(wrong) + "\n")
    # Made-up diseases: number 1 is like the artificial study, number 2 is the opposite, the others are chance. Protein 0 changes in all of them, protein 1 only in number 1
    disease = random.Random(97)
    lines = []
    for number in range(1, 7):
        for assay in range(100):
            planted = {1: 1, 2: -1}.get(number, 0) * (0.8 * (assay < 20) - 0.6 * (20 <= assay < 30))
            fdr = 0.001 if assay == 0 or (number == 1 and assay < 30) or (number == 2 and 2 <= assay < 30) else 0.6
            lines.append(f"disease {number},Q{40000 + assay},{planted + disease.gauss(0, 0.1):.3f},{fdr}\n")
    write("disease_profiles.csv", "profile,uniprot,effect,fdr\n" + "".join(lines))
    write("binding.tsv", "protein_1\tprotein_2\tsignal\treceptor\tblocks_receptor\tscore\nGENE0\tGENE1\tGENE1\tGENE0\tno\t900\nGENE0\tGENE20\tGENE0\tGENE20\tyes\t800\nGENE0\tGENE100\t\t\t\t750\nGENE100\tGENE101\t\t\t\t950\n")
    data, people = effect_study()
    data.to_parquet(FOLDER / "study.parquet", index=False, compression="zstd")
    people.to_csv(FOLDER / "study_samples.tsv", sep="\t", index=False, lineterminator="\n")
    omics(data, people)
    activity(data, people)
    joint_rna(people)
    # Mediation: higher age raises protein 30, and protein 30 raises the outcome. Age itself does nothing to the outcome
    later = random.Random(83)
    protein = data[data["assay"] == "GENE30"].set_index("sample_id")["value"]
    pressure = [round(120 + 8 * (protein[sample] - protein.mean()) + later.gauss(0, 3), 1) for sample in people["sample_id"]]
    # Two clinics that are not spread evenly over the plates
    plates = data.drop_duplicates("sample_id").set_index("sample_id")["plate_id"]
    turn = people.groupby(people["sample_id"].map(plates)).cumcount()
    clinic = ["north" if place % 10 < {"Plate1": 8, "Plate2": 5, "Plate3": 2}[plates[sample]] else "south" for sample, place in zip(people["sample_id"], turn, strict=True)]
    # A red blood cell score that follows the proteins that rise and fall together
    together = data[data["assay"].isin([f"GENE{number}" for number in range(40, 70)])].groupby("sample_id")["value"].mean()
    noise = random.Random(97)
    people[["dataset", "sample_id"]].assign(status="PASS", red_cell_score=[round(together[sample] - together.mean() + noise.gauss(0, 0.3), 3) for sample in people["sample_id"]]).to_csv(FOLDER / "study_red_cells.tsv", sep="\t", index=False, lineterminator="\n")
    # One assay was measured well in one dataset and not in the other
    write("study_assay_qc.tsv", "dataset\tfeature_id\tstatus\tfindings\tintra_cv\tinter_cv\tused\nstudy\tOID40000\tPASS\t\t5\t8\tyes\nother\tOID40000\tFLAG\thigh_intra_cv; low_detectability\t31\t\tyes\nstudy\tOID40001\tPASS\t\t\t\tyes\n")
    # Patients were collected in other tubes and stored longer. The number of thaw cycles does not differ, and the time to the freezer is known for the controls only
    case = people["group"] == "case"
    handled = random.Random(89)
    people.assign(
        tube_type=["citrate" if one else "EDTA" for one in case],
        storage_time=[round(handled.uniform(2, 6) + 1.5 * one, 1) for one in case],
        time_to_freezer=["" if one else handled.randrange(1, 9) for one in case],
        freeze_thaw=[handled.randrange(1, 4) for _ in case],
    ).to_csv(FOLDER / "study_handling.tsv", sep="\t", index=False, lineterminator="\n")
    people.assign(pressure=pressure, high=[int(value > 120) for value in pressure], clinic=clinic).to_csv(FOLDER / "study_outcome.tsv", sep="\t", index=False, lineterminator="\n")
    # A common cause that was measured: "pace" changes protein 31 and the outcome. Protein 30 is really on the way from age to the outcome, protein 31 is not
    cause = random.Random(101)
    other_protein = data[data["assay"] == "GENE31"].set_index("sample_id")["value"]
    pace = [other_protein[sample] - 0.04 * (age - 55) + cause.gauss(0, 0.1) for sample, age in zip(people["sample_id"], people["age"].astype("float"), strict=True)]
    level = fmean(pace)
    outcome = [round(120 + 8 * (protein[sample] - protein.mean()) + 8 * (one - level) + cause.gauss(0, 2), 1) for sample, one in zip(people["sample_id"], pace, strict=True)]
    people.assign(pace=[round(one - level, 3) for one in pace], pressure=outcome).to_csv(FOLDER / "study_common_cause.tsv", sep="\t", index=False, lineterminator="\n")
    write("samplesheet_bridge.csv", "dataset,npx_file,product,matrix\nquality,quality.csv.gz,explore384,serum\nquality2,quality2.csv.gz,explore384,serum\n")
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
    # Questions that the samples cannot answer, for --check_only
    write("models_not_possible.yml", "".join(f"""- name: {name}
  question: {question}
  trait: {trait}
  trait_type: binary
  reference: {reference}
  covariates: [{covariates}]
  random: [subject_id]
  effect_label:
    up: higher
    down: lower
""" for name, question, trait, reference, covariates in [
        ("sex", "Do proteins differ between women and men?", "reported_sex", "female", "'@batch'"),
        ("batches", "Do proteins differ between the two batches?", "dataset", "quality", "'@batch'"),
    ]))
    write("models_wrong_column.yml", model.format(name="group_bmi", extra="  mediation:\n    outcome: age\n    outcome_type: continuous\n    order: exploratory\n    common_causes:\n      protein_outcome: [statins]\n").replace("[age, reported_sex]", "[bmi]"))
    with open(FOLDER / "plain.csv.gz", "wb") as raw, gzip.GzipFile("", "wb", mtime=0, fileobj=raw) as handle:
        handle.write(content)


def negative_controls():
    """HT-like export with 12 negative controls, 3 plate controls, 10 samples and no LOD column.

    IL6 is close to its negative controls, so the samples are below the LOD. TNF has few
    counts in the controls, so its LOD comes from counts. CRP is detected in every sample.
    """
    numbers, table = random.Random(23), []
    names = [(f"{number:04d}", "SAMPLE") for number in range(501, 511)] + [(f"NC{number}", "NEGATIVE_CONTROL") for number in range(1, 13)]
    names += [(f"PC{number}", "PLATE_CONTROL") for number in range(1, 4)]
    ext = {name: numbers.randint(9000, 11000) for name, _ in names}
    for oid, uniprot, assay, blank, signal in (("OID40001", "P05231", "IL6", 400, 1.1), ("OID40002", "P01375", "TNF", 20, 6), ("OID40003", "P02741", "CRP", 300, 40)):
        counts = {name: round(blank * numbers.uniform(0.85, 1.15) * (1 if kind == "NEGATIVE_CONTROL" else signal)) for name, kind in names}
        plate = median(math.log2(counts[name] / ext[name]) for name, kind in names if kind == "PLATE_CONTROL")
        for index, (name, kind) in enumerate(names):
            count = counts[name]
            ratio = math.log2(count / ext[name])
            npx = f"{ratio - plate:.5f}"
            table.append({
                "SampleID": name, "SampleType": kind, "WellID": f"{'ABCDEFGH'[index % 8]}{index // 8 + 1}", "PlateID": "Plate1", "DataAnalysisRefID": "D10001",
                "OlinkID": oid, "UniProt": uniprot, "Assay": assay, "AssayType": "assay", "Panel": "Explore_HT", "Block": "1", "Count": count, "ExtNPX": f"{ratio:.5f}",
                "NPX": npx, "Normalization": "Plate control", "PCNormalizedNPX": npx, "AssayQC": "PASS", "SampleQC": "PASS",
            })  # fmt: skip
    # The internal control that the counts of a sample are compared with
    for row in [row for row in table if row["OlinkID"] == "OID40001"]:
        table.append(row | {"OlinkID": "OID49999", "UniProt": "EXT1", "Assay": "Extension control 1", "AssayType": "ext_ctrl", "Count": ext[row["SampleID"]], "ExtNPX": "0", "NPX": "0", "PCNormalizedNPX": "0"})
    return table


def quality_study():
    """Study with planted problems for the quality control: 20 people with 2 visits on 2 plates.

    Returns the export and the sample table. The problems:
      0607  block 2 failed the quality control of the vendor, no values
      0611  much wider distribution than the other samples
      0616  incubation control of block 1 is 0.8 NPX too high
      0619  red cell proteins 3 NPX higher (haemolysis)
      0624, 0631  swapped tubes: the values belong to the other person
      0605  reported_sex is wrong for both visits of the person (0605, 0606)
      0640  excluded by hand in the sample table
      0609, 0610  the same visit measured twice (replicate_group)
      FST   vendor warning on plate 2 only
      LIF   below the LOD in every sample, CSF2 in some
    """
    numbers = random.Random(41)
    people = [f"P{number:02d}" for number in range(1, 21)]
    male = {person: index % 2 == 0 for index, person in enumerate(people)}
    samples = {f"{601 + 2 * index + visit:04d}": (person, visit) for index, person in enumerate(people) for visit in (0, 1)}
    plain = "FST LIF CSF2 IL6 IL6 TNF CRP EGF VEGFA CXCL8 CCL2 CCL3 CCL4 IL10 IL18 KITLG HGF TGFA CD40 CD5 MMP1 MMP3 MMP7 REN ACE2 SELE PLAUR SPP1 FGF21 FGF23 GDF15 NTproBNP".split()
    sex, red = {"KLK3": 4, "INSL3": 3, "PZP": -3, "LEP": -2}, ["CA1", "CA2", "CAT", "PRDX2"]
    known = {"KLK3": "P07288", "INSL3": "P51460", "CA1": "P00915", "CA2": "P00918", "CAT": "P04040", "PRDX2": "P32119"}
    assays = [(f"OID3{index:04d}", known.get(name, f"Q{10000 + (3 if name == 'IL6' else index)}"), name, str(1 + index % 2)) for index, name in enumerate([*plain, *sex, *red])]
    level = {oid: numbers.uniform(1, 6) for oid, *_ in assays}
    spread = {oid: numbers.uniform(0.5, 1) for oid, *_ in assays}
    own = {(person, uniprot): numbers.gauss(0, 1) for person in people for uniprot in sorted({assay[1] for assay in assays})}
    source = {name: name for name in samples} | {"0624": "0631", "0631": "0624"}
    wells = [(name, "SAMPLE", f"Plate{1 + index // 20}") for index, name in enumerate(samples)]
    wells += [(f"SAMPLE_CONTROL_{plate}_{number}", "SAMPLE_CONTROL", f"Plate{plate}") for plate in (1, 2) for number in (1, 2, 3)]
    wells += [(f"PLATE_CONTROL_{plate}_{number}", "PLATE_CONTROL", f"Plate{plate}") for plate in (1, 2) for number in (1, 2)]
    table = []
    for oid, uniprot, name, block in [*assays, *((f"OID39{kind}{block}", f"{label[:3].upper()}{block}", f"{label} control {block}", block) for kind, label in ((90, "Incubation"), (91, "Extension"), (92, "Amplification")) for block in "12")]:
        kind = {"INC": "inc_ctrl", "EXT": "ext_ctrl", "AMP": "amp_ctrl"}.get(uniprot[:3], "assay")
        for sample, sample_type, plate in wells:
            noise = numbers.gauss(0, 0.1)
            if kind != "assay":
                value = 0 if kind == "ext_ctrl" else noise / 2 + (0.8 if sample == "0616" and kind == "inc_ctrl" and block == "1" else 0)
            elif sample_type != "SAMPLE":
                value = level[oid] + noise
            else:
                person, _ = samples[source[sample]]
                effect = spread[oid] * own[person, uniprot] + numbers.gauss(0, 0.25)
                effect += (sex[name] / 2 * (1 if male[person] else -1)) if name in sex else 0
                effect += 3 if name in red and sample == "0619" else 0
                value = level[oid] + noise + effect * (4 if sample == "0611" else 1)
            failed = sample == "0607" and block == "2"
            lod = level.get(oid, -5) + {"LIF": 9, "CSF2": 0}.get(name, -9)
            table.append({
                "SampleID": sample, "SampleType": sample_type, "WellID": "", "PlateID": plate, "OlinkID": oid, "UniProt": uniprot, "Assay": name, "AssayType": kind,
                "Panel": "Inflammation", "Block": block, "Panel_Lot_Nr": "B1", "NPX": "NA" if failed else f"{value:.4f}", "LOD": f"{lod:.4f}", "Normalization": "Plate control",
                "SampleQC": "FAIL" if failed else "PASS", "AssayQC": "WARN" if name == "FST" and plate == "Plate2" else "PASS",
            })  # fmt: skip
    rows = [["dataset", "sample_id", "subject_id", "timepoint", "reported_sex", "group", "replicate_group", "exclude", "exclude_reason"]]
    for name, (person, visit) in samples.items():
        reported = male[person] != (person == "P03")
        out = name == "0640"
        rows.append(["quality", name, person, "V1" if person == "P05" else f"V{visit + 1}", "male" if reported else "female", "case" if int(person[1:]) <= 10 else "control", "R1" if person == "P05" else "", str(out).lower(), "consent withdrawn" if out else ""])
    return table, rows


def second_batch(table, samples):
    """Second batch of the quality study: 12 samples of the first batch again, and 14 other people. Every assay is shifted.

    Returns the export and the sample table of both batches.
    """
    numbers = random.Random(43)
    values = [row for row in table if row["PlateID"] == "Plate1" and row["SampleType"] == "SAMPLE" or row["SampleID"].startswith("SAMPLE_CONTROL_1")]
    shift = {row["OlinkID"]: numbers.gauss(0, 0.6) for row in table}
    head, *rows = samples
    # First visits without planted problems
    again = {name: f"08{number:02d}" for number, name in enumerate(["0601", "0603", "0605", "0609", "0613", "0615", "0617", "0621", "0625", "0627", "0629", "0633"], 1)}
    others = {f"{number:04d}": f"09{number - 600:02d}" for number in range(601, 615)}
    batch, people = [], []
    for row in [*values, *(row for row in table if row["PlateID"] == "Plate2" and row["SampleID"] in again)]:
        for source, new in ((again, 0.1), (others, 0.7)):
            name = source.get(row["SampleID"], row["SampleID"] if source is again and row["SampleType"] != "SAMPLE" else None)
            if name is None:
                continue
            value = "" if row["NPX"] == "NA" else float(row["NPX"]) + shift[row["OlinkID"]] + numbers.gauss(0, new if row["AssayType"] == "assay" else 0.05)
            batch.append({**row, "SampleID": name, "PlateID": "Plate3", "NPX": "NA" if value == "" else f"{value:.4f}", "LOD": f"{float(row['LOD']) + shift[row['OlinkID']]:.4f}"})
    known = {row[1]: row for row in rows}
    for name, new in again.items():
        people.append(["quality2", new, *known[name][2:]])
    for number, new in enumerate(others.values(), 21):
        people.append(["quality2", new, f"P{number}", "V1", "male" if number % 2 else "female", "case" if number % 4 < 2 else "control", "", "false", ""])
    return batch, [head, *rows, *people]


def two_products():
    """The same samples on Explore 3072 and Explore HT: 40 people on both, 20 others on each. Made-up values, real Olink IDs.

    Returns both exports and the sample table. What is planted:
      every assay   its own difference between the products
      ATF4          the two products do not measure the same
      TNF, CXCL8    on four panels of Explore 3072. The panel with the ID of BEST fits best to Explore HT
    """
    numbers = random.Random(61)
    single = "OID40770 OID20117 P08319 ADH4,OID40835 OID31162 P18848 ATF4,OID40981 OID30796 O76039 CDKL5,OID40986 OID20052 P17676 CEBPB,OID41012 OID20054 O96017 CHEK2,OID41032 OID20118 P09496 CLTA,OID41054 OID20055 P34998 CRHR1,OID41077 OID30420 Q8N907 DAND5,OID41129 OID20059 Q9NRD8 DUOX2,OID41142 OID30421 P24530 EDNRB,OID41215 OID20791 P53539 FOSB,OID41296 OID20051 P61978 HNRNPK"
    several = "OID43204 OID20074 P01375 TNF,OID43204 OID20473 P01375 TNF,OID43204 OID20848 P01375 TNF,OID43204 OID21237 P01375 TNF,OID43586 OID20153 P10145 CXCL8,OID43586 OID20631 P10145 CXCL8,OID43586 OID20997 P10145 CXCL8,OID43586 OID21430 P10145 CXCL8"
    best = {"OID20848", "OID20153"}
    assays = [entry.split() for entry in f"{single},{several}".split(",")]
    panel = {"OID20": "Cardiometabolic", "OID21": "Oncology", "OID30": "Cardiometabolic_II", "OID31": "Neurology_II"}
    tables, people = {"older": [], "newest": []}, [["dataset", "sample_id", "subject_id", "timepoint"]]
    own = {(person, gene): numbers.gauss(0, 1) for person in range(80) for *_, gene in assays}
    for dataset, group in (("older", range(60)), ("newest", [*range(40), *range(60, 80)])):
        new = dataset == "newest"
        wells = [(f"{'N' if new else 'E'}{person:03d}", person) for person in group] + [(f"SAMPLE_CONTROL_{number}", None) for number in (1, 2, 3)]
        people += [[dataset, sample, f"P{person:03d}", "V1"] for sample, person in wells if person is not None]
        seen = set()
        for ht, older, uniprot, gene in assays:
            name = ht if new else older
            if name in seen:
                continue
            seen.add(name)
            level = numbers.uniform(1, 5)
            noise = 0.15 if new or gene not in ("TNF", "CXCL8") or older in best else 0.8
            for sample, person in wells:
                value = level + (numbers.gauss(0, 1) if gene == "ATF4" and new and person is not None else own.get((person, gene), 0)) + numbers.gauss(0, noise)
                tables[dataset].append({
                    "SampleID": sample, "SampleType": "SAMPLE" if person is not None else "SAMPLE_CONTROL", "WellID": "", "PlateID": f"{dataset}_1", "OlinkID": name, "UniProt": uniprot, "Assay": gene, "AssayType": "assay",
                    "Panel": "Explore_HT" if new else panel[older[:5]], "Block": "1", "Panel_Lot_Nr": "B1", "NPX": f"{value:.4f}", "LOD": f"{level - 9:.4f}", "Normalization": "Plate control",
                    "SampleQC": "PASS", "AssayQC": "PASS",
                })  # fmt: skip
    return tables, people


def effect_study():
    """Study for the statistics, after the quality control: 260 proteins, 90 people, 40 of them with a second visit, 3 plates.

    Returns the values and the sample table. What is planted, by the number of the assay:
      0 to 19    0.8 NPX higher in cases
      20 to 29   0.6 NPX lower in cases
      30 to 39   0.04 NPX more for each year of age
      40 to 69   rise and fall together, not related to any trait
      70 to 74   0.5 NPX more for each stage
      75         higher values shorten the time to the event
      76         higher in cases, but four of five values are below the LOD
      77         looks different only because of one extreme sample
    """
    import pandas as pd

    numbers = random.Random(47)
    people = [f"S{number:03d}" for number in range(1, 91)]
    about, rows, samples = {}, [], []
    for index, person in enumerate(people):
        about[person] = {"group": "case" if index % 2 else "control", "stage": str(numbers.randrange(3)), "age": numbers.randrange(35, 75), "sex": numbers.choice(["female", "male"]), "together": numbers.gauss(0, 1)}
    wells = [(f"{index + 1:03d}", person, "V1") for index, person in enumerate(people)] + [(f"{index + 101:03d}", person, "V2") for index, person in enumerate(people[:40])]
    own = {(person, assay): numbers.gauss(0, 0.6) for person in people for assay in range(260)}
    for index, (sample, person, visit) in enumerate(wells):
        one = about[person]
        case, plate = one["group"] == "case", f"Plate{1 + (index // 2) % 3}"
        for assay in range(260):
            value = 4 + assay % 7 + own[person, assay] + numbers.gauss(0, 0.3)
            value += 0.8 * case * (assay < 20 or assay == 76) - 0.6 * case * (20 <= assay < 30) + 0.04 * (one["age"] - 55) * (30 <= assay < 40) + one["together"] * (40 <= assay < 70) + 0.5 * int(one["stage"]) * (70 <= assay < 75)
            value += 14 * (assay == 77 and sample == "002")
            lod = 4 + assay % 7 + (1.2 if assay == 76 else -4)
            rows.append(("study", sample, f"study|{sample}", "SAMPLE", plate, f"OID4{assay:04d}", f"Q{40000 + assay}", f"GENE{assay}", "assay", "Explore", str(1 + assay % 4), round(value, 3), round(lod, 3), value < lod))
        if visit == "V1":
            one["time"] = numbers.expovariate(0.15 * 2 ** (1.5 * own[person, 75]))
        samples.append({"dataset": "study", "sample_id": sample, "subject_id": person, "timepoint": visit, "group": one["group"], "stage": one["stage"], "age": one["age"], "reported_sex": one["sex"], "months": round(min(one["time"], 12) + 0.01, 2), "died": int(one["time"] < 12)})
    data = pd.DataFrame(rows, columns=["dataset", "sample_id", "sample_uid", "sample_type", "plate_id", "feature_id", "uniprot", "assay", "assay_type", "panel", "block", "value", "lod", "below_lod"])
    data = data.assign(platform="olink", unit="NPX", use=True, excluded_by=pd.Series(pd.NA, index=data.index, dtype="str"), plate_shift=0.0)
    return data, pd.DataFrame(samples)



def omics(data, people):
    """RNA and metabolites of the first visits of the study, one column for each sample.

    Planted: the RNA of the genes 40 to 59 follows the protein. The metabolites 1 to 15 follow the same pattern as the
    proteins 40 to 69. RNA of the genes 200 to 229 is unrelated. Two people are swapped in the RNA.
    """
    numbers = random.Random(97)
    first = people[people["timepoint"] == "V1"]
    values = data.pivot(index="assay", columns="sample_id", values="value")[first["sample_id"]]
    pattern = values.loc[[f"GENE{index}" for index in range(40, 70)]]
    pattern = (pattern.sub(pattern.mean(axis=1), axis=0)).mean()
    names = list(first["sample_id"])
    columns = names[:]
    columns[4], columns[9] = columns[9], columns[4]
    rna = [["gene", *columns]]
    for index in [*range(40, 60), *range(200, 230), *range(1000, 1040)]:
        gene = f"GENE{index}"
        related = index < 60
        base = values.loc[gene] - values.loc[gene].mean() if index < 260 else None
        rna.append([gene, *(f"{2 ** (6 + (float(base[sample]) if related else 0) + numbers.gauss(0, 0.4)):.2f}" for sample in first["sample_id"])])
    metabolites = [["metabolite", *names]]
    for index in range(1, 61):
        metabolites.append([f"M{index}", *(f"{8 + (0.8 * float(pattern[sample]) if index <= 15 else 0) + numbers.gauss(0, 0.6):.3f}" for sample in first["sample_id"])])
    for name, table in (("omics_rna.tsv.gz", rna), ("omics_metabolites.tsv.gz", metabolites)):
        (FOLDER / name).write_bytes(gzip.compress("".join("\t".join(row) + "\n" for row in table).encode(), mtime=0))
    write("omics.csv", "name,type,matrix,is_log_scale,sample_column\nblood_rna,rna,omics_rna.tsv.gz,false,sample_id\nplasma_metabolites,metabolite,omics_metabolites.tsv.gz,true,sample_id\n")


def activity(data, people):
    """RNA of the first visits, and published responses for it. All names are made up.

    Planted: the cells respond to the cytokines C100 to C105 as much as there is in plasma. The responses to C106 to C111 have
    nothing to do with the plasma. The factor F1 is more active in the cases, F2 to F5 are not. Each factor has genes of its own,
    because a factor that shares genes with F1 would change as well.
    """
    numbers = random.Random(101)
    first = people[people["timepoint"] == "V1"]
    names = list(first["sample_id"])
    values = data.pivot(index="assay", columns="sample_id", values="value")[names]
    genes = [f"R{index}" for index in range(1, 401)]
    signatures = [["type", "signature", "protein", "gene", "weight"]]
    level, weight = {}, {}
    for index in range(100, 112):
        name = f"C{index}"
        own = values.loc[f"GENE{index}"]
        level[name] = [float((own[sample] - own.mean()) / own.std()) + numbers.gauss(0, 0.5) if index < 106 else numbers.gauss(0, 1) for sample in names]
        weight[name] = {gene: round(numbers.gauss(0, 1), 3) for gene in genes[:300]}
        signatures += [["cytokines", name, f"GENE{index}", gene, value] for gene, value in weight[name].items()]
    for index in range(1, 6):
        name = f"F{index}"
        chance = [numbers.gauss(0, 1) for _ in names]
        # Without the difference that the groups have by chance
        mean = {group: sum(one for one, own in zip(chance, first["group"], strict=True) if own == group) / list(first["group"]).count(group) for group in ("case", "control")}
        level[name] = [one - mean[group] + (1.5 if index == 1 and group == "case" else 0) for one, group in zip(chance, first["group"], strict=True)]
        weight[name] = {gene: 1 if numbers.random() < 0.8 else -1 for gene in genes[280 + 20 * index : 300 + 20 * index]}
        signatures += [["transcription_factors", name, "", gene, value] for gene, value in weight[name].items()]
    for index in range(1, 4):
        signatures += [["pathways", f"P{index}", "", gene, round(numbers.gauss(0, 2), 3)] for gene in numbers.sample(genes, 60)]
    # A signature whose genes are not in the RNA
    signatures += [["transcription_factors", "F6", "", f"X{index}", 1] for index in range(20)]
    rna = [["gene", *names]]
    for gene in genes:
        rna.append([gene, *(f"{7 + sum(0.35 * level[name][at] * weight[name].get(gene, 0) for name in level) + numbers.gauss(0, 0.7):.2f}" for at in range(len(names)))])
    for name, table in (("activity_rna.tsv.gz", rna), ("activity_signatures.tsv.gz", signatures)):
        (FOLDER / name).write_bytes(gzip.compress("".join("\t".join(map(str, row)) + "\n" for row in table).encode(), mtime=0))


def joint_rna(people):
    """RNA of the first visits for the genes of the study and 200 others, to compare the results of proteins and RNA.

    Planted: genes 0 to 14 are higher in the cases like their proteins, genes 20 to 28 are higher although the proteins are
    lower, and genes 1000 to 1019 are higher and have no protein.
    """
    numbers = random.Random(103)
    first = people[people["timepoint"] == "V1"]
    rows = [["gene", *first["sample_id"]]]
    for index in [*range(260), *range(1000, 1200)]:
        effect = 0.6 if index < 15 or 20 <= index < 29 or 1000 <= index < 1020 else 0
        rows.append([f"GENE{index}", *(f"{7 + effect * (group == 'case') + numbers.gauss(0, 0.6):.2f}" for group in first["group"])])
    (FOLDER / "joint_rna.tsv.gz").write_bytes(gzip.compress("".join("\t".join(row) + "\n" for row in rows).encode(), mtime=0))
    sets = {"BOTH_UP": range(15), "OPPOSITE": range(20, 29), "RNA_ONLY": [*range(100, 108), *range(1000, 1020)], "PROTEINS_ONLY": range(15, 20), "NO_CHANGE": range(120, 140), "NO_PROTEIN": range(1100, 1120)}
    write("gene_sets_genes.gmt", "".join("\t".join([name, "artificial", *(f"GENE{index}" for index in members)]) + "\n" for name, members in sets.items()))


def genetics():
    """Summary statistics of one protein study and one outcome study, with what is planted for each protein.

    Neighbouring variants are related: 0.9 between two neighbours, less with the distance. The z values of a region
    follow from the variant that acts, plus noise with the same relation. So no genotypes are needed.
    """
    numbers = random.Random(61)
    proteins, outcomes = [], []
    head = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency", "beta", "standard_error", "p_value"]

    def noise(count):
        values = [numbers.gauss(0, 1)]
        while len(values) < count:
            values.append(0.9 * values[-1] + math.sqrt(1 - 0.81) * numbers.gauss(0, 1))
        return values

    def region(uniprot, name, chromosome, place, acts, strength, out_acts, out_strength, cis="yes", epitope="no", count=80):
        first, second = noise(count), noise(count)
        for index in range(count):
            effect, other = numbers.choice(["AG", "CT", "AC", "GT", "GA", "TC"])
            frequency = round(numbers.uniform(0.15, 0.85), 3)
            position = place + index * 2000
            row = []
            for people, z in ((10000, first[index] + strength * 0.9 ** abs(index - acts)), (50000, second[index] + out_strength * 0.9 ** abs(index - out_acts))):
                error = 1 / math.sqrt(2 * frequency * (1 - frequency) * people)
                row.append((z * error, error, math.erfc(abs(z) / math.sqrt(2))))
            (beta, error, p), (out_beta, out_error, out_p) = row
            proteins.append([uniprot, name, f"rs{chromosome}{position}", chromosome, position, effect, other, frequency, f"{beta:.6f}", f"{error:.6f}", f"{p:.3e}", cis, epitope if index == acts else "no"])
            # Every third variant is given for the other allele, as in real files
            if index % 3 == 0:
                effect, other, frequency, out_beta = other, effect, round(1 - frequency, 3), -out_beta
            outcomes.append([f"chr{chromosome}", position, effect, other, frequency, f"{out_beta:.6f}", f"{out_error:.6f}", f"{out_p:.3e}"])

    region("Q60001", "SHARED", 1, 1000000, 40, 20, 40, 9)
    region("Q60002", "NEIGHBOUR", 2, 1000000, 30, 20, 42, 15)
    region("Q60003", "NOTHING", 3, 1000000, 40, 20, 40, 0)
    region("Q60004", "TOO_WEAK", 4, 1000000, 40, 3, 40, 9)
    region("Q60005", "REVERSED", 5, 1000000, 40, 8, 40, 30)
    region("Q60006", "BINDING", 6, 1000000, 40, 20, 40, 9, epitope="yes")
    for chromosome in (7, 8, 9, 10):
        region("Q60007", "FOUR_REGIONS", chromosome, 1000000, 40, 15, 40, 8, cis="no", count=60)
    sheets = (("genetics_proteins.tsv.gz", ["uniprot", "protein", "rsid", *head, "cis", "epitope"], proteins), ("genetics_outcome.tsv.gz", head, outcomes))
    for name, columns, rows in sheets:
        text = "".join("\t".join(map(str, row)) + "\n" for row in [columns, *rows])
        (FOLDER / name).write_bytes(gzip.compress(text.encode(), mtime=0))
    write("genetic_studies.csv", "role,name,file,type,n,case_fraction,build,ancestry,people,model,source\nprotein,plasma,genetics_proteins.tsv.gz,quantitative,10000,,GRCh38,EUR,separate,,made up\noutcome,disease,genetics_outcome.tsv.gz,binary,50000,0.3,GRCh38,EUR,separate,sex_all,made up\n")
    head = "role,name,file,type,n,case_fraction,build,ancestry,people,model,source\n"
    mine = "protein,mine,own,quantitative,,,GRCh38,EUR,,,this study\n"
    write(
        "genetic_studies_own.csv",
        head + mine + "protein,plasma,genetics_proteins.tsv.gz,quantitative,10000,,GRCh38,EUR,separate,,made up\noutcome,disease,genetics_outcome.tsv.gz,binary,50000,0.3,GRCh38,EUR,separate,sex_all,made up\n"
        # A linkage reference with other variants, and another ancestry whose reference fits
        "linkage,other_variants,genotypes_linkage.vcf.gz,,,,GRCh38,EUR,,,made up\n"
        "protein,plasma_second,linkage_proteins.tsv.gz,quantitative,10000,,GRCh38,EAS,,,made up\noutcome,second_disease,linkage_outcome.tsv.gz,quantitative,50000,,GRCh38,EAS,separate,,made up\nlinkage,similar_people,genotypes_linkage.vcf.gz,,,,GRCh38,EAS,,,made up\n",
    )
    write("genetic_studies_wrong.csv", head + mine.replace("GRCh38", "GRCh37") + "outcome,also_mine,own,quantitative,,,GRCh38,EUR,separate,,this study\noutcome,disease,genetics_outcome.tsv.gz,binary,,0.3,GRCh38,EUR,separate,,made up\n")

def genetics_linkage():
    """The same kind of studies, but the relation between the variants comes from made-up genotypes, which are given too.

    Without them, one shared variant is hard to see next to a second variant that only acts on the outcome.
    The second file of genotypes has people from another population, so it must be refused.
    """
    numbers = random.Random(107)
    count, sizes = 70, {"genotypes_linkage": 220, "genotypes_other_people": 130}
    normal = NormalDist()
    rows = {name: [] for name in sizes}
    proteins, outcomes = [], []
    planted = {
        # variant: strength, for the protein and for the outcome
        "TWO_VARIANTS": ({15: 20, 55: 14}, {15: 10, 55: 7}),
        "OWN_VARIANT": ({20: 20}, {20: 8, 58: 12}),
        "NEIGHBOUR": ({30: 20}, {35: 14}),
        "NOTHING": ({30: 20, 60: 12}, {}),
    }
    for chromosome, (name, (acts, out_acts)) in enumerate(planted.items(), start=1):
        frequency = [round(numbers.uniform(0.2, 0.8), 3) for _ in range(count)]
        alleles = [numbers.choice(["AG", "CT", "AC", "GT", "GA", "TC"]) for _ in range(count)]
        people = {}
        for file, size in sizes.items():
            # Each half of a genotype is a chain of related values, cut at the frequency of the allele
            shift = 0 if file == "genotypes_linkage" else 0.9
            cut = [normal.inv_cdf(one) + numbers.gauss(0, shift) for one in frequency]
            halves = []
            for _ in range(2 * size):
                chain = [numbers.gauss(0, 1)]
                while len(chain) < count:
                    chain.append(0.9 * chain[-1] + math.sqrt(1 - 0.81) * numbers.gauss(0, 1))
                halves.append([int(one < limit) for one, limit in zip(chain, cut, strict=True)])
            people[file] = [[halves[2 * i][at] + halves[2 * i + 1][at] for i in range(size)] for at in range(count)]
            for at in range(count):
                calls = "\t".join(f"{halves[2 * i][at]}|{halves[2 * i + 1][at]}" for i in range(size))
                rows[file].append(f"{chromosome}\t{1000000 + at * 3000}\t.\t{alleles[at][1]}\t{alleles[at][0]}\t.\t.\t.\tGT\t{calls}")
        size = sizes["genotypes_linkage"]
        real = [sum(one) / (2 * size) for one in people["genotypes_linkage"]]
        scaled = []
        for one in people["genotypes_linkage"]:
            mean, spread = fmean(one), pstdev(one)
            scaled.append([(value - mean) / spread / math.sqrt(size) for value in one])

        def strengths(planted_here):
            # What acts, seen through the relation between the variants, plus chance with the same relation
            hidden = [sum(z * scaled[at][i] for at, z in planted_here.items()) + numbers.gauss(0, 1) for i in range(size)]
            return [sum(a * b for a, b in zip(one, hidden, strict=True)) for one in scaled]

        first, second = strengths(acts), strengths(out_acts)
        for at in range(count):
            position, (effect, other) = 1000000 + at * 3000, alleles[at]
            for table, z, n, turned, start in ((proteins, first[at], 10000, at % 4 == 0, [f"Q6010{chromosome}", name, f"rs{chromosome}{position}"]), (outcomes, second[at], 50000, at % 3 == 0, [])):
                error = 1 / math.sqrt(2 * real[at] * (1 - real[at]) * n)
                values = [other, effect, f"{1 - real[at]:.4f}", f"{-z * error:.6f}"] if turned else [effect, other, f"{real[at]:.4f}", f"{z * error:.6f}"]
                table.append([*start, chromosome, position, *values, f"{error:.6f}", f"{math.erfc(abs(z) / math.sqrt(2)):.3e}", *(["yes", "no"] if start else [])])
    head = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency", "beta", "standard_error", "p_value"]
    files = {"linkage_proteins.tsv.gz": [["uniprot", "protein", "rsid", *head, "cis", "epitope"], *proteins], "linkage_outcome.tsv.gz": [head, *outcomes]}
    texts = {name: "".join("\t".join(map(str, row)) + "\n" for row in table) for name, table in files.items()}
    for file, size in sizes.items():
        contigs = "".join(f"##contig=<ID={number}>\n" for number in range(1, len(planted) + 1))
        names = "\t".join(f"P{index:03d}" for index in range(size))
        texts[f"{file}.vcf.gz"] = f'##fileformat=VCFv4.2\n{contigs}##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{names}\n' + "\n".join(rows[file]) + "\n"
    for name, text in texts.items():
        (FOLDER / name).write_bytes(gzip.compress(text.encode(), mtime=0))
    head = "role,name,file,type,n,case_fraction,build,ancestry,people,model,source\n"
    write("genetic_studies_linkage.csv", head + "protein,plasma,linkage_proteins.tsv.gz,quantitative,10000,,GRCh38,EUR,,,made up\noutcome,disease,linkage_outcome.tsv.gz,quantitative,50000,,GRCh38,EUR,separate,sex_all,made up\nlinkage,similar_people,genotypes_linkage.vcf.gz,,,,GRCh38,EUR,,,made up\n")
    write("genetic_studies_linkage_wrong.csv", head + "protein,plasma,linkage_proteins.tsv.gz,quantitative,10000,,GRCh38,EUR,,,made up\noutcome,disease,linkage_outcome.tsv.gz,,50000,,GRCh38,EUR,separate,,made up\nlinkage,one,genotypes_linkage.vcf.gz,,,,GRCh38,AFR,,,made up\nlinkage,two,genetics_outcome.tsv.gz,,,,GRCh38,AFR,,,made up\nlinkage,three,own,,,,GRCh38,EUR,,,this study\n")


def genotypes():
    """Made-up genotypes of the 90 people of the study: 1,500 variants on 3 chromosomes, not of real people.

    The genotypes are made from the protein values, because the values of the study already exist. What is planted:
      proteins 100 to 124   a variant 20,000 bases from the start of the gene
      protein 130           a variant on another chromosome
      G011 and G012         their genotypes are swapped
    genotypes.bgen has the same genotypes. It was made with PLINK 2, and not by this script:
      plink2 --vcf genotypes.vcf.gz --export bgen-1.2 bits=8 ref-first --out genotypes
    An outcome study of 50,000 other people has the same variants. Those of proteins 100 and 111 also change the outcome.
    """
    draw = random.Random(83)
    data, samples = effect_study()
    first = samples[samples["timepoint"] == "V1"].set_index("sample_id")["subject_id"]
    values = data[data["sample_id"].isin(first.index)].assign(person=lambda table: table["sample_id"].map(first)).pivot(index="person", columns="uniprot", values="value")
    people = list(values.index)
    place = {f"Q{40000 + number}": (1 + number % 3, 2_000_000 + 80_000 * (number // 3)) for number in range(260)}
    write("gene_positions.csv", "uniprot,chromosome,start,end\n" + "".join(f"{name},{one},{start},{start + 9000}\n" for name, (one, start) in place.items()))
    planted = {(one, start - 20_000): name for name, (one, start) in place.items() if 40100 <= int(name[1:]) <= 40124}
    planted[2, 9_010_000] = "Q40130"
    outcome, noise = [], random.Random(107)
    lines = ["##fileformat=VCFv4.2", *(f"##contig=<ID={one}>" for one in (1, 2, 3)), '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    lines.append("\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *(f"G{person[1:]}" for person in people)]))
    for one in (1, 2, 3):
        for position in sorted({1_990_000 + 20_000 * number for number in range(500)} | {spot for chromosome, spot in planted if chromosome == one}):
            protein = planted.get((one, position))
            if protein:
                own = values[protein]
                score = {person: 0.85 * (own[person] - own.mean()) / own.std() + draw.gauss(0, 0.5) for person in people}
                order = sorted(people, key=score.get)
                copies = {person: 0 if rank < 24 else 1 if rank < 68 else 2 for rank, person in enumerate(order)}
                copies["S011"], copies["S012"] = copies["S012"], copies["S011"]
            else:
                share = draw.uniform(0.15, 0.5)
                copies = {person: (draw.random() < share) + (draw.random() < share) for person in people}
            frequency = sum(copies.values()) / 2 / len(people)
            error = 1 / math.sqrt(2 * frequency * (1 - frequency) * 50000)
            z = noise.gauss(0, 1) + (10 if protein in ("Q40100", "Q40111") else 0)
            outcome.append([one, position, "G", "A", f"{frequency:.4f}", f"{z * error:.6f}", f"{error:.6f}", f"{math.erfc(abs(z) / math.sqrt(2)):.3e}"])
            lines.append("\t".join([str(one), str(position), ".", "A", "G", ".", "PASS", ".", "GT", *(("0/0", "0/1", "1/1")[copies[person]] for person in people)]))
    (FOLDER / "genotypes.vcf.gz").write_bytes(gzip.compress(("\n".join(lines) + "\n").encode(), mtime=0))
    head = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency", "beta", "standard_error", "p_value"]
    (FOLDER / "own_outcome.tsv.gz").write_bytes(gzip.compress("".join("\t".join(map(str, row)) + "\n" for row in [head, *outcome]).encode(), mtime=0))
    # A published study: 20 proteins with the same effect (every second one for the other allele), one turned, one with another
    # variant nearby, one without a clear variant, one without an effect here, and one variant that was not genotyped
    published = [["uniprot", *head]]

    def reported(number, position, beta, p, other_allele=False):
        chromosome = place[f"Q{number}"][0] if number != 40130 else 2
        published.append([f"Q{number}", f"chr{chromosome}", position, *(["A", "G", 0.4, -beta] if other_allele else ["G", "A", 0.6, beta]), 0.02, p])

    before = {number: place[f"Q{number}"][1] - 20_000 for number in range(40100, 40260)}
    for number in range(40100, 40120):
        reported(number, before[number], 0.8, 1e-40, other_allele=number % 2 == 1)
        # Another variant of the same region, which is weaker
        reported(number, before[number] + 110_000, 0.1, 1e-9)
    reported(40120, before[40120], -0.8, 1e-40)
    reported(40122, before[40122], 0.02, 0.3)
    reported(40123, before[40123] + 110_000, 0.8, 1e-40)
    reported(40130, 9_010_000, 0.8, 1e-40)
    reported(40200, before[40200] + 10_000, 0.8, 1e-40)
    reported(40201, before[40201] + 7, 0.8, 1e-40)
    write("published_pqtl.csv", "".join(",".join(map(str, row)) + "\n" for row in published))
    write("study_features.tsv", "feature_id\tuniprot\tassay\n" + "".join(f"OID4{number:04d}\tQ{40000 + number}\tGENE{number}\n" for number in range(260)))
    write("genotype_samples.csv", "genotype_id,subject_id\n" + "".join(f"G{person[1:]},{person}\n" for person in people))
    one, start = place["Q40100"]
    write("variant_consequences.csv", f"chromosome,position,ref,alt,gene,consequence\n{one},{start - 20_000},A,G,GENE100,missense_variant\n{one},{start - 20_000},A,G,OTHER,missense_variant\n")


def mass_spectrometry():
    """DIA-NN report and quantms table of one artificial study: 24 people, 80 proteins, 1 to 6 peptides for each.

    A peptide is seen with a chance that falls with its intensity, as in real data. What is planted, by the number of the protein:
      0 to 7     1.5 higher in cases (log2)
      8          a group of two proteins that cannot be told apart
      79         a contaminant
    One peptide of protein 9 is a wrong identification with a high q value.
    """
    numbers = random.Random(29)
    people = [(f"run_{index + 1:02d}", "case" if index % 2 else "control", numbers.randrange(35, 75), "female" if index % 4 < 2 else "male") for index in range(24)]
    report, msstats = [], []
    amounts = {(run, protein): numbers.gauss(0, 0.4) + 1.5 * (group == "case") * (protein < 8) for run, group, _, _ in people for protein in range(80)}
    for protein in range(80):
        name = "P70008;P70108" if protein == 8 else "Cont_P79" if protein == 79 else f"P7{protein:04d}"[:6]
        level = numbers.uniform(17, 27)
        for peptide in range(1 + protein % 6):
            own = level + numbers.gauss(0, 1)
            sequence, charge = f"PEPTIDE{chr(65 + protein // 26)}{chr(65 + protein % 26)}{'AGLVK'[:1 + peptide % 5]}{'S' * (peptide // 5)}R", 2 + peptide % 2
            for run, _, _, _ in people:
                value = own + amounts[run, protein] + numbers.gauss(0, 0.2)
                if numbers.random() > 1 / (1 + math.exp(-0.9 * (value - 19))):
                    continue
                q = 0.03 if protein == 9 and peptide == 0 else 0.001
                report.append([run, f"{sequence}{charge}", name, f"MS{protein}", f"{2**value:.2f}", q, q, q, 0.001])
                msstats.append([";".join(f"sp|{one}|NAME_HUMAN" for one in name.split(";")) if protein != 79 else name, sequence, charge, "NA", 0, "L", "all", run, run, f"{2**value:.2f}"])
    for name, separator, head, rows in (
        ("diann_report.tsv", "\t", ["Run", "Precursor.Id", "Protein.Group", "Genes", "Precursor.Normalised", "Q.Value", "Global.Q.Value", "Lib.Q.Value", "PG.Q.Value"], report),
        ("quantms_msstats.csv", ",", ["ProteinName", "PeptideSequence", "PrecursorCharge", "FragmentIon", "ProductCharge", "IsotopeLabelType", "Condition", "BioReplicate", "Run", "Intensity"], msstats),
    ):
        write(name, "".join(separator.join(map(str, row)) + "\n" for row in [head, *rows]))
    head, *lines = (FOLDER / "diann_report.tsv").read_text().splitlines()
    write("diann_few_runs.tsv", "\n".join([head, *(line for line in lines if line[:6] in ("run_01", "run_02"))]) + "\n")
    # The same peptides as a matrix. Peptides with a high q value are left out, as DIA-NN does it
    runs = [run for run, *_ in people]
    matrix = {}
    for run, precursor, name, gene, value, q, *_ in report:
        if q <= 0.01:
            matrix.setdefault((name, gene, precursor), {})[run] = value
    head = ["Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description", "Proteotypic", "Stripped.Sequence", "Modified.Sequence", "Precursor.Charge", "Precursor.Id", *(f"D:\\data\\{run}.raw" for run in reversed(runs))]
    # No line may end with an empty cell, because editors remove it. A 0 in the last run means the same
    rows = [[name, name, name, gene, "", 1, precursor[:-1], precursor[:-1], precursor[-1], precursor, *(seen.get(run, 0 if run == runs[0] else "") for run in reversed(runs))] for (name, gene, precursor), seen in matrix.items()]
    write("diann_pr_matrix.tsv", "".join("\t".join(map(str, row)) + "\n" for row in [head, *rows]))
    write("samplesheet_massspec.csv", "dataset,npx_file,product,matrix\nspectra,diann_report.tsv,massspec,plasma_edta\npeptides,diann_pr_matrix.tsv,massspec,plasma_edta\n")
    write("massspec_samples.csv", "dataset,sample_id,subject_id,group,age,reported_sex\n" + "".join(f"{dataset},{run},S{run[4:]},{group},{age},{sex}\n" for dataset in ("spectra", "peptides") for run, group, age, sex in people))
    write("models_massspec.yml", """- name: group
  question: Do protein levels differ between cases and controls?
  trait: group
  trait_type: binary
  reference: control
  effect_label:
    up: higher in cases
    down: lower in cases
  covariates: [age, reported_sex]
""")


genetics()
genetics_linkage()
mass_spectrometry()
genotypes()
main()
