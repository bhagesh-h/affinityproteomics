#!/usr/bin/env python3
"""Bring one vendor export into the canonical long table.

Column names come from assets/column_synonyms.tsv, platform rules from
assets/platforms.yml. No row is removed. Every change is written to a log.
"""

import argparse
import json
import sys

import numpy as np
import pandas as pd
import yaml
from npx_common import (
    CANONICAL, MISSING, NUMERIC, InputError, column_key, examples, inspect_export, load_synonyms, read_long, read_table,
    run, write_parquet, write_tsv,
)  # fmt: skip

SAMPLE_TYPES = {"SAMPLE", "SAMPLE_CONTROL", "PLATE_CONTROL", "NEGATIVE_CONTROL"}
VALUE_COLUMNS = {"npx": "NPX", "quantified": "QUANT", "npq": "NPQ", "rfu": "RFU", "log2_intensity": "log2 intensity"}
QC_VALUES = {"pass": "PASS", "passed": "PASS", "warn": "WARN", "warning": "WARN", "flag": "WARN", "fail": "FAIL", "failed": "FAIL"}
ASSAY_TYPES = {"assay", "ext_ctrl", "inc_ctrl", "amp_ctrl", "det_ctrl", "hyb_ctrl", "other"}


class Log:
    """Changes made to the file. 'rule' links an entry to assets/check_rules.yml."""

    def __init__(self):
        self.rows = []

    def add(self, step, item, count, detail, rule=""):
        self.rows.append({"step": step, "item": item, "count": int(count), "detail": detail, "rule": rule})


def is_missing(series):
    return series.isna() | series.astype("str").str.strip().isin(MISSING)


def text(series):
    """Text without surrounding spaces, missing values as None."""
    clean = series.astype("str").str.strip()
    return clean.mask(is_missing(series), None).astype("object")


def number(series, name, file, log):
    """Numbers from text. Decimal commas are read, anything else that is no number stops the run."""
    if pd.api.types.is_numeric_dtype(series):
        return series.astype("float64")
    missing = is_missing(series)
    clean = series.astype("str").str.strip()
    comma = clean.str.fullmatch(r"[-+]?\d+,\d+([eE][-+]?\d+)?") & ~missing
    if comma.any():
        clean = clean.where(~comma, clean.str.replace(",", ".", regex=False))
        log.add("numbers", name, comma.sum(), "decimal comma read as decimal point")
    values = pd.to_numeric(clean.mask(missing, None), errors="coerce").astype("float64")
    bad = values.isna() & ~missing
    if bad.any():
        # 1.474.607 was 1.474607 before a spreadsheet program with another language opened the file
        grouped = clean[bad].str.fullmatch(r"[-+]?\d{1,3}([.,]\d{3}){2,}").any()
        hint = " A spreadsheet program has changed them, and the real values cannot be found again. Ask for the original export and do not save it with a spreadsheet program." if grouped else ""
        raise InputError(f"{file}: column '{name}' has {bad.sum()} values that are not numbers: {examples(series[bad], 3)}.{hint}")
    return values.where(np.isfinite(values))


def map_columns(frame, synonyms, file, log):
    """One column per canonical name. Two sources for one name are merged, the lower rank wins."""
    sources = {}
    unused = []
    for name in frame.columns:
        target = synonyms.get(column_key(name))
        if target:
            sources.setdefault(target[0], []).append((target[1], name))
        else:
            unused.append(name)
    if unused:
        log.add("columns", "not used", len(unused), "; ".join(unused))
    mapped = {}
    for target, candidates in sources.items():
        candidates.sort()
        first = candidates[0][1]
        merged = frame[first]
        for _, name in candidates[1:]:
            other = frame[name]
            here, there = is_missing(merged), is_missing(other)
            differ = ~here & ~there & (merged.astype("str").str.strip().str.lower() != other.astype("str").str.strip().str.lower())
            rule = "qc_columns_disagree" if differ.any() and target in ("sample_qc", "assay_qc") else ""
            log.add("columns", target, differ.sum(), f"'{first}' and '{name}' hold the same information; '{first}' is used, {int(differ.sum())} values differ", rule)
            merged = merged.where(~here, other)
        mapped[target] = merged
    required = {"sample_id": "SampleID", "feature_id": "assay ID (OlinkID, SeqId or AlamarTargetID)"}
    absent = [label for target, label in required.items() if target not in mapped]
    if absent:
        raise InputError(f"{file} has no column {' and no column '.join(absent)}. Export the project again in the long format.")
    return mapped


def qc_status(mapped, target, size, log):
    if target not in mapped:
        log.add("quality status", target, 1, "no such column in the file, status set to NOT_AVAILABLE", "qc_not_available")
        return pd.Series("NOT_AVAILABLE", index=range(size), dtype="object")
    raw = text(mapped[target])
    status = raw.str.lower().map(QC_VALUES)
    unknown = status.isna() & raw.notna()
    if unknown.any():
        log.add("quality status", target, unknown.sum(), f"unknown status kept as WARN: {examples(raw[unknown])}")
        status = status.mask(unknown, "WARN")
    return status.fillna("NOT_AVAILABLE").astype("object")


def sample_types(mapped, ids, platform, log):
    """From the file if possible, otherwise from the names of the controls."""
    given = text(mapped["sample_type"]) if "sample_type" in mapped else pd.Series(None, index=ids.index, dtype="object")
    types = given.str.upper().str.replace(r"[ .-]+", "_", regex=True).replace(platform.get("sample_types", {}))
    known = types.isin(SAMPLE_TYPES)
    if known.all():
        return types
    open_ids = ids[~known]
    guessed = pd.Series("SAMPLE", index=open_ids.index, dtype="object")
    for label, pattern in platform["sample_control_patterns"].items():
        guessed = guessed.mask(open_ids.str.contains(pattern, case=False, regex=True), label)
    other = given[~known].dropna().unique()
    if len(other):
        log.add("sample type", "sample_type", (~known).sum(), f"values that are not sample types ({examples(other)}) replaced")
    controls = guessed != "SAMPLE"
    if controls.any():
        log.add("sample type", "from name", open_ids[controls].nunique(), examples(open_ids[controls]), "sample_type_from_name")
    elif not known.any():
        log.add("sample type", "unknown", open_ids.nunique(), "no name looks like a control", "sample_type_unknown")
    return types.where(known, guessed)


def assay_types(mapped, assays, patterns):
    given = text(mapped["assay_type"]).str.lower() if "assay_type" in mapped else pd.Series(None, index=assays.index, dtype="object")
    guessed = pd.Series("assay", index=assays.index, dtype="object")
    for label, pattern in patterns.items():
        guessed = guessed.mask(assays.fillna("").str.contains(pattern, case=False, regex=True), label)
    return given.where(given.isin(ASSAY_TYPES), guessed)


def protein_ids(series, log):
    """Several proteins of one assay are separated by ';' in every file."""
    clean = text(series)
    unified = clean.str.replace(r"\s*[_,;|]\s*", ";", regex=True)
    changed = (unified != clean) & clean.notna()
    if changed.any():
        log.add("protein IDs", "uniprot", clean[changed].nunique(), "separator between several proteins changed to ';'")
    return unified


def values(mapped, declared, platform, file, log):
    """Values on the log2 scale, with checks for the wrong kind of numbers."""
    source = "quantified" if declared == "QUANT" else platform["value_column"]
    if source not in mapped:
        present = [label for column, label in VALUE_COLUMNS.items() if column in mapped]
        raise InputError(f"{file} has no {VALUE_COLUMNS[source]} values (found: {', '.join(present) or 'none'}). Correct 'product' or 'quant_type' in the samplesheet.")
    value = number(mapped[source], source, file, log)
    if not value.notna().any():
        raise InputError(f"{file} has no values at all in its {VALUE_COLUMNS[source]} column.")
    limit = platform["max_log2"]
    if declared != "QUANT" and platform["scale"] == "log2":
        large = value > limit
        if large.any() and large.mean() < 0.01:
            where = [f"{sample}, {assay}: {one:.10g}" for sample, assay, one in zip(mapped["sample_id"][large], mapped["feature_id"][large], value[large], strict=True)]
            raise InputError(
                f"{file}: {large.sum()} of {len(value)} values cannot be {platform['unit']}, because they are above {limit} ({examples(where, 3)}). "
                "The other values look right, so these have probably lost their decimal sign when somebody edited the file. Ask for the original export."
            )
        if large.any():
            raise InputError(
                f"{file}: the largest {platform['unit']} is {value.max():.6g}. {platform['unit']} is a log2 scale and stays below {limit}, "
                f"so these look like values on a linear scale. Use the {platform['unit']} column as exported by the vendor software."
            )
        return value, platform["unit"]
    positive = value > 0
    if (value.notna() & ~positive).any():
        log.add("scale", "value", (value.notna() & ~positive).sum(), "values of zero or below have no logarithm and are set to missing", "missing_values")
    log.add("scale", "value", positive.sum(), "values changed to log2")
    if declared != "QUANT":
        return np.log2(value.where(positive)), f"log2 {platform['unit']}"
    unit = text(mapped["unit"]).dropna().unique() if "unit" in mapped else []
    return np.log2(value.where(positive)), f"log2 {unit[0]}" if len(unit) == 1 else "log2 concentration"


def annotate(table, path, log):
    """Correct protein and assay names from a user table."""
    extra = read_table(path)
    names = {column_key(name): name for name in extra.columns}
    key = next((key for key in ("olinkid", "seqid", "alamartargetid") if key in names), None)
    if not key:
        raise InputError("The table of --panel_annotation needs a column with the assay IDs: 'OlinkID', 'SeqId' or 'AlamarTargetID'.")
    ids = extra[names[key]].str.strip()
    if ids.duplicated().any():
        raise InputError(f"--panel_annotation lists these assays more than once: {examples(ids[ids.duplicated()])}.")
    for key, target in (("uniprot", "uniprot"), ("assay", "assay")):
        if key not in names:
            continue
        new = table["feature_id"].map(dict(zip(ids, text(extra[names[key]]), strict=True)))
        changed = new.notna() & (new != table[target])
        log.add("panel annotation", target, table.loc[changed, "feature_id"].nunique(), "assays changed by --panel_annotation")
        table[target] = new.where(new.notna(), table[target])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="vendor export, or the long table made from a wide export")
    parser.add_argument("--inspect", required=True, help="result of npx_inspect.py for the original export")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--quant_type", choices=["NPX", "QUANT"], default="NPX")
    parser.add_argument("--platform", default="olink")
    parser.add_argument("--platforms", required=True)
    parser.add_argument("--synonyms", required=True)
    parser.add_argument("--panel_annotation")
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    with open(args.inspect, encoding="utf-8") as handle:
        info = json.load(handle)
    with open(args.platforms, encoding="utf-8") as handle:
        platform = yaml.safe_load(handle)[args.platform]
    file, log = info["file"], Log()

    for note in info["notes"]:
        log.add("file", "opened", 1, note)
    if info["layout"] == "wide":
        log.add("file", "layout", 1, "wide export changed to a long table with OlinkAnalyze")
        frame = read_long(args.input, inspect_export(args.input))
    elif info["layout"] == "peptides":
        made = inspect_export(args.input)
        log.add("file", "layout", 1, f"peptides of {info['software']} changed to one value for each protein with limpa")
        for note in filter(None, made["metadata"].get("notes", "").split("\n")):
            log.add("file", "peptides", 1, note)
        frame = read_long(args.input, made)
    else:
        frame = read_long(args.input, info)
    if info["line_ends"] not in (None, "LF", "CRLF", "none"):
        log.add("file", "line ends", 1, f"unusual line ends ({info['line_ends']}) read as normal lines")

    size = len(frame)
    mapped = map_columns(frame, load_synonyms(args.synonyms), file, log)
    table = pd.DataFrame(index=frame.index)
    table["sample_id"] = text(mapped["sample_id"])
    table["feature_id"] = text(mapped["feature_id"])
    for column in ("sample_id", "feature_id"):
        empty = table[column].isna()
        if empty.any():
            raise InputError(f"{file}: {empty.sum()} rows have no {'sample ID' if column == 'sample_id' else 'assay ID'} (first at data row {int(np.argmax(empty)) + 1}).")
    for column in ("plate_id", "well_id", "assay", "panel", "block", "panel_version", "data_analysis_ref_id", "normalization", "software_version"):
        table[column] = text(mapped[column]) if column in mapped else None
        table[column] = table[column].astype("object")
    table["uniprot"] = protein_ids(mapped["uniprot"], log) if "uniprot" in mapped else None
    table["value"], table["unit"] = values(mapped, args.quant_type, platform, file, log)
    for column in ("pc_npx", "ext_npx", "lod_imported"):
        table[column] = number(mapped[column], column, file, log) if column in mapped else np.nan
    if args.quant_type == "QUANT" or platform["scale"] == "linear":
        table["lod_imported"] = np.log2(table["lod_imported"].where(table["lod_imported"] > 0))
    table["count"] = number(mapped["count"], "count", file, log).round().astype("Int64") if "count" in mapped else pd.array([None] * size, dtype="Int64")
    table["sample_type"] = sample_types(mapped, table["sample_id"], platform, log)
    table["assay_type"] = assay_types(mapped, table["assay"], platform["assay_control_patterns"])
    table["sample_qc"] = qc_status(mapped, "sample_qc", size, log)
    table["assay_qc"] = qc_status(mapped, "assay_qc", size, log)
    if args.panel_annotation:
        annotate(table, args.panel_annotation, log)
    if table["uniprot"].isna().all():
        table["uniprot"] = table["assay"]
        log.add("protein IDs", "uniprot", table["feature_id"].nunique(), "no UniProt IDs in the file, the names of the assays are used", "no_protein_ids")
    steps = info["metadata"].get("ProcessSteps", "")
    if "anmlsmp" in steps.lower():
        log.add("file", "processing", 1, steps, "scaled_to_reference")

    table["dataset"], table["platform"] = args.dataset, args.platform
    table["source_file"], table["source_row"] = file, np.arange(1, size + 1)
    # Controls often share one ID over plates or wells, samples do not
    uid = table["dataset"] + "::" + table["sample_id"] + "::" + table["plate_id"].fillna("NA")
    control = table["sample_type"] != "SAMPLE"
    for place, label in (("well_id", "well"), ("run_index", "the column 'Index'")):
        if place not in mapped:
            continue
        wells = text(mapped[place]).fillna("NA")
        reused = control & (wells.groupby([uid, table["feature_id"]]).transform("nunique") > 1)
        if place == "run_index":
            # The numbers must be the same for all assays of a well. Otherwise one well would become several
            twice = wells[reused].groupby([uid[reused], table["feature_id"][reused]]).nunique().groupby(level=0).max()
            reused &= uid.isin(twice.index[twice == wells[reused].groupby(uid[reused]).nunique()])
        if reused.any():
            table["sample_uid"] = uid.where(~reused, uid + "::" + wells)
            log.add("sample ID", "controls", table.loc[reused, "sample_id"].nunique(), f"controls that share an ID on one plate are told apart by {label}")
            break
    else:
        table["sample_uid"] = uid

    missing = table["value"].isna()
    if missing.any():
        log.add("values", "missing", missing.sum(), "rows without a value", "missing_values")

    table = table[CANONICAL].sort_values(["sample_uid", "panel", "feature_id", "source_row"], kind="stable", ignore_index=True)
    assert len(table) == size, "rows were lost"
    for column in CANONICAL:
        if column not in NUMERIC + ["count", "source_row"]:
            table[column] = table[column].astype("str").where(table[column].notna(), None)
    write_parquet(table, f"{args.prefix}.parquet")

    changes = pd.DataFrame(log.rows, columns=["step", "item", "count", "detail", "rule"])
    changes.insert(0, "file", file)
    changes.insert(0, "dataset", args.dataset)
    write_tsv(changes, f"{args.prefix}_harmonise_log.tsv")
    print(f"{file}: {size} rows, {table['sample_id'].nunique()} sample IDs, {table['feature_id'].nunique()} assays", file=sys.stderr)


run(main)
