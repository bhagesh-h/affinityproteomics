#!/usr/bin/env python3
"""Join the files of one dataset and check them against each other, the samplesheet
and the sample table.

Rules, their severity and the advice for the reader are in assets/check_rules.yml.
Problems are collected and reported together, nothing is removed or corrected.
Phenotype values are never printed.
"""

import argparse
import json
import re
import sys

import pandas as pd
import yaml
from npx_common import InputError, column_key, examples, read_table, run, to_json, write_parquet, write_tsv


class Report:
    def __init__(self, dataset, rules):
        self.dataset, self.rules, self.rows = dataset, rules, []

    def add(self, rule, count, shown):
        text = self.rules[rule]
        self.rows.append({
            "dataset": self.dataset, "rule": rule, "severity": text["severity"], "count": int(count), "unit": text["unit"],
            "examples": shown, "meaning": text["meaning"], "what_to_do": text["what_to_do"],
        })  # fmt: skip

    def table(self):
        order = {"error": 0, "warning": 1, "note": 2}
        columns = ["dataset", "rule", "severity", "count", "unit", "examples", "meaning", "what_to_do"]
        rows = sorted(self.rows, key=lambda row: (order[row["severity"]], list(self.rules).index(row["rule"])))
        return pd.DataFrame(rows, columns=columns)


def possible_products(panels, metadata, products):
    """Products that fit the panel names, and the product named in the file."""
    fits = set()
    for product, rule in products.items():
        for option in rule["panels"]:
            hits = [panel for panel in panels if re.search(option["pattern"], panel, re.I)]
            if len(hits) == len(panels) and option["min"] <= len(hits) <= option.get("max", len(hits)):
                fits.add(product)
    named = {product for product, rule in products.items() for name in rule["metadata"] if column_key(name) == column_key(metadata or "")}
    return named & fits or named or fits


def check_files(data, inspected, meta, platform, matrices, report):
    """Rules that need only the files and the samplesheet."""
    keys = ["sample_uid", "feature_id"]
    double = data.duplicated(keys, keep=False)
    if double.any():
        report.add("duplicate_measurement", data.duplicated(keys).sum(), examples(data.loc[double, "sample_id"]))
    assays = data.drop_duplicates("feature_id")
    invalid = ~assays["feature_id"].str.fullmatch(platform["feature_id_pattern"].strip("^$"))
    if invalid.any():
        report.add("invalid_feature_id", invalid.sum(), examples(assays.loc[invalid, "feature_id"]))

    panels = sorted(data["panel"].dropna().unique())
    named = next((info["metadata"].get("Product") for info in inspected if info["metadata"].get("Product")), None)
    products = possible_products(panels, named, platform["products"])
    if not products:
        report.add("product_not_recognised", len(panels), examples(panels))
    elif meta["product"] not in products:
        report.add("product_differs", len(panels), f"samplesheet: {meta['product']}; file: {' or '.join(sorted(products))}; panels: {examples(panels)}")
    for info in inspected:
        material = (info["metadata"].get("SampleMatrix") or "").strip().lower()
        if material in matrices and meta["matrix"] not in matrices[material]:
            report.add("matrix_differs", 1, f"{info['file']}: '{info['metadata']['SampleMatrix']}'; samplesheet: '{meta['matrix']}'")

    kinds = sorted(data["normalization"].dropna().unique())
    if len(kinds) > 1:
        sizes = data["normalization"].value_counts()
        report.add("mixed_normalisation", len(kinds), "; ".join(f"{kind}: {sizes[kind]} rows" for kind in kinds))
    if data[["panel_version", "data_analysis_ref_id"]].isna().all(axis=None):
        report.add("panel_version_not_available", len(panels), examples(panels))
    versions = data.dropna(subset=["panel_version"]).groupby("panel")["panel_version"].nunique()
    if (versions > 1).any():
        report.add("several_panel_versions", int(versions[versions > 1].sum()), examples(versions[versions > 1].index))

    measured = data[data["assay_type"] == "assay"]
    empty = measured.groupby("feature_id")["value"].count()
    if (empty == 0).any():
        report.add("assays_without_values", (empty == 0).sum(), examples(empty.index[empty == 0]))
    proteins = measured.drop_duplicates("feature_id").dropna(subset=["uniprot"])
    several = proteins["uniprot"].str.contains(";")
    if several.any():
        report.add("several_proteins_per_assay", several.sum(), examples(proteins.loc[several, "assay"].fillna(proteins["feature_id"])))
    repeated = proteins.groupby("uniprot")["feature_id"].nunique()
    if (repeated > 1).any():
        names = proteins.drop_duplicates("uniprot").set_index("uniprot")["assay"]
        report.add("proteins_with_several_assays", (repeated > 1).sum(), examples(names[repeated.index[repeated > 1]].dropna()))
    if platform["products"].get(meta["product"], {}).get("negative_control_lod"):
        controls = data.loc[data["sample_type"] == "NEGATIVE_CONTROL", "sample_uid"].nunique()
        if controls < platform["min_negative_controls"]:
            report.add("few_negative_controls", controls, f"{controls} found, {platform['min_negative_controls']} needed")
    marked = data["sample_qc"].isin(["WARN", "FAIL"]) | data["assay_qc"].isin(["WARN", "FAIL"])
    if marked.any():
        parts = [f"{kind} {status}: {int((data[column] == status).sum())}" for kind, column in (("sample", "sample_qc"), ("assay", "assay_qc")) for status in ("WARN", "FAIL")]
        report.add("vendor_qc_warnings", marked.sum(), "; ".join(parts))


def completeness(data, report):
    """Assays with a value per sample and panel. Controls are not expected on every panel."""
    data = data[(data["sample_type"] == "SAMPLE") & (data["assay_type"] == "assay")].assign(panel=lambda d: d["panel"].fillna("not given"))
    expected = data.groupby("panel")["feature_id"].nunique()
    grid = pd.MultiIndex.from_product([sorted(data["sample_id"].unique()), expected.index], names=["sample_id", "panel"])
    found = data[data["value"].notna()].groupby(["sample_id", "panel"])["feature_id"].nunique().reindex(grid, fill_value=0)
    table = found.rename("assays_measured").reset_index()
    table["assays_expected"] = table["panel"].map(expected)
    table["status"] = "complete"
    table.loc[table["assays_measured"] < table["assays_expected"], "status"] = "partial"
    table.loc[table["assays_measured"] == 0, "status"] = "missing"
    incomplete = table.loc[table["status"] != "complete", "sample_id"].unique()
    if len(incomplete):
        report.add("incomplete_panels", len(incomplete), examples(incomplete))
    return table


def trimmed(ids):
    """IDs without surrounding spaces and leading zeros."""
    return ids.str.strip().str.replace(r"^0+(?=.)", "", regex=True)


def match_samples(data, path, dataset, relaxed, report):
    """Link the samples of the NPX files to the sample table."""
    npx = pd.Series(sorted(data.loc[data["sample_type"] == "SAMPLE", "sample_id"].unique()), dtype="object")
    controls = set(data.loc[data["sample_type"] != "SAMPLE", "sample_id"])
    samples = read_table(path)
    samples = samples[samples["dataset"].str.strip() == dataset].drop(columns="dataset")
    known = set(samples["sample_id"])
    link = {name: (name, "exact") for name in npx if name in known}

    # Only unambiguous pairs count: one NPX sample and one table row with the same trimmed ID
    left = npx[~npx.isin(known)]
    right = samples.loc[~samples["sample_id"].isin(set(npx) | controls), "sample_id"]
    left_keys, right_keys = trimmed(left.astype("str")), trimmed(right.astype("str"))
    unique_right = {key: name for key, name in zip(right_keys, right, strict=True) if (right_keys == key).sum() == 1}
    pairs = {name: unique_right[key] for key, name in zip(left_keys, left, strict=True) if key in unique_right and (left_keys == key).sum() == 1}
    if pairs:
        shown = examples(f"'{name}' and '{other}'" for name, other in pairs.items())
        report.add("ids_matched_after_trimming" if relaxed else "ids_match_only_after_trimming", len(pairs), shown)
        if relaxed:
            link.update({name: (other, "after trimming") for name, other in pairs.items()})
    elif samples.empty:
        report.add("dataset_not_in_table", len(npx), "no rows for this dataset")
    elif not link:
        report.add("no_shared_samples", len(npx), f"NPX file: {examples(npx, 3)}; sample table: {examples(samples['sample_id'], 3)}")
    used = {other for other, _ in link.values()}
    if link or pairs:
        unlisted = npx[~npx.isin(set(link) | set(pairs))]
        if len(unlisted):
            report.add("samples_not_in_table", len(unlisted), examples(unlisted))
        unused = samples.loc[~samples["sample_id"].isin(used | set(pairs.values()) | controls), "sample_id"]
        if len(unused):
            report.add("table_rows_without_data", len(unused), examples(unused))

    matched = pd.DataFrame({
        "dataset": dataset, "sample_id": npx,
        "sample_id_table": [link.get(name, ("", ""))[0] for name in npx],
        "match": [link.get(name, ("", "not in table"))[1] for name in npx],
    })  # fmt: skip
    return matched.merge(samples.rename(columns={"sample_id": "sample_id_table"}), on="sample_id_table", how="left")


def multiqc(prefix, dataset, data, table, problems):
    """Two tables for the MultiQC report."""
    sizes = {
        "Samples": data.loc[data["sample_type"] == "SAMPLE", "sample_id"].nunique(),
        "Controls": data.loc[data["sample_type"] != "SAMPLE", "sample_uid"].nunique(),
        "Assays": data.loc[data["assay_type"] == "assay", "feature_id"].nunique(),
        "Panels": data["panel"].nunique(),
        "Plates": data["plate_id"].nunique(),
        "Complete samples": int(table.assign(ok=table["status"] == "complete").groupby("sample_id")["ok"].all().sum()),
        "Errors": int((problems["severity"] == "error").sum()),
        "Warnings": int((problems["severity"] == "warning").sum()),
    }
    # Whole numbers
    header = ["# id: 'npx_overview'", "# section_name: 'Datasets'",
              "# description: 'Content of each dataset after reading. Complete samples have a value for every assay of every panel.'",
              "# plot_type: 'table'", "# pconfig:", "#     id: 'npx_overview_table'", "#     title: 'Datasets'", "#     col1_header: 'Dataset'", "#     no_violin: true", "#     format: '{:,.0f}'"]  # fmt: skip
    with open(f"{prefix}_overview_mqc.tsv", "w", encoding="utf-8") as handle:
        handle.write("\n".join(header) + "\nDataset\t" + "\t".join(sizes) + f"\n{dataset}\t" + "\t".join(map(str, sizes.values())) + "\n")
    header = ["# id: 'npx_checks'", "# section_name: 'Input checks'",
              "# description: 'Findings of the input checks, most important first. Errors stop the analysis, warnings and notes do not. Nothing was removed or corrected.'",
              "# plot_type: 'table'", "# pconfig:", "#     id: 'npx_checks_table'", "#     title: 'Input checks'", "#     col1_header: 'Finding'",
              "#     no_violin: true", "#     sort_rows: false"]  # fmt: skip
    with open(f"{prefix}_checks_mqc.tsv", "w", encoding="utf-8") as handle:
        handle.write("\n".join(header) + "\nFinding\tSeverity\tCount\tExamples\tMeaning\tWhat to do\n")
        for row in problems.itertuples():
            cells = [f"{dataset}: {row.rule.replace('_', ' ')}", row.severity, f"{row.count} {row.unit}", row.examples, row.meaning, row.what_to_do]
            handle.write("\t".join(re.sub(r"\s+", " ", str(cell)) for cell in cells) + "\n")
        if problems.empty:
            handle.write(f"{dataset}: all checks\tpassed\t0\t\tNo rule found a problem.\tNothing\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", nargs="+", required=True, help="canonical tables of this dataset")
    parser.add_argument("--logs", nargs="+", required=True, help="logs of npx_harmonise.py")
    parser.add_argument("--inspect", nargs="+", required=True, help="results of npx_inspect.py")
    parser.add_argument("--vendor_check", nargs="+", help="results of the OlinkAnalyze check, one per file")
    parser.add_argument("--samples", help="sample table of the user")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--product", required=True)
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--platform", default="olink")
    parser.add_argument("--id_match", choices=["exact", "relaxed"], default="exact")
    parser.add_argument("--platforms", required=True)
    parser.add_argument("--rules", required=True)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    with open(args.platforms, encoding="utf-8") as handle:
        settings = yaml.safe_load(handle)
    with open(args.rules, encoding="utf-8") as handle:
        report = Report(args.dataset, yaml.safe_load(handle))
    inspected = [json.load(open(path, encoding="utf-8")) for path in sorted(args.inspect)]
    data = pd.concat([pd.read_parquet(path) for path in sorted(args.npx)], ignore_index=True)
    data = data.sort_values(["sample_uid", "panel", "feature_id", "source_file", "source_row"], kind="stable", ignore_index=True)

    meta = {"product": args.product, "matrix": args.matrix}
    check_files(data, inspected, meta, settings[args.platform], settings["matrices"], report)
    logs = pd.concat([pd.read_csv(path, sep="\t", dtype="str", keep_default_na=False) for path in sorted(args.logs)], ignore_index=True)
    for rule, entries in logs[logs["rule"] != ""].groupby("rule", sort=True):
        details = "; ".join(sorted({f"{row.item}: {row.detail}" for row in entries.itertuples()}))
        report.add(rule, entries["count"].astype("int64").sum(), details)
    if args.vendor_check:
        vendor = pd.concat([pd.read_csv(path, sep="\t", dtype="str", keep_default_na=False) for path in sorted(args.vendor_check)], ignore_index=True)
        failed = vendor[vendor["status"] == "problem"]
        if len(failed):
            report.add("vendor_check_failed", len(failed), "; ".join(f"{row.check}: {row.examples}" for row in failed.itertuples()))

    table = completeness(data, report)
    if table.empty:
        raise InputError(f"Dataset '{args.dataset}' has no samples, only controls.")
    if args.samples:
        write_tsv(match_samples(data, args.samples, args.dataset, args.id_match == "relaxed", report), f"{args.prefix}_samples.tsv")
    else:
        # A start for the user: the IDs are filled in, the rest is empty
        names = sorted(data.loc[data["sample_type"] == "SAMPLE", "sample_id"].unique())
        empty = dict.fromkeys(["subject_id", "timepoint", "reported_sex", "group", "age"], "")
        pd.DataFrame({"dataset": args.dataset, "sample_id": names}).assign(**empty).to_csv(f"{args.prefix}_sample_table_template.csv", index=False, lineterminator="\n")

    problems = report.table()
    write_tsv(problems, f"{args.prefix}_check.tsv")
    write_tsv(table, f"{args.prefix}_completeness.tsv")
    write_parquet(data, f"{args.prefix}.parquet")
    multiqc(args.prefix, args.dataset, data, table, problems)
    errors = problems[problems["severity"] == "error"]
    to_json({
        "dataset": args.dataset,
        "errors": [f"{row.meaning} ({row.count} {row.unit}: {row.examples}) {row.what_to_do}" for row in errors.itertuples()],
        "warnings": int((problems["severity"] == "warning").sum()),
    }, f"{args.prefix}_status.json")  # fmt: skip
    print(problems[["severity", "rule", "count", "unit"]].to_string(index=False) if len(problems) else "no findings", file=sys.stderr)


run(main)
