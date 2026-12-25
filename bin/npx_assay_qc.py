#!/usr/bin/env python3
"""Quality of every assay in one dataset: detectability, precision, vendor warnings
and agreement between assays of the same protein.

Precision is the coefficient of variation (CV) of the sample controls. NPX is on a
log2 scale, so the CV comes from the standard deviation SD of NPX with the formula
for log-normal values: 100 x sqrt(exp((ln 2 x SD)^2) - 1).

Nothing is removed. Findings go to a table that is joined with the other checks.
"""

import argparse
import sys

import numpy as np
import pandas as pd
from npx_common import flag_table, log2_values, run, write_tsv

CLASSES = ["up to 25%", "25 to 50%", "over 50%", "no LOD"]
MIN_SAMPLES = 10


def cv(sd):
    return 100 * np.sqrt(np.exp((np.log(2) * sd) ** 2) - 1)


def precision(data):
    """CV within a plate (mean over the plates) and over all plates, from the sample controls."""
    controls = data[(data["sample_type"] == "SAMPLE_CONTROL") & (data["sample_qc"] != "FAIL") & data["log2"].notna()]
    plates = controls.groupby(["feature_id", "plate_id"])["log2"].agg(["std", "size"])
    plates = plates[plates["size"] >= 2]
    intra = cv(plates["std"]).groupby("feature_id").mean()
    # Over plates only if at least two plates have a control for the assay
    several = controls.groupby("feature_id")["plate_id"].nunique()
    total = controls.groupby("feature_id")["log2"].agg(["std", "size"])
    inter = cv(total["std"]).where((several >= 2) & (total["size"] >= 3))
    return pd.DataFrame({"control_measurements": total["size"], "intra_cv": intra, "inter_cv": inter})


def same_protein(samples):
    """Median Spearman correlation of an assay with the other assays of the same protein."""
    assays = samples.drop_duplicates("feature_id").set_index("feature_id")["uniprot"]
    rows = {}
    for _, group in assays.groupby(assays):
        if len(group) < 2:
            continue
        wide = samples[samples["feature_id"].isin(group.index)].pivot_table(index="sample_id", columns="feature_id", values="log2")
        # Spearman is Pearson on ranks. Pairs with too few common samples stay empty
        ranks = wide.rank()
        matrix = ranks.corr(min_periods=MIN_SAMPLES)
        for feature in group.index:
            others = matrix.loc[feature].drop(feature) if feature in matrix.index else pd.Series(dtype="float64")
            rows[feature] = (len(group) - 1, others.median())
    return pd.DataFrame.from_dict(rows, orient="index", columns=["other_assays_of_protein", "correlation_with_them"])


def vendor_status(samples):
    """Worst vendor status of each assay, and the plates where it was not PASS."""
    order = {"FAIL": 0, "WARN": 1, "PASS": 2, "NOT_AVAILABLE": 3}
    plates = samples.drop_duplicates(["feature_id", "plate_id", "assay_qc"])
    worst = plates.assign(rank=plates["assay_qc"].map(order).fillna(1)).sort_values("rank", kind="stable").drop_duplicates("feature_id").set_index("feature_id")["assay_qc"]
    warned = plates[plates["assay_qc"].isin(["WARN", "FAIL"])]
    return worst, warned


def multiqc(prefix, dataset, table):
    """One row per dataset. The CV is given by detectability, never as one number alone."""
    cells = {"Assays": len(table), "With vendor warning": int(table["vendor_status"].isin(["WARN", "FAIL"]).sum())}
    for label, group in [("all", table), *((name, table[table["detectability"] == name]) for name in CLASSES)]:
        if len(group) and group["intra_cv"].notna().any():
            cells[f"CV % ({label})"] = f"{group['intra_cv'].median():.1f}"
    header = [
        "# id: 'npx_assay_quality'", "# section_name: 'Assay quality'",
        "# description: 'Median coefficient of variation (CV) of the sample controls within a plate, for all assays and by the share of samples "
        "below the limit of detection (LOD). Values near the LOD are less precise. Empty without repeated sample controls.'",
        "# plot_type: 'table'", "# pconfig:", "#     id: 'npx_assay_quality_table'", "#     title: 'Assay quality'", "#     col1_header: 'Dataset'", "#     no_violin: true",
        "#     format: '{:,.1f}'", "# headers:", "#     Assays:", "#         format: '{:,.0f}'", "#     With vendor warning:", "#         format: '{:,.0f}'",
    ]  # fmt: skip
    with open(f"{prefix}_assay_quality_mqc.tsv", "w", encoding="utf-8") as handle:
        handle.write("\n".join(header) + "\nDataset\t" + "\t".join(cells) + f"\n{dataset}\t" + "\t".join(map(str, cells.values())) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", required=True, help="values with the columns lod and below_lod")
    parser.add_argument("--detectability", required=True, help="table of npx_lod.py")
    parser.add_argument("--quant_type", choices=["NPX", "QUANT"], default="NPX")
    parser.add_argument("--max_intra_cv", type=float, help="flag assays with a larger CV within plates")
    parser.add_argument("--max_inter_cv", type=float, help="flag assays with a larger CV over all plates")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    data = pd.read_parquet(args.npx)
    data = data[data["assay_type"] == "assay"].copy()
    data["log2"] = log2_values(data, args.quant_type)
    samples = data[data["sample_type"] == "SAMPLE"]

    table = pd.read_csv(args.detectability, sep="\t", dtype={"block": "str", "panel": "str"}).set_index("feature_id", drop=False)
    worst, warned = vendor_status(samples)
    table["vendor_status"] = worst
    table["plates"] = samples.groupby("feature_id")["plate_id"].nunique()
    table["plates_with_warning"] = warned.groupby("feature_id")["plate_id"].nunique()
    table["plates_with_warning"] = table["plates_with_warning"].fillna(0).astype("int64")
    table = table.join(precision(data)).join(same_protein(samples[samples["sample_qc"] != "FAIL"]))
    table["control_measurements"] = table["control_measurements"].fillna(0).astype("int64")
    table["other_assays_of_protein"] = table["other_assays_of_protein"].fillna(0).astype("int64")

    place = {"dataset": args.dataset, "sample_id": None}
    flags = [
        place | {"level": "assay_plate", "feature_id": row.feature_id, "panel": row.panel, "block": row.block, "plate_id": row.plate_id, "rule": "assay_vendor_warning", "value": row.assay_qc}
        for row in warned.itertuples()
    ]  # fmt: skip
    for rule, column, limit in (("high_intra_cv", "intra_cv", args.max_intra_cv), ("high_inter_cv", "inter_cv", args.max_inter_cv)):
        if limit is not None:
            above = table[table[column] > limit]
            flags += [place | {"level": "assay", "feature_id": row.feature_id, "panel": row.panel, "block": row.block, "rule": rule, "value": f"{getattr(row, column):.4g}", "limit": f"{limit:g}"} for row in above.itertuples()]

    write_tsv(table, f"{args.prefix}_assay_metrics.tsv")
    write_tsv(flag_table(flags), f"{args.prefix}_assay_flags.tsv")
    multiqc(args.prefix, args.dataset, table)
    print(f"{args.dataset}: {len(table)} assays, median CV within plates {table['intra_cv'].median():.1f}%, {len(flags)} findings", file=sys.stderr)


run(main)
