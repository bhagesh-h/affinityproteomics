#!/usr/bin/env python3
"""Quality of every sample in one dataset, for each panel: status of the laboratory, spread
and median of the values, principal components, internal controls and detected assays.

A sample is compared with the other samples of the same panel. The distance is given in
standard deviations (SD) from the mean. With few samples no distance can be larger than
(n - 1) / sqrt(n), so the comparison is left out if the limit could never be reached.

Nothing is removed. Findings go to a table that is joined with the other checks.
"""

import argparse
import sys

import numpy as np
import pandas as pd
from npx_common import flag_table, log2_values, run, write_tsv

SAMPLE = ["sample_uid", "sample_id", "plate_id", "panel"]
MIN_ASSAYS = 3


def distance(values, limit):
    """Distance from the mean in SD, empty if the limit cannot be reached with this number of samples."""
    n = values.notna().sum()
    sd = values.std()
    if n < 3 or (n - 1) / np.sqrt(n) <= limit or not sd > 0:
        return pd.Series(np.nan, index=values.index, dtype="float64")
    return (values - values.mean()) / sd


def components(values):
    """First two principal components of the scaled values. Input: samples x assays."""
    empty = pd.DataFrame({"pc1": np.nan, "pc2": np.nan}, index=values.index, dtype="float64")
    # Samples with less than half of the assays would sit in the middle only because the gaps are filled
    values = values[values.notna().mean(axis=1) >= 0.5]
    values = values.loc[:, values.notna().mean() >= 0.8]
    values = values.fillna(values.median())
    values = values.loc[:, values.std() > 1e-9]
    if len(values) < 3 or values.shape[1] < MIN_ASSAYS:
        return empty, values.shape[1], [np.nan, np.nan]
    scaled = ((values - values.mean()) / values.std()).to_numpy()
    left, size, right = np.linalg.svd(scaled, full_matrices=False)
    # The sign of a component is arbitrary. The largest loading is made positive, so that a run can be repeated
    sign = np.sign(right[[0, 1], np.abs(right[:2]).argmax(axis=1)])
    scores = left[:, :2] * size[:2] * sign
    empty.loc[values.index, ["pc1", "pc2"]] = scores
    return empty, values.shape[1], (100 * size[:2] ** 2 / (size**2).sum()).tolist()


def panel_metrics(data, usable, limit):
    """Spread, median and components of the samples of one panel."""
    good = data[data["sample_qc"] != "FAIL"]
    quantiles = good.groupby("sample_uid")["log2"].quantile([0.25, 0.5, 0.75]).unstack()
    table = pd.DataFrame(index=pd.Index(data["sample_uid"].unique(), name="sample_uid"))
    table["iqr"] = quantiles[0.75] - quantiles[0.25]
    table["median"] = quantiles[0.5]
    wide = good[good["feature_id"].isin(usable)].pivot_table(index="sample_uid", columns="feature_id", values="log2")
    scores, assays, explained = components(wide)
    table = table.join(scores)
    table["pca_assays"] = assays
    table["pc1_percent"], table["pc2_percent"] = explained
    for name in ("iqr", "median", "pc1", "pc2"):
        table[f"{name}_distance"] = distance(table[name], limit)
    return table


def vendor_blocks(samples):
    """Status of the laboratory for each block of a sample. The worst status counts."""
    keys = [*SAMPLE, "block"]
    status = samples.groupby([*keys, "sample_qc"], dropna=False).size().unstack(fill_value=0)
    blocks = pd.DataFrame(index=status.index)
    blocks["assays"] = status.sum(axis=1)
    blocks["status"] = "PASS"
    for name in ("NOT_AVAILABLE", "WARN", "FAIL"):
        if name in status:
            only = status[name] == blocks["assays"] if name == "NOT_AVAILABLE" else status[name] > 0
            blocks.loc[only, "status"] = name
    return blocks.reset_index()


def internal_controls(data, limit):
    """Incubation and amplification controls against the median of the samples on the plate."""
    controls = data[data["assay_type"].isin(["inc_ctrl", "amp_ctrl"]) & (data["sample_type"] == "SAMPLE") & data["value"].notna()].copy()
    plate = controls.groupby(["feature_id", "panel", "block", "plate_id"], dropna=False)["value"]
    controls["deviation"] = controls["value"] - plate.transform("median")
    # With one or two samples on a plate the median is the sample itself
    controls = controls[plate.transform("size") >= 3]
    return controls, controls[controls["deviation"].abs() > limit]


def multiqc(prefix, dataset, table, blocks, flags):
    found = {rule: len({(row["sample_id"], row["plate_id"]) for row in flags if row["rule"] == rule}) for rule in ("unusual_spread", "unusual_median", "pca_outlier", "control_deviates")}
    cells = {
        "Samples": table["sample_id"].nunique(),
        "Failed blocks": int((blocks["status"] == "FAIL").sum()),
        "Blocks with warning": int((blocks["status"] == "WARN").sum()),
        "Unusual spread": found["unusual_spread"],
        "Unusual median": found["unusual_median"],
        "PCA outliers": found["pca_outlier"],
        "Internal control deviates": found["control_deviates"],
        "Detected assays (%)": "" if table["percent_detected"].isna().all() else f"{table['percent_detected'].median():.1f}",
    }
    header = [
        "# id: 'npx_sample_quality'", "# section_name: 'Sample quality'",
        "# description: 'Samples that differ from the others of the same panel. Failed blocks and warnings come from the laboratory software. "
        "An unusual sample is not always a bad one: strong biological effects look the same. Detected assays is the median over the samples.'",
        "# plot_type: 'table'", "# pconfig:", "#     id: 'npx_sample_quality_table'", "#     title: 'Sample quality'", "#     col1_header: 'Dataset'", "#     no_violin: true",
        "#     format: '{:,.0f}'", "# headers:", "#     Detected assays (%):", "#         format: '{:,.1f}'",
    ]  # fmt: skip
    with open(f"{prefix}_sample_quality_mqc.tsv", "w", encoding="utf-8") as handle:
        handle.write("\n".join(header) + "\nDataset\t" + "\t".join(cells) + f"\n{dataset}\t" + "\t".join(map(str, cells.values())) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", required=True, help="values with the columns lod and below_lod")
    parser.add_argument("--detectability", required=True, help="table of npx_lod.py")
    parser.add_argument("--quant_type", choices=["NPX", "QUANT"], default="NPX")
    parser.add_argument("--outlier_sd", type=float, default=3, help="largest distance from the mean in standard deviations")
    parser.add_argument("--max_control_deviation", type=float, default=0.3, help="largest distance of an internal control from the plate median in NPX")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    data = pd.read_parquet(args.npx)
    samples = data[(data["assay_type"] == "assay") & (data["sample_type"] == "SAMPLE")].copy()
    samples["log2"] = log2_values(samples, args.quant_type)
    # Assays below the LOD in many samples add noise to the components. Without an LOD all assays are used
    detectability = pd.read_csv(args.detectability, sep="\t").set_index("feature_id")["detectability"]
    usable = detectability.index[detectability.isin(["up to 25%", "no LOD"])]

    blocks = vendor_blocks(samples)
    by_sample = blocks.assign(failed=blocks["assays"].where(blocks["status"] == "FAIL", 0), warned=blocks["status"] == "WARN", failed_block=blocks["status"] == "FAIL")
    table = by_sample.groupby(SAMPLE, dropna=False).agg(assays=("assays", "sum"), blocks=("status", "size"), failed_blocks=("failed_block", "sum"), warned_blocks=("warned", "sum"), failed=("failed", "sum"))
    table["percent_failed"] = 100 * table.pop("failed") / table["assays"]
    good = samples[samples["sample_qc"] != "FAIL"]
    known = good[good["below_lod"].notna()]
    table["assays_with_lod"] = known.groupby(SAMPLE, dropna=False).size()
    table["assays_detected"] = (~known["below_lod"].astype("bool")).groupby([known[name] for name in SAMPLE], dropna=False).sum()
    table[["assays_with_lod", "assays_detected"]] = table[["assays_with_lod", "assays_detected"]].fillna(0).astype("int64")
    table["percent_detected"] = 100 * table["assays_detected"] / table["assays_with_lod"].where(table["assays_with_lod"] > 0)
    metrics = pd.concat([panel_metrics(group, usable, args.outlier_sd).assign(panel=panel) for panel, group in samples.groupby("panel", dropna=False)])
    table = table.reset_index().merge(metrics.reset_index(), on=["sample_uid", "panel"], how="left", validate="one_to_one")

    controls, deviating = internal_controls(data, args.max_control_deviation) if args.quant_type == "NPX" else (data.iloc[:0].assign(deviation=0.0),) * 2
    largest = controls.assign(size=controls["deviation"].abs()).groupby(["sample_uid", "panel"])["size"].max().rename("largest_control_deviation")
    table = table.merge(largest, on=["sample_uid", "panel"], how="left")
    table.insert(0, "dataset", args.dataset)

    def flag(level, row, rule, value, limit=None, **more):
        place = {"dataset": args.dataset, "level": level, "sample_id": row.sample_id, "plate_id": row.plate_id, "panel": row.panel}
        return place | {"rule": rule, "value": value, "limit": limit} | more

    flags = [
        flag("sample_block", row, {"FAIL": "sample_vendor_fail", "WARN": "sample_vendor_warning"}[row.status], row.status, block=row.block)
        for row in blocks[blocks["status"].isin(["FAIL", "WARN"])].itertuples()
    ]  # fmt: skip
    limit = f"{args.outlier_sd:g}"
    for rule, columns in {"unusual_spread": ["iqr_distance"], "unusual_median": ["median_distance"], "pca_outlier": ["pc1_distance", "pc2_distance"]}.items():
        size = table[columns].abs().max(axis=1)
        for row in table[size > args.outlier_sd].itertuples():
            value = max((getattr(row, column) for column in columns), key=lambda number: abs(number) if number == number else -1)
            flags.append(flag("sample_panel", row, rule, f"{value:.3g}", limit))
    flags += [flag("sample_block", row, "control_deviates", f"{row.deviation:.3g}", f"{args.max_control_deviation:g}", block=row.block, feature_id=row.feature_id) for row in deviating.itertuples()]

    write_tsv(table, f"{args.prefix}_sample_metrics.tsv")
    write_tsv(flag_table(flags), f"{args.prefix}_sample_flags.tsv")
    multiqc(args.prefix, args.dataset, table, blocks, flags)
    print(f"{args.dataset}: {table['sample_id'].nunique()} samples, {len(flags)} findings", file=sys.stderr)


run(main)
