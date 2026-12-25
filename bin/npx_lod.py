#!/usr/bin/env python3
"""Choose the limit of detection (LOD) of one dataset and count the values below it.

With --lod_method auto the first possible source is used:
  1. negative_controls  calculated by OlinkAnalyze from at least 10 negative controls
  2. fixed              fixed LOD file of the vendor
  3. imported           LOD column of the export
  4. none               no LOD, which is stated and never read as "everything detected"

No value is changed or removed.
"""

import argparse
import sys

import pandas as pd
import pyarrow.parquet as pq
from npx_common import InputError, run, write_parquet, write_tsv

SOURCES = ["negative_controls", "fixed", "imported"]
CLASSES = ["up to 25%", "25 to 50%", "over 50%", "no LOD"]


def candidates(data, vendor, vendor_status):
    """LOD of every row by source, and why a source can or cannot be used."""
    lods, status = {}, {}
    if vendor:
        table = pq.read_table(vendor).to_pandas().sort_values("row_id")
        if len(table) != len(data):
            raise InputError("The LOD table does not have the rows of the dataset.")
        for row in pd.read_csv(vendor_status, sep="\t", dtype="str", keep_default_na=False).itertuples():
            status[row.source] = (row.possible == "yes", row.detail)
            lods[row.source] = pd.Series(table[row.source].to_numpy(dtype="float64"), index=data.index)
    else:
        status["negative_controls"] = (False, "not used for this product, whose exports contain an LOD, or not requested")
        status["fixed"] = (False, "no fixed LOD file was given (column 'lod_file' of the samplesheet)")
    filled = data["lod_imported"].notna().any()
    lods["imported"] = data["lod_imported"]
    status["imported"] = (bool(filled), "LOD column of the export" if filled else "the export has no LOD values")
    return lods, status


def choose(method, status):
    """Name of the source to use, or 'none'."""
    if method == "none":
        return "none"
    if method == "auto":
        return next((source for source in SOURCES if status[source][0]), "none")
    if not status[method][0]:
        raise InputError(f"--lod_method {method} is not possible: {status[method][1]}. Use --lod_method auto to take the next possible source.")
    return method


def detectability(data):
    """Share of samples below the LOD for each assay. Controls do not count."""
    samples = data[(data["sample_type"] == "SAMPLE") & (data["assay_type"] == "assay")]
    # Assays without any LOD keep their row
    keys = ["feature_id", "uniprot", "assay", "panel", "block"]
    groups = samples.groupby(keys, dropna=False, sort=True)
    table = groups.agg(
        samples_measured=("value", "count"),
        samples_with_lod=("below_lod", "count"),
        samples_below_lod=("below_lod", lambda below: int(below.sum())),
    ).reset_index()
    share = table["samples_below_lod"] / table["samples_with_lod"].where(table["samples_with_lod"] > 0)
    table["percent_below_lod"] = 100 * share
    table["detectability"] = pd.cut(share, [-1, 0.25, 0.5, 1], labels=CLASSES[:3]).astype("object").where(share.notna(), CLASSES[3])
    return table.sort_values("feature_id", kind="stable")


def multiqc(prefix, dataset, table, used, detail):
    counts = table["detectability"].value_counts().reindex(CLASSES, fill_value=0)
    colours = ["#0072B2", "#E69F00", "#D55E00", "#999999"]
    header = [
        "# id: 'npx_detectability'", "# section_name: 'Detectability'",
        "# description: 'Assays by the share of samples with a value below the limit of detection (LOD). "
        "Results for assays that are mostly below the LOD are uncertain. No value was removed.'",
        "# plot_type: 'bargraph'", "# pconfig:", "#     id: 'npx_detectability_plot'", "#     title: 'Assays by share of samples below the LOD'",
        "#     ylab: 'Assays'", "#     cpswitch_counts_label: 'Number of assays'", "# categories:",
    ]  # fmt: skip
    for name, colour in zip(CLASSES, colours, strict=True):
        header += [f"#     '{name}':", f"#         color: '{colour}'"]
    with open(f"{prefix}_detectability_mqc.tsv", "w", encoding="utf-8") as handle:
        handle.write("\n".join(header) + "\nDataset\t" + "\t".join(CLASSES) + f"\n{dataset}\t" + "\t".join(map(str, counts)) + "\n")
    header = [
        "# id: 'npx_lod_source'", "# section_name: 'Source of the limit of detection'",
        "# description: 'Without a limit of detection it is unknown which assays were detected.'", "# plot_type: 'table'",
        "# pconfig:", "#     id: 'npx_lod_source_table'", "#     title: 'Source of the limit of detection'", "#     col1_header: 'Dataset'", "#     no_violin: true",
    ]  # fmt: skip
    with open(f"{prefix}_lod_source_mqc.tsv", "w", encoding="utf-8") as handle:
        handle.write("\n".join(header) + f"\nDataset\tSource\tDetail\n{dataset}\t{used.replace('_', ' ')}\t{detail}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", required=True, help="checked table of the dataset")
    parser.add_argument("--vendor_lod", help="LOD of every row from olink_lod()")
    parser.add_argument("--vendor_status", help="which sources olink_lod() could use")
    parser.add_argument("--lod_method", choices=["auto", *SOURCES, "none"], default="auto")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    data = pd.read_parquet(args.npx)
    lods, status = candidates(data, args.vendor_lod, args.vendor_status)
    used = choose(args.lod_method, status)
    data["lod"] = lods[used] if used != "none" else float("nan")
    data["lod_source"] = pd.Series(used, index=data.index, dtype="str").where(data["lod"].notna())
    known = data["lod"].notna() & data["value"].notna()
    data["below_lod"] = (data["value"] < data["lod"]).astype("boolean").where(known)

    table = detectability(data)
    table.insert(0, "dataset", args.dataset)
    table["lod_source"] = used
    without = int((table["detectability"] == "no LOD").sum())
    detail = status[used][1] if used != "none" else ("not requested" if args.lod_method == "none" else "no source is possible, so detected and undetected assays cannot be told apart")
    if used != "none" and without:
        detail += f"; {without} assays have no LOD"
    sources = pd.DataFrame([{"dataset": args.dataset, "source": name, "possible": "yes" if status[name][0] else "no", "used": "yes" if name == used else "no", "detail": status[name][1]} for name in SOURCES])

    write_parquet(data, f"{args.prefix}.parquet")
    write_tsv(table, f"{args.prefix}_detectability.tsv")
    write_tsv(sources, f"{args.prefix}_lod_sources.tsv")
    multiqc(args.prefix, args.dataset, table, used, detail)
    print(f"{args.dataset}: LOD source {used} ({detail})", file=sys.stderr)


run(main)
