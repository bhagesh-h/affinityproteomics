#!/usr/bin/env python3
"""Decides which datasets can be connected, and through which samples.

Bridge samples are the same material measured in two datasets: the same subject_id and
timepoint. If the sample table marks some with is_bridge, only these are used. One dataset
is the reference and stays unchanged. Datasets without enough bridge samples are never
merged, they are analysed on their own.
"""

import argparse
import json
import sys

import numpy as np
import pandas as pd
import yaml
from npx_common import InputError, examples, run, write_tsv

# The newer product is the reference, as in OlinkAnalyze
ORDER = ["explore_ht", "reveal", "explore3072", "explore1536", "explore384", "target96", "target48", "flex", "focus"]
EXPLORE = {"explore3072", "explore1536", "explore384"}


def group_of(product):
    """Explore 384 to 3072 share their assays."""
    return "explore3072" if product in EXPLORE else product


def bridges_between(samples, first, second):
    """Pairs of used samples with the same person and time point, one pair for each."""
    keys = ["subject_id", "timepoint"]
    one, two = (samples[(samples["dataset"] == name) & samples["used"]].sort_values("sample_id").drop_duplicates(keys) for name in (first, second))
    pairs = one[[*keys, "sample_id"]].merge(two[[*keys, "sample_id"]], on=keys, suffixes=("_reference", ""))
    pairs.insert(0, "reference", first)
    pairs.insert(0, "dataset", second)
    return pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", nargs="+", required=True, help="values of all datasets")
    parser.add_argument("--meta", required=True, help="JSON list with id, product, matrix and quant_type of each dataset")
    parser.add_argument("--samples", nargs="+", required=True, help="sample tables with the columns dataset, sample_id and subject_id")
    parser.add_argument("--guidance", required=True, help="recommended number of bridge samples (.yml)")
    parser.add_argument("--reference", help="dataset that stays unchanged")
    parser.add_argument("--min_bridges", type=int, default=8)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    with open(args.meta, encoding="utf-8") as handle:
        meta = pd.DataFrame(json.load(handle)).set_index("id")
    with open(args.guidance, encoding="utf-8") as handle:
        guidance = yaml.safe_load(handle)
    used = []
    for path in args.npx:
        data = pd.read_parquet(path, columns=["dataset", "sample_id", "value", "use"])
        used.append(data[data["use"]].groupby(["dataset", "sample_id"])["value"].agg(["size", "median"]).reset_index())
    used = pd.concat(used, ignore_index=True)
    samples = pd.concat([pd.read_csv(path, sep=None, engine="python", dtype="str", keep_default_na=False) for path in args.samples], ignore_index=True).fillna("")
    samples["timepoint"] = samples["timepoint"] if "timepoint" in samples else ""
    marked = samples["is_bridge"].str.lower() == "true" if "is_bridge" in samples else pd.Series(False, index=samples.index)
    samples = samples.merge(used, on=["dataset", "sample_id"], how="left")
    # A sample with fewer than half of the usual number of values is not a good bridge
    usual = samples.groupby("dataset")["size"].transform("median")
    samples["used"] = samples["size"].notna() & (samples["size"] >= usual / 2)
    if marked.any():
        samples["used"] &= marked.to_numpy()

    numbers = used.groupby("dataset").size()
    rank = meta["product"].map(lambda product: ORDER.index(product) if product in ORDER else len(ORDER))
    reference = args.reference or sorted(meta.index, key=lambda name: (rank[name], -numbers.get(name, 0), name))[0]
    if reference not in meta.index:
        raise InputError(f"--bridge_reference {reference} is not a dataset of the samplesheet. Datasets: {examples(meta.index)}.")

    plan, bridges = [], []
    for name in sorted(meta.index.drop(reference)):
        one, two = meta.loc[reference], meta.loc[name]
        pairs = bridges_between(samples, reference, name)
        within = group_of(one["product"]) == group_of(two["product"])
        kinds = [group_of(one["product"]), group_of(two["product"])]
        advice = guidance.get(one["product"] if within else "_to_".join(sorted(kinds)))
        row = {"dataset": name, "reference": reference, "kind": "same product" if within else "different products", "bridge_samples": len(pairs), "recommended": f"{advice[0]} to {advice[1]}" if advice else "", "connected": "no"}
        if "QUANT" in (one["quant_type"], two["quant_type"]):
            row["detail"] = "Concentrations are not bridged."
        elif one["matrix"] != two["matrix"]:
            row["detail"] = f"Different sample materials: {one['matrix']} and {two['matrix']}."
        elif not advice:
            row["detail"] = f"OlinkAnalyze has no method for {one['product']} and {two['product']}."
        elif len(pairs) == 0:
            row["detail"] = "No sample of the same person and time point is in both datasets."
        elif len(pairs) < args.min_bridges:
            raise InputError(f"Datasets '{reference}' and '{name}' share {len(pairs)} samples that passed the quality control, but --min_bridges is {args.min_bridges}. Use --skip_bridging to analyse each dataset on its own, or lower --min_bridges.")
        else:
            row["connected"] = "yes"
            # Bridges should cover the range of the study: compare the sample medians
            values = samples[(samples["dataset"] == name) & samples["median"].notna()].set_index("sample_id")["median"]
            low, high = values.quantile([0.1, 0.9])
            chosen = values[pairs["sample_id"]]
            notes = [] if len(pairs) >= advice[0] else [f"Fewer than the {advice[0]} bridge samples that the vendor recommends."]
            if np.minimum(chosen.max(), high) - np.maximum(chosen.min(), low) < (high - low) / 2:
                notes.append("The bridge samples cover less than half of the range of the other samples.")
            row["detail"] = " ".join(notes)
            bridges.append(pairs)
        plan.append(row)

    columns = ["dataset", "reference", "subject_id", "timepoint", "sample_id_reference", "sample_id"]
    write_tsv(pd.concat(bridges)[columns] if bridges else pd.DataFrame(columns=columns), f"{args.prefix}_bridges.tsv")
    plan = pd.DataFrame(plan)
    write_tsv(plan, f"{args.prefix}_bridge_plan.tsv")
    print(f"Reference: {reference}. Connected: {examples(plan.loc[plan['connected'] == 'yes', 'dataset'], 20) or 'none'}", file=sys.stderr)


run(main)
