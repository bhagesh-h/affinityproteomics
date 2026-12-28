#!/usr/bin/env python3
"""Decides which datasets can be connected, and through which samples.

Bridge samples are the same material measured in two datasets: the same subject_id and
timepoint, or a row in the table of --id_map. If the sample table marks some with is_bridge,
only these are used, and those of --id_map. One dataset
is the reference and stays unchanged. Datasets without enough bridge samples are never
merged, they are analysed on their own.
"""

import argparse
import json
import sys

import numpy as np
import pandas as pd
import yaml
from npx_bamboo import MIN_SAMPLES
from npx_common import InputError, examples, run, write_tsv

# The newer product is the reference, as in OlinkAnalyze
ORDER = ["explore_ht", "reveal", "explore3072", "explore1536", "explore384", "target96", "target48", "flex", "focus"]
EXPLORE = {"explore3072", "explore1536", "explore384"}


def group_of(product):
    """Explore 384 to 3072 share their assays."""
    return "explore3072" if product in EXPLORE else product


def mapped_between(id_map, samples, first, second):
    """Pairs of used samples that the user has linked. The table can have the two datasets in any order."""
    one = id_map[(id_map["dataset_1"] == first) & (id_map["dataset_2"] == second)][["sample_id_1", "sample_id_2"]]
    two = id_map[(id_map["dataset_1"] == second) & (id_map["dataset_2"] == first)][["sample_id_2", "sample_id_1"]]
    pairs = pd.DataFrame(np.vstack([one, two]), columns=["sample_id_reference", "sample_id"], dtype="str")
    usable = [set(samples.loc[(samples["dataset"] == name) & samples["enough_values"], "sample_id"]) for name in (first, second)]
    pairs = pairs[pairs["sample_id_reference"].isin(usable[0]) & pairs["sample_id"].isin(usable[1])]
    known = samples[samples["dataset"] == first].drop_duplicates("sample_id").rename(columns={"sample_id": "sample_id_reference"})
    pairs = pairs.merge(known[["sample_id_reference", "subject_id", "timepoint"]], on="sample_id_reference", how="left")
    return pairs.assign(reference=first, dataset=second)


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
    parser.add_argument("--method", choices=["median", "bamboo"], default="median")
    parser.add_argument("--id_map", help="table with samples that are the same material: dataset_1, sample_id_1, dataset_2, sample_id_2")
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
    samples["enough_values"] = samples["size"].notna() & (samples["size"] >= usual / 2)
    samples["used"] = samples["enough_values"]
    if marked.any():
        samples["used"] &= marked.to_numpy()

    numbers = used.groupby("dataset").size()
    rank = meta["product"].map(lambda product: ORDER.index(product) if product in ORDER else len(ORDER))
    reference = args.reference or sorted(meta.index, key=lambda name: (rank[name], -numbers.get(name, 0), name))[0]
    if reference not in meta.index:
        raise InputError(f"--bridge_reference {reference} is not a dataset of the samplesheet. Datasets: {examples(meta.index)}.")

    id_map = pd.DataFrame(columns=["dataset_1", "sample_id_1", "dataset_2", "sample_id_2"])
    if args.id_map:
        id_map = pd.read_csv(args.id_map, sep=None, engine="python", dtype="str", keep_default_na=False).apply(lambda column: column.str.strip())
        for side in ("1", "2"):
            known = set(zip(samples["dataset"], samples["sample_id"], strict=True))
            missing = [f"{dataset}: {sample}" for dataset, sample in zip(id_map[f"dataset_{side}"], id_map[f"sample_id_{side}"], strict=True) if (dataset, sample) not in known]
            if missing:
                raise InputError(f"--id_map has samples that are not in the sample table: {examples(missing)}.")
    plan, bridges = [], []
    for name in sorted(meta.index.drop(reference)):
        one, two = meta.loc[reference], meta.loc[name]
        pairs = bridges_between(samples, reference, name)
        linked = mapped_between(id_map, samples, reference, name)
        # A sample is in one pair only. The table of the user counts more than the person and the time point
        pairs = pairs[~pairs["sample_id_reference"].isin(linked["sample_id_reference"]) & ~pairs["sample_id"].isin(linked["sample_id"])]
        pairs = pd.concat([linked[pairs.columns], pairs], ignore_index=True) if len(linked) else pairs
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
        elif args.method == "bamboo" and within and len(pairs) < MIN_SAMPLES:
            raise InputError(f"--bridge_method bamboo needs at least {MIN_SAMPLES} bridge samples, but '{reference}' and '{name}' share {len(pairs)} that passed the quality control. Use --bridge_method median.")
        else:
            row["connected"] = "yes"
            # Bridges should cover the range of the study: compare the sample medians
            values = samples[(samples["dataset"] == name) & samples["median"].notna()].set_index("sample_id")["median"]
            low, high = values.quantile([0.1, 0.9])
            chosen = values[pairs["sample_id"]]
            notes = [] if len(pairs) >= advice[0] else [f"Fewer than the {advice[0]} bridge samples that the vendor recommends."]
            if np.minimum(chosen.max(), high) - np.maximum(chosen.min(), low) < (high - low) / 2:
                notes.append("The bridge samples cover less than half of the range of the other samples.")
            wanted = (id_map["dataset_1"].isin([reference, name]) & id_map["dataset_2"].isin([reference, name])).sum()
            if wanted > len(linked):
                notes.append(f"{wanted - len(linked)} of {wanted} pairs of --id_map were not used, because the quality control removed one of the samples.")
            row["detail"] = " ".join(notes)
            bridges.append(pairs)
        plan.append(row)

    columns = ["dataset", "reference", "subject_id", "timepoint", "sample_id_reference", "sample_id"]
    write_tsv(pd.concat(bridges)[columns] if bridges else pd.DataFrame(columns=columns), f"{args.prefix}_bridges.tsv")
    plan = pd.DataFrame(plan)
    write_tsv(plan, f"{args.prefix}_bridge_plan.tsv")
    print(f"Reference: {reference}. Connected: {examples(plan.loc[plan['connected'] == 'yes', 'dataset'], 20) or 'none'}", file=sys.stderr)


run(main)
