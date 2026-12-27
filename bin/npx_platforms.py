#!/usr/bin/env python3
"""Compares two products or platforms that measured the same people.

The values are never joined. Each protein that both can measure gets the rank correlation of
its values over the people. Every pair of assays of a protein is kept, because two assays can
bind different forms of it.
"""

import argparse
import itertools
import sys

import numpy as np
import pandas as pd
from npx_common import run, write_tsv

WORDS = [(0.6, "high"), (0.3, "medium"), (-1.1, "low")]  # smallest rank correlation of each word
COLUMNS = ["dataset_1", "dataset_2", "uniprot", "assay", "feature_id_1", "feature_id_2", "people", "correlation", "percent_below_lod_1", "percent_below_lod_2", "agreement"]


def read(path, samples):
    """Values with one row per person and time point and one column per assay, a table of the assays, and the platform."""
    data = pd.read_parquet(path, columns=["dataset", "platform", "sample_id", "sample_type", "assay_type", "feature_id", "uniprot", "assay", "value", "below_lod", "use"])
    platform = data["platform"].iloc[0]
    data = data[data["use"] & (data["sample_type"] == "SAMPLE") & (data["assay_type"] == "assay") & data["value"].notna()]
    data = data.merge(samples, on=["dataset", "sample_id"])
    data = data[data["subject_id"].fillna("") != ""]
    data["person"] = data["subject_id"] + "|" + data["timepoint"].fillna("")
    assays = data.groupby("feature_id").agg(uniprot=("uniprot", "first"), assay=("assay", "first"), below=("below_lod", lambda below: 100 * below.astype("float64").mean()))
    return data.pivot_table(index="person", columns="feature_id", values="value", aggfunc="mean"), assays, platform


def correlations(one, two):
    """Rank correlation of the columns of two tables, column by column, with the people that have both values."""
    both = one.notna().to_numpy() & two.notna().to_numpy()
    x, y = (pd.DataFrame(np.where(both, table.to_numpy(), np.nan)).rank() for table in (one, two))
    x, y = x - x.mean(), y - y.mean()
    size = np.sqrt((x**2).sum() * (y**2).sum())
    return ((x * y).sum() / size.where(size > 0)).to_numpy(), both.sum(axis=0)


def compare(first, second, tables, min_people):
    (values_1, assays_1, platform_1), (values_2, assays_2, platform_2) = tables[first], tables[second]
    # Olink products with the same assays are bridged, not compared. Versions of another platform cannot be bridged
    if platform_1 == platform_2 == "olink" and len(assays_1.index.intersection(assays_2.index)) > 0.5 * min(len(assays_1), len(assays_2)):
        return None
    people = values_1.index.intersection(values_2.index)
    if len(people) < min_people:
        return None
    pairs = assays_1.dropna(subset=["uniprot"]).reset_index().merge(assays_2.dropna(subset=["uniprot"]).reset_index(), on="uniprot", suffixes=("_1", "_2"))
    # An assay that both datasets have is compared with itself only
    both = assays_1.index.intersection(assays_2.index)
    pairs = pairs[(pairs["feature_id_1"] == pairs["feature_id_2"]) | ~(pairs["feature_id_1"].isin(both) | pairs["feature_id_2"].isin(both))].reset_index(drop=True)
    if pairs.empty:
        return None
    pairs["correlation"], pairs["people"] = correlations(values_1.loc[people, pairs["feature_id_1"]], values_2.loc[people, pairs["feature_id_2"]])
    pairs.loc[pairs["people"] < min_people, "correlation"] = np.nan
    word = [next((label for limit, label in WORDS if value >= limit), "not possible") for value in pairs["correlation"]]
    return pairs.assign(dataset_1=first, dataset_2=second, assay=pairs["assay_1"], agreement=word).rename(columns={"below_1": "percent_below_lod_1", "below_2": "percent_below_lod_2"})


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", nargs="+", required=True, help="values of each dataset with the column use")
    parser.add_argument("--samples", nargs="+", required=True, help="matched sample tables with the column subject_id")
    parser.add_argument("--min_people", type=int, default=10)
    args = parser.parse_args()

    samples = pd.concat([pd.read_csv(path, sep="\t", dtype="str", keep_default_na=False) for path in sorted(args.samples)], ignore_index=True)
    for name in ("subject_id", "timepoint"):
        samples[name] = samples[name] if name in samples else ""
    samples = samples[["dataset", "sample_id", "subject_id", "timepoint"]]
    names = {pd.read_parquet(path, columns=["dataset"])["dataset"].iloc[0]: path for path in args.npx}
    tables = {name: read(names[name], samples) for name in sorted(names)}
    found = [part for first, second in itertools.combinations(tables, 2) if (part := compare(first, second, tables, args.min_people)) is not None]
    if not found:
        print("No two datasets of different products share enough people", file=sys.stderr)
        return
    table = pd.concat(found)[COLUMNS].sort_values(["dataset_1", "dataset_2", "uniprot", "feature_id_1", "feature_id_2"], ignore_index=True)
    write_tsv(table, "platform_agreement.tsv")
    for (first, second), part in table.groupby(["dataset_1", "dataset_2"]):
        print(f"{first} and {second}: {part['uniprot'].nunique()} shared proteins, median correlation {part['correlation'].median():.2f}", file=sys.stderr)


run(main)
