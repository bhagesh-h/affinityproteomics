#!/usr/bin/env python3
"""Compares the models of a run with each other, and the traits of the models with each other.

Two models with the same samples and related traits find the same proteins. These are not two
separate findings, and the tables say so.
"""

import argparse
import itertools
import sys

import numpy as np
import pandas as pd
from npx_common import run, write_tsv

STRONG = 0.5  # traits with this strength or more are reported as related
MIN_SHARED = 10  # smallest number of proteins or people for a comparison


def read(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_values=[""])


def one_per_protein(table):
    """One row per protein: the assay with the fewest values below the limit of detection."""
    table = table.assign(effect=pd.to_numeric(table["effect"], errors="coerce"), below=pd.to_numeric(table.get("percent_below_lod"), errors="coerce"))
    table = table.dropna(subset=["effect", "uniprot"]).sort_values(["below", "feature_id"], kind="stable", na_position="last")
    return table.drop_duplicates("uniprot").set_index("uniprot")


def compare_models(tables):
    rows = []
    for (first, a), (second, b) in itertools.combinations(tables.items(), 2):
        shared = a.index.intersection(b.index)
        if len(shared) < MIN_SHARED:
            continue
        x, y = a.loc[shared], b.loc[shared]
        either = (x["significant"] == "yes") | (y["significant"] == "yes")
        both = (x["significant"] == "yes") & (y["significant"] == "yes")
        same = np.sign(x["effect"]) == np.sign(y["effect"])
        rows.append({
            "analysis_1": first[0], "model_1": first[1], "contrast_1": first[2], "analysis_2": second[0], "model_2": second[1], "contrast_2": second[2],
            "tested_in_both": len(shared), "significant_1": int((x["significant"] == "yes").sum()), "significant_2": int((y["significant"] == "yes").sum()), "significant_in_both": int(both.sum()),
            "same_direction_percent": 100 * same[either].mean() if either.any() else np.nan, "correlation_of_effects": x["effect"].rank().corr(y["effect"].rank()),
        })  # fmt: skip
    names = ["analysis_1", "model_1", "contrast_1", "analysis_2", "model_2", "contrast_2", "tested_in_both", "significant_1", "significant_2", "significant_in_both", "same_direction_percent", "correlation_of_effects"]
    return pd.DataFrame(rows, columns=names)


def strength(x, y):
    """How closely two traits are related, from 0 to 1, and the name of the measure."""
    numbers = [pd.to_numeric(one, errors="coerce") for one in (x, y)]
    numeric = [one.notna().all() and one.nunique() > 5 for one in numbers]
    if all(numeric):
        return abs(numbers[0].rank().corr(numbers[1].rank())), "rank correlation"
    if any(numeric):
        value, group = (numbers[0].rank(), y) if numeric[0] else (numbers[1].rank(), x)
        total = ((value - value.mean()) ** 2).sum()
        between = value.groupby(group).agg(["mean", "size"])
        return np.sqrt((between["size"] * (between["mean"] - value.mean()) ** 2).sum() / total) if total else np.nan, "correlation ratio of ranks"
    counts = pd.crosstab(x, y).to_numpy(dtype=float)
    expected = counts.sum(1, keepdims=True) * counts.sum(0, keepdims=True) / counts.sum()
    smallest = min(counts.shape) - 1
    return np.sqrt(((counts - expected) ** 2 / expected).sum() / counts.sum() / smallest) if smallest else np.nan, "Cramer's V"


def compare_traits(samples, traits):
    # A person counts once
    if "subject_id" in samples:
        samples = samples[~samples.duplicated("subject_id") | samples["subject_id"].isna()]
    rows = []
    for one, other in itertools.combinations([name for name in traits if name in samples], 2):
        both = samples[[one, other]].dropna()
        if len(both) < MIN_SHARED:
            continue
        value, measure = strength(both[one], both[other])
        if pd.notna(value):
            rows.append({"trait_1": one, "trait_2": other, "people": len(both), "strength": value, "measure": measure, "related": "yes" if value >= STRONG else "no"})
    return pd.DataFrame(rows, columns=["trait_1", "trait_2", "people", "strength", "measure", "related"])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", nargs="+", required=True, help="graded results of all models")
    parser.add_argument("--samples", nargs="*", default=[], help="matched sample tables")
    parser.add_argument("--traits", nargs="*", default=[], help="traits and covariates of the models")
    args = parser.parse_args()

    tables = {}
    for path in sorted(args.results):
        table = read(path)
        if "effect" not in table:
            continue
        for key, part in table[table["kind"] == "main"].groupby(["analysis", "model", "contrast"], sort=False):
            tables[key] = one_per_protein(part)
    models = compare_models(tables)
    write_tsv(models, "model_comparison.tsv")
    traits = compare_traits(pd.concat([read(path) for path in sorted(args.samples)], ignore_index=True), sorted(set(args.traits))) if args.samples else compare_traits(pd.DataFrame(), [])
    write_tsv(traits, "trait_links.tsv")
    print(f"{len(models)} pairs of comparisons, {(traits['related'] == 'yes').sum()} of {len(traits)} pairs of traits are related", file=sys.stderr)


run(main)
