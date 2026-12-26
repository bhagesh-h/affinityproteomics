#!/usr/bin/env python3
"""One number per sample for each gene set: the mean of the standardised values of its measured proteins.

Two kinds of sets are kept apart. Sets that the user chose before looking at the data can be
tested with the models. Sets that were found with the same data are only shown: a new test of
them would always look good.
"""

import argparse
import re
import sys

import numpy as np
import pandas as pd
from npx_common import InputError, run, write_tsv

COLUMNS = ["dataset", "sample_id", "sample_type", "assay_type", "feature_id", "uniprot", "assay", "panel", "plate_id", "value", "unit", "below_lod", "lod", "use"]

# Below this part of measured proteins the table warns. The gene set tests use the same limit
MIN_SHARE = 0.1


def read_gmt(paths):
    sets = {}
    for path in sorted(paths):
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                name, _, *members = line.rstrip("\r\n").split("\t")
                members = {one.strip() for one in members if one.strip()}
                if name and members:
                    sets[name] = members
    return sets


def score(values, features, members):
    """Scores of all samples and the number of measured proteins of one set."""
    # A protein complex has several names and counts once
    own = features[[any(not members.isdisjoint(re.split("[_;, ]+", name)) for name in names) for names in zip(features["uniprot"], features["assay"], strict=True)]]
    table = values.loc[own.index]
    # A sample needs a value for at least half of the measured proteins
    total = table.mean().where(table.notna().mean() >= 0.5)
    return (total - total.mean()) / total.std(), len(own)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--features", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--chosen", nargs="*", default=[], help="GMT files with sets that were chosen before")
    parser.add_argument("--collections", nargs="*", default=[], help="GMT files of the gene set tests")
    parser.add_argument("--gene_sets", nargs="*", default=[], help="results of the gene set tests")
    parser.add_argument("--min_measured", type=int, default=3)
    parser.add_argument("--max_found", type=int, default=20)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    values = pd.read_csv(args.matrix, sep="\t", dtype={"feature_id": "str"}, index_col="feature_id")
    features = pd.read_csv(args.features, sep="\t", dtype={"feature_id": "str"}, index_col="feature_id")
    samples = pd.read_csv(args.samples, sep="\t", dtype="str", keep_default_na=False).set_index("sample").loc[values.columns]
    # One assay per protein, the one with the fewest values below the limit of detection
    features = features.assign(order=np.arange(len(features))).sort_values(["percent_below_lod", "order"], na_position="last").drop_duplicates("uniprot")
    spread = values.std(axis=1)
    values = values.sub(values.mean(axis=1), axis=0).div(spread.where(spread > 0), axis=0)
    features = features[features.index.isin(values.index[spread > 0])]

    wanted = [(name, "chosen_before", members) for name, members in read_gmt(args.chosen).items()]
    if args.chosen and not wanted:
        raise InputError("The file of --score_sets has no gene set. It needs one set per line: name, description and proteins, separated by tabs")
    if args.gene_sets:
        found = pd.concat([pd.read_csv(path, sep="\t") for path in sorted(args.gene_sets)], ignore_index=True)
        found = found[found["representative"] == "yes"].sort_values("fdr", kind="stable").drop_duplicates("set").head(args.max_found) if "representative" in found else found.iloc[:0]
        known = read_gmt(args.collections)
        # A set that was chosen before keeps its place there and is not listed twice
        chosen = {name for name, _, _ in wanted}
        wanted += [(name, "found_in_this_data", known[name]) for name in found.get("set", []) if name in known and name not in chosen]
    sets, scores, long = [], [], []
    for name, origin, members in wanted:
        one, measured = score(values, features, members) if len(members) else (None, 0)
        ready = measured >= args.min_measured
        share = measured / max(len(members), 1)
        answer = f"no, fewer than {args.min_measured} proteins were measured" if not ready else "yes" if share >= MIN_SHARE else f"yes, but it stands for only {100 * share:.0f}% of the set"
        sets.append({"set": name, "origin": origin, "measured": measured, "total": len(members), "scored": answer})
        if not ready:
            continue
        about = samples[["dataset", "sample_id"]]
        scores.append(about.assign(set=name, origin=origin, score=one).rename_axis("sample").reset_index())
        if origin == "chosen_before":
            long.append(about.assign(sample_type="SAMPLE", assay_type="assay", feature_id=name, uniprot=name, assay=name, panel="gene set scores", plate_id=samples["plate"], value=one, unit="SD", below_lod=pd.array([pd.NA] * len(about), dtype="boolean"), lod=np.nan, use=one.notna()))
    write_tsv(pd.DataFrame(sets, columns=["set", "origin", "measured", "total", "scored"]), f"{args.prefix}_scored_sets.tsv")
    write_tsv(pd.concat(scores) if scores else pd.DataFrame(columns=["sample", "dataset", "sample_id", "set", "origin", "score"]), f"{args.prefix}_scores.tsv")
    if long:
        pd.concat(long)[COLUMNS].reset_index(drop=True).to_parquet(f"{args.prefix}_scores.parquet", index=False)
    print(f"{args.prefix}: {len(scores)} of {len(wanted)} sets have a score", file=sys.stderr)


run(main)
