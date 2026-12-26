#!/usr/bin/env python3
"""RNA in the format of the protein values, so that the same models and gene set tests can be used.

The input is the RNA that was already matched with the samples, on a log scale. A gene with
several rows counts once, with the row of the highest values.
"""

import argparse
import sys

import numpy as np
import pandas as pd
from npx_common import run, write_parquet


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--rna", required=True, help="table with the columns feature and gene, and one column for each sample")
    parser.add_argument("--samples", required=True, help="matched sample table of the analysis")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    table = pd.read_csv(args.rna, sep="\t", dtype="str", keep_default_na=False)
    values = table.drop(columns=["feature", "gene"]).apply(pd.to_numeric, errors="coerce")
    table = table[["feature", "gene"]].assign(mean=values.mean(axis=1))
    chosen = table[table["gene"] != ""].sort_values(["mean", "feature"], ascending=[False, True]).drop_duplicates("gene").sort_values("gene")
    values = values.loc[chosen.index]
    samples = pd.read_csv(args.samples, sep="\t", dtype="str", keep_default_na=False).set_index("sample").loc[values.columns]
    genes, people = len(values), len(samples)
    long = pd.DataFrame(
        {
            "dataset": np.tile(samples["dataset"], genes),
            "sample_id": np.tile(samples["sample_id"], genes),
            "sample_type": "SAMPLE",
            "assay_type": "assay",
            "feature_id": np.repeat(chosen["gene"].to_numpy(), people),
            "uniprot": np.repeat(chosen["gene"].to_numpy(), people),
            "assay": np.repeat(chosen["gene"].to_numpy(), people),
            "panel": "RNA",
            "plate_id": np.tile(samples["plate"], genes),
            "value": values.to_numpy().ravel(),
            "unit": "log2",
            "below_lod": pd.array([pd.NA] * genes * people, dtype="boolean"),
            "lod": np.nan,
        }
    )
    write_parquet(long.assign(use=long["value"].notna()), args.output)
    print(f"{genes} genes of {people} samples", file=sys.stderr)


run(main)
