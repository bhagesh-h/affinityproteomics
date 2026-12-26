#!/usr/bin/env python3
"""Where the gene of each measured protein lies, to tell variants near the gene from all others.

The positions of the Human Protein Atlas belong to the genome build GRCh38. For another build, or without
network access, the user gives a table.
"""

import argparse
import sys
from pathlib import Path

import pandas as pd
import yaml
from npx_common import InputError, download, read_atlas, run, write_tsv

COLUMNS = ["uniprot", "chromosome", "start", "end"]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--features", nargs="+", required=True, help="tables with the measured proteins")
    parser.add_argument("--sources", required=True, help="address, version and licence of each source (.yml)")
    parser.add_argument("--positions", help="table of the user, used instead of a download")
    args = parser.parse_args()

    measured = pd.concat([pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False) for path in sorted(args.features)], ignore_index=True)
    measured = measured[["uniprot"]].drop_duplicates().sort_values("uniprot", ignore_index=True)
    keys = measured.assign(key=measured["uniprot"].str.split("[_;, ]+")).explode("key")
    if args.positions:
        name = Path(args.positions).name
        table = pd.read_csv(args.positions, sep="\t" if name.lower().endswith(".tsv") else ",", dtype=str, keep_default_na=False)
        missing = [column for column in COLUMNS if column not in table]
        if missing:
            raise InputError(f"The table {name} has no column {', '.join(missing)}. It needs the columns {', '.join(COLUMNS)}.")
    else:
        with open(args.sources, encoding="utf-8") as handle:
            source = yaml.safe_load(handle)["human_protein_atlas"]
        raw, _ = download("human_protein_atlas", source, "Without network access, give a table with the columns uniprot, chromosome, start and end with --gene_positions.")
        table = read_atlas(raw)
    table = table[COLUMNS].copy()
    table["chromosome"] = table["chromosome"].str.replace("^chr", "", regex=True)
    for name in ("start", "end"):
        table[name] = pd.to_numeric(table[name], errors="coerce").astype("Int64")
    table = table.dropna().rename(columns={"uniprot": "key"})
    table = table[~table["chromosome"].isin(["", "Unmapped"])]
    # The parts of a protein complex have genes in different places. Then there is no single place that is near
    places = keys.merge(table.drop_duplicates(), on="key")
    several = places.groupby("uniprot")["chromosome"].transform("size") > 1
    found = measured.merge(places[~several][COLUMNS], on="uniprot", how="left")
    write_tsv(found, "gene_positions.tsv")
    print(f"{found['chromosome'].notna().sum()} of {len(found)} proteins have a gene with one known position", file=sys.stderr)


run(main)
