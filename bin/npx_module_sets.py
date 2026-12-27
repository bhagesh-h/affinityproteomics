#!/usr/bin/env python3
"""Which known gene sets describe a group of proteins that rise and fall together?

A group has no name of its own. This counts how many proteins of a group belong to each gene set, compared with all
proteins in which the groups were searched. The result is a description, and says nothing about the traits of the study.
"""

import argparse
import re
from math import exp, lgamma
from pathlib import Path

import pandas as pd
from npx_common import run, write_tsv

COLUMNS = ["module", "gene_set", "collection", "proteins_in_set", "proteins_in_group", "set_measured", "proteins_compared", "times_expected", "p", "fdr", "proteins"]
MIN_SET, MAX_SHARE = 5, 0.5  # measured members of a set, and the largest share of all proteins that a set may cover
MIN_FOUND = 3  # proteins of the group in the set
SHOWN = 10  # gene sets for each group


def log_choose(n, k):
    return lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1)


def at_least(found, group, members, everything):
    """Chance of this many proteins or more, if the group were drawn at random (hypergeometric distribution)."""
    return min(1.0, sum(exp(log_choose(members, k) + log_choose(everything - members, group - k) - log_choose(everything, group)) for k in range(max(found, group - (everything - members)), min(group, members) + 1)))


def false_discovery_rate(p):
    """Benjamini and Hochberg."""
    order = p.sort_values(ascending=False, kind="stable")
    rank = pd.Series(range(len(order), 0, -1), index=order.index)
    return (order * len(order) / rank).cummin().clip(upper=1).reindex(p.index)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--members", required=True, help="group of each protein")
    parser.add_argument("--gene_sets", nargs="+", required=True, help="GMT files with gene names or UniProt IDs")
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    # A protein that several assays measure counts once, in the group that it follows most closely
    table = pd.read_csv(args.members, sep="\t", dtype=str, keep_default_na=False)
    if len(table):
        table["membership"] = pd.to_numeric(table["membership"]).fillna(-1)
        table = table.sort_values(["membership", "feature_id"], ascending=[False, True], kind="stable").drop_duplicates("uniprot").reset_index(drop=True)
    rows_of = {}
    for row in table.itertuples():
        for name in re.split(r"[_;, ]+", f"{row.assay};{row.uniprot}"):
            rows_of.setdefault(name, set()).add(row.Index)
    groups = {name: set(part.index) for name, part in table[table["module"] != ""].groupby("module")} if len(table) else {}

    rows = []
    for path in map(Path, args.gene_sets):
        for line in path.read_text(encoding="utf-8").splitlines():
            name, _, *members = line.split("\t")
            measured = set().union(*(rows_of.get(member.strip(), set()) for member in members))
            if len(measured) < MIN_SET or len(measured) > MAX_SHARE * len(table):
                continue
            for module, group in groups.items():
                both = group & measured
                expected = len(group) * len(measured) / len(table)
                rows.append([module, name, path.name.split(".gmt")[0], len(both), len(group), len(measured), len(table), len(both) / expected, at_least(len(both), len(group), len(measured), len(table)), None, ", ".join(table.loc[sorted(both), "assay"])])
    found = pd.DataFrame(rows, columns=COLUMNS)
    if len(found):
        found["fdr"] = false_discovery_rate(found["p"])
        found = found[(found["fdr"] < 0.05) & (found["proteins_in_set"] >= MIN_FOUND)]
        found = found.assign(order=found["module"].str.len()).sort_values(["order", "module", "p", "gene_set"], kind="stable").groupby("module", sort=False).head(SHOWN)
    write_tsv(found[COLUMNS], f"{args.prefix}_group_sets.tsv")
    print(f"{args.prefix}: {found['module'].nunique()} of {len(groups)} groups share proteins with a known gene set")


run(main)
