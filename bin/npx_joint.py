#!/usr/bin/env python3
"""Do the proteins and the RNA of the same people point to the same genes and gene sets?

Every kind of data was tested on its own, against the genes that it measured. Only then the P values
of each gene set are joined, so that a small protein panel and the RNA of all genes keep their own background.
Two results with opposite directions do not support each other.
"""

import argparse
import json
import math
import sys
from pathlib import Path
from statistics import NormalDist

import numpy as np
import pandas as pd
from npx_common import run, write_tsv

SETS = ["analysis", "model", "contrast", "data", "collection", "set", "direction", "supported_by", "p_joint", "fdr_joint", "protein_direction", "protein_p", "protein_fdr", "protein_measured", "rna_direction", "rna_p", "rna_fdr", "rna_measured", "dependence", "carried_by_proteins", "carried_by_rna"]
ENOUGH_SETS = 30  # fewer gene sets cannot show how strongly the results of both data go together
CLEAR = 2  # gene sets with a larger normal score can have a real effect, and are not used for the dependence
FEW_SETS = 0.5  # then this careful value is used
GENES = ["analysis", "model", "contrast", "data", "gene", "protein", "uniprot", "protein_effect", "protein_fdr", "rna_effect", "rna_fdr", "agreement"]


def z_value(p, direction):
    """Normal score of a P value for both directions, positive for 'higher'."""
    size = np.array([-NormalDist().inv_cdf(max(one, 1e-300) / 2) for one in p])
    return np.where(direction == "higher", size, -size)


def cut_correlation(related):
    """Correlation that is left of two normal scores when all pairs with a score above CLEAR are taken out."""
    grid = np.linspace(-CLEAR, CLEAR, 201)
    one, two = np.meshgrid(grid, grid)
    weight = np.exp(-(one**2 - 2 * related * one * two + two**2) / (2 * (1 - related**2)))
    return (weight * one * two).sum() / (weight * one**2).sum()


def dependence(protein, rna):
    """How strongly the results of both data go together without a real effect. Both come from the same people.

    Estimated from the gene sets that are clear in neither, because real effects would change the number: opposite ones make it
    too small, and the test too generous. One standard error is added to be on the careful side.
    """
    quiet = (np.abs(protein) < CLEAR) & (np.abs(rna) < CLEAR)
    if quiet.sum() < ENOUGH_SETS:
        return FEW_SETS
    known = np.linspace(0, 0.95, 20)
    related = np.interp(np.corrcoef(protein[quiet], rna[quiet])[0, 1], [cut_correlation(one) for one in known], known)
    return min(0.95, float(related) + 1 / np.sqrt(quiet.sum()))


def joint(protein, rna):
    """Joint P value and direction (Stouffer), with the dependence between both data."""
    related = dependence(protein, rna)
    z = (protein + rna) / np.sqrt(2 + 2 * related)
    return np.array([math.erfc(abs(one) / math.sqrt(2)) for one in z]), np.where(z >= 0, "higher", "lower"), related


def adjust(p):
    """False discovery rate of Benjamini and Hochberg."""
    order = np.argsort(p.to_numpy(), kind="stable")[::-1]
    count = len(p)
    out = np.empty(count)
    out[order] = np.minimum.accumulate(p.to_numpy()[order] * count / np.arange(count, 0, -1))
    return np.minimum(out, 1)


def join_sets(protein, rna, fdr):
    keys = ["contrast", "collection", "set"]
    both = protein.merge(rna, on=keys, suffixes=("_protein", "_rna"))
    if not len(both):
        return pd.DataFrame(columns=SETS)
    both["p_joint"], both["direction"] = np.nan, ""
    for _, own in both.groupby("contrast"):
        z = [z_value(own[f"p_{kind}"], own[f"direction_{kind}"]) for kind in ("protein", "rna")]
        both.loc[own.index, "p_joint"], both.loc[own.index, "direction"], both.loc[own.index, "dependence"] = joint(*z)
    # Each collection asks its own question
    both["fdr_joint"] = both.groupby(["contrast", "collection"])["p_joint"].transform(adjust)
    hit = [both["fdr_protein"] < fdr, both["fdr_rna"] < fdr]
    same = both["direction_protein"] == both["direction_rna"]
    both["supported_by"] = np.select(
        [hit[0] & hit[1] & same, hit[0] & hit[1], hit[0], hit[1], both["fdr_joint"] < fdr],
        ["proteins and RNA", "opposite directions", "proteins only", "RNA only", "only both together"],
        "not shown",
    )
    names = {f"{name}_{kind}": f"{kind}_{name}" for kind in ("protein", "rna") for name in ("direction", "p", "fdr", "measured")}
    both = both.rename(columns=names | {"carried_by_protein": "carried_by_proteins"})
    return both.sort_values(["contrast", "p_joint", "set"], kind="stable")


def join_genes(protein, rna, fdr):
    protein = protein.assign(gene=protein["assay"].str.upper().str.split("[_;, ]+")).explode("gene")
    # The best assay of each protein, never the one with the smallest P value
    protein = protein.sort_values(["percent_below_lod", "feature_id"], kind="stable", na_position="last").drop_duplicates(["contrast", "gene"])
    both = protein.merge(rna.assign(gene=rna["assay"].str.upper()), on=["contrast", "gene"], suffixes=("_protein", "_rna")).dropna(subset=["effect_protein", "effect_rna"])
    hit = [both["fdr_protein"] < fdr, both["fdr_rna"] < fdr]
    same = np.sign(both["effect_protein"]) == np.sign(both["effect_rna"])
    both["agreement"] = np.select([hit[0] & hit[1] & same, hit[0] & hit[1], hit[0], hit[1]], ["same direction", "opposite direction", "protein only", "RNA only"], "neither")
    both = both.assign(least=both[["p_protein", "p_rna"]].max(axis=1)).sort_values(["contrast", "least", "gene"], kind="stable")
    return both.rename(columns={"assay_protein": "protein", "uniprot_protein": "uniprot", "effect_protein": "protein_effect", "fdr_protein": "protein_fdr", "effect_rna": "rna_effect", "fdr_rna": "rna_fdr"})


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--protein_results", required=True)
    parser.add_argument("--rna_results", required=True)
    parser.add_argument("--protein_sets", help="gene sets of the proteins, not given without gene set tests")
    parser.add_argument("--rna_sets")
    parser.add_argument("--analysis", required=True)
    parser.add_argument("--model", required=True)
    parser.add_argument("--data", required=True, help="name of the RNA data")
    parser.add_argument("--fdr", type=float, default=0.05)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    about = {"analysis": args.analysis, "model": args.model, "data": args.data}
    read = lambda path: pd.read_csv(path, sep="\t", dtype={"feature_id": "str", "uniprot": "str", "assay": "str", "set": "str"})
    results = [read(path) for path in (args.protein_results, args.rna_results)]
    ready = all("effect" in table and len(table) for table in results)
    # A test over several columns at once has no direction and cannot be compared
    genes = join_genes(*results, args.fdr) if ready else pd.DataFrame(columns=GENES)
    sets = join_sets(read(args.protein_sets), read(args.rna_sets), args.fdr) if args.protein_sets and args.rna_sets else pd.DataFrame(columns=SETS)
    write_tsv(sets.assign(**about)[SETS], f"{args.prefix}_joint_sets.tsv")
    write_tsv(genes.assign(**about)[GENES], f"{args.prefix}_joint_genes.tsv")

    answers = []
    for contrast in dict.fromkeys([*genes["contrast"], *sets["contrast"]]):
        own, found = genes[genes["contrast"] == contrast], sets[sets["contrast"] == contrast]
        changed = own[own["agreement"].isin(["same direction", "opposite direction", "protein only"])]
        same = (own["agreement"] == "same direction").sum()
        text = f"{len(changed)} proteins differ and have a value of their RNA. " if len(changed) else "No protein with a value of its RNA differs. "
        if len(changed):
            text += f"For {same} of them the RNA differs in the same direction, and for {(own['agreement'] == 'opposite direction').sum()} in the opposite one. "
        if len(own) >= 10:
            text += f"The rank correlation of the effects of protein and RNA over {len(own)} genes is {own['protein_effect'].rank().corr(own['rna_effect'].rank()):.2f}. "
        count = found["supported_by"].value_counts()
        text += f"Gene sets supported by the proteins and by the RNA: {count.get('proteins and RNA', 0)}. Supported only by both together: {count.get('only both together', 0)}. With opposite directions: {count.get('opposite directions', 0)}." if len(found) else "No gene set was tested in both kinds of data."
        answers.append({"contrast": contrast, "genes": len(own), "proteins_differ": len(changed), "same_direction": int(same), "gene_sets": len(found), "supported_by": {str(name): int(number) for name, number in count.items()}, "sentence": text})
    notes = [
        "Each kind of data was tested against the genes that it measured. The P values are joined with a method that allows for the dependence between data of the same people",
        "Proteins in plasma come from many tissues, and the RNA only from the cells that were measured. No agreement does not mean that one of the results is wrong",
    ]
    Path(f"{args.prefix}_joint.json").write_text(json.dumps({**about, "results": answers, "notes": notes}, indent=4) + "\n", encoding="utf-8")
    print(f"{args.prefix}: {len(genes)} genes and {len(sets)} gene sets in both kinds of data", file=sys.stderr)


run(main)
