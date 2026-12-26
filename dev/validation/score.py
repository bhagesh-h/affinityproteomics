#!/usr/bin/env python3
"""Compare the results of the made-up studies with the truth.

Usage: score.py <check> <folder of the studies>

Prints a table with one row for each number and its limit, and ends with an error if a limit is not kept.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROWS = []


def show(name, value, low=None, high=None, digits=3):
    limit = "" if low is None and high is None else f"{'' if low is None else f'{low:g} to '}{'at most ' if low is None else ''}{high:g}" if high is not None else f"at least {low:g}"
    kept = "" if not limit else "yes" if (low is None or value >= low) and (high is None or value <= high) else "NO"
    ROWS.append((name, f"{value:.{digits}f}", limit, kept))


def results(folder, end="_results.tsv"):
    parts = []
    for truth in sorted(folder.rglob("truth.tsv")):
        known = pd.read_csv(truth, sep="\t")
        for model, own in known.groupby("model"):
            table = pd.read_csv(truth.parent / f"{model}{end}", sep="\t")
            both = own.merge(table.drop(columns=["kind", "model"]), on=["feature_id", "contrast"], how="left", validate="one_to_one")
            parts.append(both.assign(study=str(truth.parent)))
    return pd.concat(parts, ignore_index=True)


def false_share(table):
    """Mean over the studies of the share of false results among the significant ones (the false discovery rate)."""
    hits = table[table["fdr"] < 0.05]
    return hits.assign(false=hits["truth"] == 0).groupby("study")["false"].mean().reindex(table["study"].unique(), fill_value=0).mean()


def no_effect(folder):
    table = results(folder)
    show("Studies", table["study"].nunique(), digits=0)
    show("Share of P below 0.05", (table["p"] < 0.05).mean(), 0.04, 0.06)
    show("Studies with a needless warning about the plates", np.mean(["Trait and plate\twarning" in path.read_text() for path in folder.rglob("groups_design.tsv")]), high=0.05)
    show("Studies with a false result", table[table["fdr"] < 0.05]["study"].nunique() / table["study"].nunique(), high=0.08)


def known_effects(folder):
    table = results(folder, "_graded.tsv")
    clean = table[table["kind"].isin(["changed", "unchanged"])]
    show("False discovery rate without the failed assays", false_share(clean), high=0.06)
    for below, own in clean[clean["kind"] == "changed"].groupby("below"):
        found = own["fdr"] < 0.05
        show(f"{below:.0%} below the LOD: found", found.mean(), digits=2)
        show(f"{below:.0%} below the LOD: size of the effect, 1 is right", (own["effect"] / own["truth"]).mean(), digits=2)
        if below:
            show(f"{below:.0%} below the LOD: size with the model for low values", (own["censored_effect"] / own["truth"]).mean(), digits=2)
    hits = table[table["fdr"] < 0.05].assign(true=lambda rows: rows["truth"] * rows["effect"] > 0)  # the direction must be right too
    for grade, own in hits.groupby("evidence"):
        show(f"Grade {grade}: right results among {len(own)}", own["true"].mean(), digits=2)
    reasons = hits["reasons"].fillna("")
    failed = reasons.str.contains("weaker|direction changes")
    low = reasons.str.contains("% of values below") & ~failed
    for words, chosen, low_limit, high_limit in (("no reason against them", reasons == "", 0.9, None), ("only values below the LOD", low, 0.9, None), ("a failed check", failed, None, 0.5)):
        own = hits[chosen]
        show(f"Results with {words}: right among {len(own)}", own["true"].mean(), low_limit, high_limit, digits=2)
        show(f"Results with {words}: size of the right ones, 1 is right", (own["effect"] / own["truth"])[own["true"]].mean(), digits=2)
    show("Right results that failed a check", failed[hits["true"]].mean(), high=0.05)
    for kind in ("failed plate", "outliers"):
        own = hits[hits["kind"] == kind]
        show(f"Significant because of {kind}: {len(own)}, of them with grade C or D", own["evidence"].isin(["C", "D"]).mean(), digits=2)


def uneven_plates(folder):
    table = results(folder)
    for model, high in (("with_plate", 0.06), ("without_plate", None)):
        own = table[table["model"] == model]
        words = model.replace("_", " ")
        show(f"False discovery rate {words}", false_share(own), high=high)
        share = np.mean(["Trait and plate\twarning" in path.read_text() for path in folder.rglob(f"{model}_design.tsv")])
        show(f"Studies with a warning about the plates, {words}", share, *((0.95, None) if model == "without_plate" else (None, 0)), digits=2)
        show(f"Found {words}", (own.loc[own["truth"] != 0, "fdr"] < 0.05).mean(), digits=2)


def kinds_of_models(folder):
    table = results(folder)
    show("Rows without a result", table["effect"].isna().sum(), high=0, digits=0)
    for (model, contrast), own in table.groupby(["model", "contrast"], sort=False):
        inside = own["truth"].between(own["ci_low"], own["ci_high"])
        show(f"{model.replace('_', ' ')}, {contrast}: interval has the true value", inside.mean(), 0.93, 0.97)
        changed = own["truth"] != 0
        show(f"{model.replace('_', ' ')}, {contrast}: the same for the {changed.sum()} planted ones", inside[changed].mean())


def two_kinds_of_data(folder):
    for truth in sorted(folder.rglob("truth.tsv")):
        known = pd.read_csv(truth, sep="\t")
        table = pd.read_csv(truth.parent / "out_joint_sets.tsv", sep="\t").merge(known, on=["contrast", "set"], validate="one_to_one").assign(study=lambda rows: rows["contrast"], fdr=lambda rows: rows["fdr_joint"])
        name = known["case"].iloc[0]
        show(f"{name}: false discovery rate", false_share(table), high=0.06)
        if table["truth"].any():
            own = table[table["truth"] != 0]
            for column, words in (("fdr_joint", "together"), ("protein_fdr", "proteins alone"), ("rna_fdr", "RNA alone")):
                show(f"{name}: found, {words}", (own[column] < 0.05).mean(), digits=2)


if __name__ == "__main__":
    np.seterr(all="ignore")
    check, folder = sys.argv[1], Path(sys.argv[2])
    globals()[check](folder)
    print("| Measure | Result | Limit | Kept |\n| --- | --- | --- | --- |")
    print("\n".join(f"| {' | '.join(row)} |" for row in ROWS))
    sys.exit(any(row[3] == "NO" for row in ROWS))
