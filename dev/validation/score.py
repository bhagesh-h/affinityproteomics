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
        show(f"Grade {grade}: right results among {len(own)}", own["true"].mean(), None if grade == "D" else 0.9, 0.5 if grade == "D" else None, digits=2)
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
        show(f"Significant because of {kind}: {len(own)}, of them with grade D", own["evidence"].eq("D").mean(), digits=2)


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


def mediation(folder):
    parts = [pd.read_csv(path, sep="\t").merge(pd.read_csv(path.parent / "path_mediation.tsv", sep="\t").drop(columns="model"), on="feature_id").assign(study=str(path.parent)) for path in sorted(folder.rglob("truth.tsv"))]
    table = pd.concat(parts, ignore_index=True).assign(found=lambda rows: rows["on_the_way"] == "possible")
    others = table[table["kind"] == "not on the way"]
    show("Studies with a wrong protein on the way", others.groupby("study")["found"].any().mean(), high=0.08)
    for case, own in table[table["kind"] == table["case"]].groupby("case", sort=False):
        true = own["truth"].iloc[0]
        show(f"{case}: the protein is reported", own["found"].mean(), 0.9 if true else None, 0.08 if case == "nothing through a protein" else None)
        if true:
            hits = own[own["found"]]
            show(f"{case}: size of the indirect effect (true value 0.4)", hits["indirect_effect"].mean(), 0.36, 0.44)
            show(f"{case}: interval has the true value", hits["truth"].between(hits["indirect_low"], hits["indirect_high"]).mean(), 0.89, 0.99)
            show(f"{case}: median percent through the protein", hits["percent_through_protein"].median(), digits=0)
    notes = ["The outcome may have changed the protein" in path.read_text() for path in folder.rglob("path_mediation.json") if "outcome_changes" in str(path)]
    show("outcome changes the protein: the result says that the data cannot show the order", np.mean(notes), low=1)


def protein_groups(folder):
    groups, random, real, empty = [], [], [], []
    for path in sorted(folder.rglob("truth.tsv")):
        truth = pd.read_csv(path, sep="\t").set_index("feature_id")["group"]
        found = pd.read_csv(path.parent / "study_modules.tsv", sep="\t")
        kept = found.loc[found["kept"] == "yes", "module"].tolist()
        if not truth.any():
            empty.append(bool(kept))
            continue
        member = pd.read_csv(path.parent / "study_members.tsv", sep="\t").set_index("feature_id")["module"]
        same = {}
        for group in (1, 2, 3):
            own = truth.index[truth == group]
            for module in kept:
                both = (member.reindex(own) == module).sum()
                if both >= 0.8 * len(own) and both >= 0.8 * (member == module).sum():
                    same[module] = group
            groups.append((group, group in same.values()))
        real.append((len(kept), len(kept) - len(same)))
        for model in ("groups", "random0", "random1", "random2", "random3"):
            table = pd.read_csv(path.parent / f"{model}_results.tsv", sep="\t")
            table = table.assign(study=path.parent.name, model=model, truth=(table["feature_id"].map(same) == 1).astype(int))
            random.append(table)
    results = pd.concat(random, ignore_index=True)
    shuffled, true = results[results["model"] != "groups"], results[results["model"] == "groups"]
    show("Studies", len(real) + len(empty), digits=0)
    show("No protein follows another: studies with a group that is kept", np.mean(empty), high=0.05)
    show("Planted groups that are found", np.mean([found for _, found in groups]), low=0.9)
    show("Kept groups that were not planted", sum(wrong for _, wrong in real) / sum(count for count, _ in real), high=0.05)
    show("Shuffled people: share of P below 0.05", (shuffled["p"] < 0.05).mean(), 0.03, 0.07)
    show("Shuffled people: tests with a significant group", shuffled.assign(hit=shuffled["fdr"] < 0.05).groupby(["study", "model"])["hit"].any().mean(), high=0.08)
    show("Group with a difference of 0.8 SD is significant", (true.loc[true["truth"] == 1, "fdr"] < 0.05).mean(), low=0.9)
    show("Wrong share of the significant groups", false_share(true), high=0.06)


def patterns(folder):
    rows, extra, trait, apart = [], [], [], []
    for path in sorted(folder.rglob("truth.tsv")):
        case, truth = path.parent.name, pd.read_csv(path, sep="\t").set_index("sample")
        values = pd.read_csv(path.parent / "study_patterns.tsv", sep="\t").set_index("sample").reindex(truth.index)
        variance = pd.read_csv(path.parent / "study_pattern_variance.tsv", sep="\t")
        shared = set(variance.loc[variance["shared"] == "yes", "pattern"]) if len(variance) else set()
        links = pd.read_csv(path.parent / "study_pattern_traits.tsv", sep="\t")
        strong = links[(links["fdr"] < 0.05) & (links["percent_explained"] > 20) & (links["kind"] == "technical")] if len(links) else links
        technical = set(strong["pattern"])
        if len(links):
            trait.append((links.loc[links["variable"] == "group", "fdr"] < 0.05).any())
        if case == "nothing_shared":
            apart.append(bool(shared))
            continue
        near = pd.DataFrame({name: values.corrwith(truth[name]).abs() for name in truth}) if values.shape[1] else pd.DataFrame(columns=truth.columns)
        for name in truth:
            match = near.index[near[name] >= 0.8]
            right = shared if name.startswith("shared") else technical if name.startswith("batch") else set(match) - shared
            rows.append((int(case[:3]), name, len(match) > 0, bool(set(match) & right), bool(set(match) & technical) and not name.startswith("batch")))
        extra += [(int(case[:3]), best < 0.5) for best in near.max(axis=1)]
    table = pd.DataFrame(rows, columns=["people", "pattern", "found", "right", "called_technical"])
    other = pd.DataFrame(extra, columns=["people", "wrong"])
    show("Studies", len(rows) // 4 + len(apart), digits=0)
    for (people, name), own in table.groupby(["people", "pattern"], sort=False):
        show(f"{people} people, {name}: found and named correctly", own["right"].mean(), digits=2)
    for people, own in other.groupby("people"):
        show(f"{people} people: patterns that do not exist", own["wrong"].mean())
    show("All sizes: patterns that do not exist", other["wrong"].mean(), high=0.05)
    others = table[table["found"] & ~table["pattern"].str.startswith("batch")]
    show("Batch that is found, and named as technical", table[table["found"] & table["pattern"].str.startswith("batch")]["right"].mean(), low=0.95)
    show("Other patterns that are called technical", others["called_technical"].mean(), high=0.05)
    show("Nothing is shared: studies with a shared pattern", np.mean(apart), high=0.05)
    show("Groups at random: studies with a pattern that differs", np.mean(trait), high=0.08)


def around_average(table, groups):
    """Is what the method reaches on average with this number of people inside the interval?"""
    middle = table.groupby(groups)["value"].transform("mean")
    return table.assign(right=table["ci_low"].le(middle) & table["ci_high"].ge(middle))


def separation(folder):
    rows, parts = [], []
    for path in sorted(folder.rglob("truth.tsv")):
        truth = pd.read_csv(path, sep="\t").iloc[0]
        table = pd.read_csv(path.parent / "study_omics_performance.tsv", sep="\t").set_index("uses")
        together = table.loc["all together"]
        gain = table[table.index.str.startswith("gain over")].iloc[0]
        rows.append((truth["case"], truth["people"], together["value"], together["ci_low"] > 0.5, gain["ci_low"] > 0))
        table = table.reset_index()
        table["uses"] = table["uses"].where(~table["uses"].str.startswith("gain over"), "gain")
        parts.append(table.assign(case=truth["case"], group=truth["people"]))
    table = pd.DataFrame(rows, columns=["case", "people", "auc", "above", "better"])
    show("Studies", len(table), digits=0)
    for (case, people), own in table.groupby(["case", "people"], sort=False):
        show(f"{case}, {people} people: mean AUC of all data together", own["auc"].mean(), digits=2)
        show(f"{case}, {people} people: interval lies above 0.5", own["above"].mean(), digits=2)
        show(f"{case}, {people} people: 'the combination is better'", own["better"].mean(), digits=2)
    # The errors are judged over all sizes, because one size has too few studies for a limit of 5%
    none = table[table["case"] == "no difference"]
    show("No difference, all sizes: mean AUC", none["auc"].mean(), 0.45, 0.55)
    show("No difference, all sizes: interval lies above 0.5", none["above"].mean(), high=0.05)
    show("No difference, all sizes: 'the combination is better'", none["better"].mean(), high=0.05)
    every = around_average(pd.concat(parts, ignore_index=True), ["case", "group", "uses"])
    show("All results: interval has the average result", every["right"].mean())


def prediction(folder):
    parts = []
    for path in sorted(folder.rglob("*_performance.tsv")):
        table = pd.read_csv(path, sep="\t")
        parts.append(table.assign(name=path.name.removesuffix("_performance.tsv"), group=int(path.parent.name[:3])))
    table = pd.concat(parts, ignore_index=True)
    table["chance"] = np.where(table["uses"].str.startswith("Gain") | (table["measure"] == "R2"), 0, 0.5)
    table["above"] = table["ci_low"] > table["chance"]
    table = around_average(table, ["name", "group", "uses"])
    show("Studies", len(parts), digits=0)
    for (name, people), own in table.groupby(["name", "group"], sort=False):
        proteins, gain = own[own["uses"] == "Proteins"], own[own["uses"] == "Gain from the proteins"]
        show(f"{name}, {people} people: mean {proteins['measure'].iloc[0]} of the proteins", proteins["value"].mean(), digits=2)
        show(f"{name}, {people} people: interval above chance", proteins["above"].mean(), digits=2)
        show(f"{name}, {people} people: 'the proteins add something'", gain["above"].mean(), digits=2)
        show(f"{name}, {people} people: interval has the average result", own["right"].mean(), digits=2)
    none = table[table["name"] != "difference"]
    show("Nothing to predict: interval above chance", none[none["uses"] == "Proteins"]["above"].mean(), high=0.05)
    show("Nothing to predict: 'the proteins add something'", none[none["uses"] == "Gain from the proteins"]["above"].mean(), high=0.05)
    show("Difference: interval has the average result", table[(table["name"] == "difference") & (table["uses"] == "Proteins")]["right"].mean(), 0.9)
    show("All results: interval has the average result", table["right"].mean())


if __name__ == "__main__":
    np.seterr(all="ignore")
    check, folder = sys.argv[1], Path(sys.argv[2])
    globals()[check](folder)
    print("| Measure | Result | Limit | Kept |\n| --- | --- | --- | --- |")
    print("\n".join(f"| {' | '.join(row)} |" for row in ROWS))
    sys.exit(any(row[3] == "NO" for row in ROWS))
