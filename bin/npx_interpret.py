#!/usr/bin/env python3
"""Grades the significant proteins of one model by fixed rules and explains the results in sentences.

The grade says how far a result can be trusted. It never changes a P value, the FDR or the
order. Every grade below B comes with its reasons.
"""

import argparse
import json
import math
import sys

import pandas as pd
import yaml
from npx_common import run, write_tsv

NAMES = {
    "ranks": "with ranks instead of values", "most_influential_sample": "without the most influential sample", "each_dataset": "without one of the datasets",
    "each_plate": "without one of the plates", "without_flagged_samples": "without samples that have quality findings", "with_red_cell_score": "with the red blood cell score as covariate",
}  # fmt: skip
GRADES = {"A": "strong", "B": "good", "C": "limited", "D": "do not interpret alone"}


def read(path):
    return pd.read_csv(path, sep="\t", dtype={"feature_id": "str", "contrast": "str", "group": "str"}, keep_default_na=False, na_values=[""])


def number(value, digits=2):
    return f"{value:.{digits}g}" if abs(value) < 10 else f"{value:.0f}"


def add_replication(results, path, model):
    """Compare with an independent study. Returns a note if its rows cannot be assigned."""
    other = pd.read_csv(path, sep="\t" if path.lower().endswith(".tsv") else ",", dtype={"uniprot": "str", "model": "str", "contrast": "str"})
    for name, value in (("model", model["name"]), ("contrast", None)):
        if name not in other:
            other[name] = pd.NA
        if value:
            other = other[other[name].isna() | (other[name] == value)]
    if other.empty:
        return "", False
    main = results.loc[results["kind"] == "main", "contrast"].unique()
    if other["contrast"].isna().any():
        if len(main) != 1:
            return f"the table of the independent study was not used. This model has several comparisons, so its column contrast must name one of them in every row: {', '.join(main)}", False
        other["contrast"] = other["contrast"].fillna(main[0])
    unknown = sorted(set(other["contrast"]) - set(results["contrast"]))
    if len(unknown) == other["contrast"].nunique():
        return f"the table of the independent study was not used. None of its comparisons is part of this model: {', '.join(unknown[:5])}", False
    if other.duplicated(["contrast", "uniprot"]).any():
        return "the table of the independent study was not used. It has more than one row for the same protein and comparison", False
    matched = results[["contrast", "uniprot"]].merge(other[["contrast", "uniprot", "effect", "se"]], how="left", on=["contrast", "uniprot"], validate="many_to_one")
    effect, se = matched["effect"].to_numpy(), matched["se"].to_numpy()
    results["replication_effect"] = effect
    results["replication_p"] = [math.erfc(abs(one / error) / math.sqrt(2)) if pd.notna(one) else float("nan") for one, error in zip(effect, se, strict=True)]
    same = results["effect"] * effect > 0
    results["replicated"] = "not_measured"
    results.loc[pd.notna(effect), "replicated"] = "opposite_direction"
    results.loc[same, "replicated"] = "same_direction"
    results.loc[same & (results["replication_p"] < 0.05), "replicated"] = "yes"
    note = f"these comparisons of the independent study are not part of this model: {', '.join(unknown[:5])}" if unknown else ""
    return note, True


def grade(row, checks, flagged, poor, serious, limits):
    """Grade and reasons of one significant result."""
    weak, bad = [], []
    share = row.get("percent_below_lod")
    if pd.notna(share) and share > limits["most_below_lod"]:
        bad.append(f"{share:.0f}% of values below the detection limit")
    elif pd.notna(share) and share > limits["some_below_lod"]:
        weak.append(f"{share:.0f}% of values below the detection limit")
    if row.get("lod_check") == "sign_change" or (checks["result"] == "sign_change").any():
        bad.append("the direction changes in a check")
    if checks.empty:
        weak.append("not tested again under other conditions")
    failed = [NAMES.get(name, name) for name in checks.loc[checks["result"] == "fail", "check"]]
    if row.get("lod_check") == "attenuated":
        failed.append("with values below the detection limit treated as unknown")
    if failed:
        (bad if len(failed) >= limits["failed_checks"] else weak).append("weaker " + " and ".join(failed))
    ratio = row.get("effect_in_technical_sd")
    if pd.notna(ratio) and ratio < 1:
        weak.append("smaller than the error of one measurement")
    if row["feature_id"] in flagged:
        weak.append("quality finding for this assay")
    if row["feature_id"] in poor:
        weak.append("poorly bridged between the datasets")
    if row.get("same_direction") == "no":
        weak.append("the datasets disagree on the direction")
    if pd.notna(row.get("proportional_hazards_p")) and row["proportional_hazards_p"] < 0.05:
        weak.append("the effect changes with time")
    if row.get("replicated") == "opposite_direction":
        weak.append("the opposite direction in the independent study")
    elif row.get("replicated") == "same_direction":
        weak.append("the same direction in the independent study, but not significant there")
    bad += serious
    return ("D" if bad else "C" if weak else "A" if row.get("replicated") == "yes" else "B"), "; ".join(bad + weak)


def step(model):
    """What one step of a trait with numbers is, in words. A transformed trait has no units of its own."""
    size, how = model["unit_size"], model.get("transform") or "none"
    if how == "none":
        return "unit" if size == 1 and not model.get("unit") else f"{number(size)} {model.get('unit') or 'units'}"
    if size == 1 and how in ("log2", "log10"):
        return {"log2": "doubling", "log10": "tenfold rise"}[how] + f" of {model['trait']}"
    if how in ("rint", "zscore"):
        return f"{number(size)} standard deviation{'' if size == 1 else 's'} of {model['trait']}"
    return f"step of {number(size)} in {'the natural logarithm' if how == 'log1p' else how} of {model['trait']}{' + 1' if how == 'log1p' else ''}"


def sentence(row, model):
    """One result as a sentence. The numbers are the ones of the result table."""
    name = row["assay"]
    share = "" if pd.isna(row.get("percent_below_lod")) else f" {row['percent_below_lod']:.0f}% of values were below the detection limit."
    end = f" Evidence: {row['evidence']}, {GRADES[row['evidence']]}" + (f" ({row['reasons']})." if row["reasons"] else ".")
    if model["trait_type"] == "survival":
        text = f"{name}: twice the protein level went with {number(row['hazard_ratio'])} times the risk (95% interval {number(2.718281828 ** row['ci_low'])} to {number(2.718281828 ** row['ci_high'])})."
    elif row["kind"] == "difference":
        text = f"{name}: the effect is not the same in the compared subgroups ({row['contrast']}, difference {row['effect']:.2f} {model.get('value_unit', 'NPX')})."
    elif pd.isna(row.get("ci_low")):
        text = f"{name} changed with {model['trait']}. Between the lowest and the highest third the difference was {row['effect']:.2f} {model.get('value_unit', 'NPX')}."
    else:
        size = f"{number(2 ** abs(row['effect']))} times"
        low, high = sorted(2 ** (value if row["effect"] > 0 else -value) for value in (row["ci_low"], row["ci_high"]))
        per = {"continuous": f" for each {step(model)}", "ordinal": " for each level"}.get(model["trait_type"], "")
        where = f" ({row['contrast'].split(' in ', 1)[1]})" if row["kind"] == "subgroup" else ""
        text = f"{name}{where}: {row['direction']}, {size}{per} (95% interval {number(low)} to {number(high)})."
    return text + share + end


def clearest(part, most=10):
    """Sentences of the clearest proteins. Several assays of one protein with the same direction are one line."""
    if part.empty:
        return []
    protein = part["uniprot"].fillna(part["feature_id"]) + part["direction"].fillna("")
    others = protein.map(protein.value_counts()) - 1
    more = [f" {count} other assay{'' if count == 1 else 's'} of this protein found the same direction." if count else "" for count in others]
    return (part["sentence"] + more)[~protein.duplicated()].head(most).tolist()


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--results", required=True)
    parser.add_argument("--model", required=True)
    parser.add_argument("--design", required=True)
    parser.add_argument("--context", required=True)
    parser.add_argument("--robustness", required=True)
    parser.add_argument("--assay_qc", nargs="*", default=[])
    parser.add_argument("--bridge_quality", nargs="*", default=[])
    parser.add_argument("--gene_sets", nargs="*", default=[])
    parser.add_argument("--replication", help="results of an independent study")
    parser.add_argument("--rules", required=True)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    results, design, context, robust = (read(path) for path in (args.results, args.design, args.context, args.robustness))
    with open(args.model, encoding="utf-8") as handle:
        model = json.load(handle)
    with open(args.rules, encoding="utf-8") as handle:
        limits = yaml.safe_load(handle)["limits"]
    flagged = {name for path in args.assay_qc for table in [read(path)] for name in table.loc[table["status"].isin(["FLAG", "FAIL"]), "feature_id"]}
    poor = {name for path in args.bridge_quality for table in [read(path)] for name in table.loc[(table["result"] == "poor") & (table["used"] == "yes"), "reference_feature_id"]}
    if model.get("analysis") != "bridged":
        poor = set()
    serious = [f"groups and {row.check.removeprefix('Trait and ').split(' (')[0]} cannot be told apart" for row in design.itertuples() if row.status == "serious"]

    answer = {"analysis": model["analysis"], "model": model["name"], "question": model["question"], "status": model["status"], "reason": model["reason"], "method": model.get("sentence", ""), "trait": model.get("trait"), "trait_type": model.get("trait_type"), "comparisons": []}
    answer["warnings"] = [f"{row.check}: {row.detail}." for row in design.itertuples() if row.status in ("warning", "serious")]
    if model["status"] == "done":
        own = {key: part for key, part in robust.groupby(["contrast", "feature_id"])} if len(robust) else {}
        none = robust.iloc[:0]
        hits = results["significant"] == "yes"
        note, compared = add_replication(results, args.replication, model) if args.replication else ("", False)
        if note:
            answer["warnings"].append(note[0].upper() + note[1:] + ".")
        graded = [grade(row, own.get((row["contrast"], row["feature_id"]), none), flagged, poor, serious, limits) if hit else ("", "") for hit, (_, row) in zip(hits, results.iterrows(), strict=True)]
        results.insert(list(results.columns).index("significant") + 1, "evidence", [one[0] for one in graded])
        results.insert(list(results.columns).index("evidence") + 1, "reasons", [one[1] for one in graded])
        results["sentence"] = [sentence(row, model) if hit else "" for hit, (_, row) in zip(hits, results.iterrows(), strict=True)]
        sets = pd.concat([read(path) for path in args.gene_sets], ignore_index=True) if args.gene_sets else pd.DataFrame()
        for line in context.itertuples():
            part = results[(results["contrast"] == line.contrast) & hits]
            detectable = "" if pd.isna(line.detectable_effect) else f"{number(2**line.detectable_effect)}-fold"
            if len(part):
                numbers = part["evidence"].value_counts()
                text = f"{line.contrast}: {line.significant} of {line.tested} proteins differ ({line.up} higher, {line.down} lower). Evidence: " + ", ".join(f"{numbers[key]} {key}" for key in "ABCD" if key in numbers) + "."
            else:
                text = f"{line.contrast}: no protein passed the limit. With this number of samples the study could find differences of about {detectable or 'unknown size'} or more for a typical protein. Smaller differences may exist."
            if compared and len(part):
                found = part["replicated"].value_counts()
                measured = int(len(part) - found.get("not_measured", 0))
                if measured:
                    text += f" {measured} of the {len(part)} were measured in the independent study. {found.get('yes', 0)} of these were found again: same direction and P < 0.05."
                    if measured >= 10:
                        both = part[part["replicated"] != "not_measured"]
                        text += f" The correlation of the effects is {both['effect'].corr(both['replication_effect']):.2f}."
                else:
                    text += " None of them was measured in the independent study."
            one = {"contrast": line.contrast, "tested": int(line.tested), "significant": int(line.significant), "summary": text, "p_values": line.p_values, "top": clearest(part), "gene_sets": []}
            if len(sets):
                chosen = sets[(sets["contrast"] == line.contrast) & (sets["representative"] == "yes")]
                one["gene_sets"] = [f"Proteins {'that are mainly made in ' if row.collection in ('tissue', 'blood_cells') else 'of '}{row.set} were on average {row.direction}. {row.measured} of its {row.total} members were measured. The signal comes mainly from {row.carried_by}." + (" It depends on a single protein." if row.rests_on_one_protein == "yes" else "") for row in chosen.head(10).itertuples()]
            answer["comparisons"].append(one)
    write_tsv(results, f"{args.prefix}_graded.tsv")
    with open(f"{args.prefix}_summary.json", "w", encoding="utf-8") as handle:
        json.dump(answer, handle, indent=2)
        handle.write("\n")
    lines = [f"## {model['question']}", "", f"Analysis `{model['analysis']}`, model `{model['name']}`.", ""]
    lines += [f"Not calculated: {model['reason']}.", ""] if model["status"] != "done" else [answer["method"], ""]
    lines += [f"> **Attention.** {text}\n" for text in answer["warnings"]]
    for one in answer["comparisons"]:
        lines += [f"### {one['contrast']}", "", one["summary"], "", *(f"- {text}" for text in one["top"] + one["gene_sets"]), "", one["p_values"], ""]
    with open(f"{args.prefix}_summary.md", "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines).rstrip() + "\n")
    print(f"{model['name']}: {len(answer['comparisons'])} comparisons explained", file=sys.stderr)


run(main)
