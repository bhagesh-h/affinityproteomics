#!/usr/bin/env python3
"""Grades the significant proteins of one model by fixed rules and explains the results in sentences.

The grade says how far a result can be trusted. It never changes a P value, the FDR or the
order. Every grade below B comes with its reasons.
"""

import argparse
import json
import sys

import pandas as pd
import yaml
from npx_common import run, write_tsv

NAMES = {
    "ranks": "with ranks instead of values", "most_influential_sample": "without the most influential sample", "each_dataset": "without one of the datasets",
    "each_plate": "without one of the plates", "without_flagged_samples": "without samples that have quality findings", "with_red_cell_score": "with the red blood cell score as covariate",
}  # fmt: skip


def read(path):
    return pd.read_csv(path, sep="\t", dtype={"feature_id": "str", "contrast": "str", "group": "str"}, keep_default_na=False, na_values=[""])


def number(value, digits=2):
    return f"{value:.{digits}g}" if abs(value) < 10 else f"{value:.0f}"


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
    bad += serious
    return ("D" if bad else "C" if weak else "B"), "; ".join(bad + weak)


def sentence(row, model):
    """One result as a sentence. The numbers are the ones of the result table."""
    name = row["assay"]
    share = "" if pd.isna(row.get("percent_below_lod")) else f" {row['percent_below_lod']:.0f}% of values were below the detection limit."
    end = f" Evidence: {row['evidence']}, {'good' if row['evidence'] == 'B' else 'limited' if row['evidence'] == 'C' else 'do not interpret alone'}" + (f" ({row['reasons']})." if row["reasons"] else ".")
    if model["trait_type"] == "survival":
        text = f"{name}: twice the protein level went with {number(row['hazard_ratio'])} times the risk (95% interval {number(2.718281828 ** row['ci_low'])} to {number(2.718281828 ** row['ci_high'])})."
    elif row["kind"] == "difference":
        text = f"{name}: the effect is not the same in the compared subgroups ({row['contrast']}, difference {row['effect']:.2f} NPX)."
    elif pd.isna(row.get("ci_low")):
        text = f"{name} changed with {model['trait']}. Between the lowest and the highest third the difference was {row['effect']:.2f} NPX."
    else:
        size = f"{number(2 ** abs(row['effect']))} times"
        low, high = sorted(2 ** (value if row["effect"] > 0 else -value) for value in (row["ci_low"], row["ci_high"]))
        per = "" if model["trait_type"] not in ("continuous", "ordinal") else f" for each {number(model['unit_size'])} {model.get('unit') or 'units'}" if model["trait_type"] == "continuous" else " for each level"
        where = f" ({row['contrast'].split(' in ', 1)[1]})" if row["kind"] == "subgroup" else ""
        text = f"{name}{where}: {row['direction']}, {size}{per} (95% interval {number(low)} to {number(high)})."
    return text + share + end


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
    serious = [f"groups and {row.check.split()[2]} cannot be told apart" for row in design.itertuples() if row.status == "serious"]

    answer = {"analysis": model["analysis"], "model": model["name"], "question": model["question"], "status": model["status"], "reason": model["reason"], "method": model.get("sentence", ""), "comparisons": []}
    answer["warnings"] = [f"{row.check}: {row.detail}." for row in design.itertuples() if row.status in ("warning", "serious")]
    if model["status"] == "done":
        own = {key: part for key, part in robust.groupby(["contrast", "feature_id"])} if len(robust) else {}
        none = robust.iloc[:0]
        hits = results["significant"] == "yes"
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
                text = f"{line.contrast}: {line.significant} of {line.tested} proteins differ ({line.up} higher, {line.down} lower). Evidence: " + ", ".join(f"{numbers[key]} {key}" for key in "BCD" if key in numbers) + "."
            else:
                text = f"{line.contrast}: no protein passed the limit. With this number of samples the study could find differences of about {detectable or 'unknown size'} or more for a typical protein. Smaller differences may exist."
            one = {"contrast": line.contrast, "tested": int(line.tested), "significant": int(line.significant), "summary": text, "p_values": line.p_values, "top": part["sentence"].head(10).tolist(), "gene_sets": []}
            if len(sets):
                chosen = sets[(sets["contrast"] == line.contrast) & (sets["representative"] == "yes")]
                one["gene_sets"] = [f"Proteins of {row.set} were on average {row.direction}. {row.measured} of its {row.total} members were measured. The signal comes mainly from {row.carried_by}." + (" It depends on a single protein." if row.rests_on_one_protein == "yes" else "") for row in chosen.head(10).itertuples()]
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
