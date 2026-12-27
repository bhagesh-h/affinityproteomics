#!/usr/bin/env python3
"""Joins all lines of evidence for each protein and each outcome of the genetic studies.

  observed    difference between the people of this study (the model of the same outcome)
  genetics    effect of the protein on the outcome, and whether both share a variant
  mediation   does the protein lie between an exposure and this outcome?
  variants    variants of the own genotypes that change the protein, and variants that change its measurement
No line proves a cause. The assumptions are listed next to the result: passed, failed, or cannot be tested.
"""

import argparse
import json
import sys

import numpy as np
import pandas as pd
from npx_common import run, write_tsv

FDR = 0.05
STRONG_F = 10  # below, the variants say too little about the protein
SHARED = 0.8  # probability that both studies share a variant
# The first ones need the attention of the reader most
CONCLUSIONS = {
    "results disagree": "The people of the study and the genetics show opposite directions. The difference between the people may then be a reaction to the outcome or to its treatment.",
    "results agree": "Consistent with a causal effect, if the assumptions hold.",
    "genetics only": "The genetics are consistent with a causal effect, if the assumptions hold. This study found no clear difference between the people, or did not test it.",
    "weak genetics": "The genetic result has a weakness, so it does not support a cause.",
    "not supported by genetics": "The people differ, but the genetics show no effect of the protein. The protein may only change along with the outcome, or the genetic study was too small.",
    "genetics not available": "The people differ, but the genetics could not be tested for this protein.",
    "mediation only": "Only the mediation analysis names this protein.",
}
COLUMNS = [
    "outcome", "protein_study", "uniprot", "assay", "conclusion", "sentence", "model", "observed_direction", "observed_effect", "observed_fdr", "observed_grade", "genetic_support", "genetic_effect", "genetic_low", "genetic_high", "genetic_fdr",
    "same_direction", "same_variant", "on_the_way_from", "own_variants", "drug_target", "passed", "failed", "cannot_be_tested",
]  # fmt: skip


def read(paths):
    tables = [pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, na_values=[""]) for path in sorted(paths)]
    return pd.concat(tables, ignore_index=True) if tables else pd.DataFrame()


def number(value):
    return pd.to_numeric(value, errors="coerce")


def text(value):
    return "" if value is None or pd.isna(value) else str(value)


def assumptions(row, changed):
    """What has to be true for the genetic result, in plain words, with the state and the reason."""
    several = number(row.get("variants")) > 1
    f, same, agree, egger = (number(row.get(name)) for name in ("smallest_f", "same_variant", "variants_disagree_p", "egger_intercept_p"))
    binding = text(row.get("epitope"))
    unknown = "cannot be tested"

    def state(known, good):
        return unknown if not known else "passed" if good else "failed"

    return [
        ("The variants change the protein clearly", state(pd.notna(f), f >= STRONG_F), f"F of the weakest variant: {f:.0f}, at least {STRONG_F} is needed" if pd.notna(f) else ""),
        ("The variants act on the protein first, and not on the outcome", state(bool(text(row.get("right_direction"))), row.get("right_direction") == "yes"), "compares how much the variants explain of each"),
        ("The protein and the outcome share the same variant", state(pd.notna(same), same >= SHARED), f"probability {same:.2f}, at least {SHARED} is needed" if pd.notna(same) else "too few variants of the region are in both files"),
        ("The variants change the protein and not only its measurement", "failed" if binding == "yes" or changed else state(binding == "no", True), "a variant of your genotypes changes the protein itself" if changed else "column epitope of the protein study" if binding else "the protein study has no column epitope"),
        ("Several variants show the same effect", state(several and pd.notna(agree), agree >= FDR), f"P of a difference between them: {agree:.2g}" if several and pd.notna(agree) else "there is only one independent variant"),
        ("The variants act on the outcome only through this protein", state(pd.notna(egger), egger >= FDR), f"P of the Egger intercept: {egger:.2g}. A passed test does not exclude other ways" if pd.notna(egger) else "needs at least 10 independent variants"),
        ("Ancestry, relatives and the choice of the people do not link the variants with the outcome", unknown, "confirmed by you with --confirm_genetic_assumptions"),
    ]


def conclusion(support, significant, same):
    if not significant and support not in ("supported", "weak"):
        return "mediation only"
    if significant and same == "no" and support in ("supported", "weak"):
        return "results disagree"
    if support == "supported":
        return "results agree" if significant and same == "yes" else "genetics only"
    if support == "weak":
        return "weak genetics"
    return "not supported by genetics" if support == "no effect found" else "genetics not available"


def one_outcome(study, genetics, graded, on_the_way, own, changed, drugs):
    observed = graded[graded["model"] == study["model"]] if len(graded) and study.get("model") else pd.DataFrame()
    if len(observed):
        observed = observed[observed["kind"] == "main"].assign(order=lambda x: number(x["fdr"])).sort_values(["order", "feature_id"], kind="stable").drop_duplicates("uniprot").set_index("uniprot")
    mine = genetics[(genetics["protein_study"] == study["proteins"]) & (genetics["outcome"] == study["outcome"])].drop_duplicates("uniprot").set_index("uniprot")
    rows, states = [], []
    for uniprot in sorted(set(mine.index) | set(observed.index)):
        gene = mine.loc[uniprot].to_dict() if uniprot in mine.index else {}
        seen = observed.loc[uniprot].to_dict() if uniprot in observed.index else {}
        support = text(gene.get("support")) or "not in the genetic study"
        significant = seen.get("significant") == "yes"
        between = on_the_way.get((study.get("trait"), uniprot), [])
        if support not in ("supported", "weak") and not significant and not between:
            continue
        effects = number(gene.get("effect")), number(seen.get("effect"))
        same = "" if any(pd.isna(one) for one in effects) else "yes" if np.sign(effects[0]) == np.sign(effects[1]) else "no"
        verdict = conclusion(support, significant, same)
        listed = assumptions(gene, uniprot in changed) if support in ("supported", "weak") else []
        count = [sum(one[1] == name for one in listed) if listed else "" for name in ("passed", "failed", "cannot be tested")]
        assay = text(seen.get("assay")) or text(gene.get("protein"))
        variants = own.get(uniprot, "none found" if own else "not tested")
        if study.get("own") and uniprot in own:
            variants += " (same data as the genetics)"
        rows.append([
            study["outcome"], study["proteins"], uniprot, assay, verdict, CONCLUSIONS[verdict], text(study.get("model")), text(seen.get("direction")), effects[1], number(seen.get("fdr")), text(seen.get("evidence")),
            support, effects[0], number(gene.get("ci_low")), number(gene.get("ci_high")), number(gene.get("fdr")), same, number(gene.get("same_variant")), ", ".join(sorted(set(between))), variants, text(drugs.get(uniprot)) or "not known", *count,
        ])  # fmt: skip
        states += [[study["outcome"], study["proteins"], uniprot, assay, *one] for one in listed]
    return rows, states


def strobe(studies, table):
    """What the pipeline knows for the items of the STROBE-MR statement. The rest has to be written by the authors."""
    pairs = [f"  - {one['proteins']} ({'the genotypes of this study, ' if one.get('own') else ''}{one['protein_n']} people) and {one['outcome']} ({one['outcome_n']} people{', part with the disease: ' + str(one['case_fraction']) if one.get('case_fraction') else ''}). People in both studies: {one['people']}" for one in studies]
    count = table["conclusion"].value_counts()
    panels = sorted({one["linkage"] for one in studies if one.get("linkage")})
    chosen = "the best variant of each region (P below 5e-8, 1 million base pairs)"
    if panels:
        chosen += f", and further independent ones (squared correlation below 0.1, P below 5e-8 next to the others). The correlation comes from the linkage reference {', '.join(panels)}, if it fits to the studies. The column `linkage` of the tables in `genetics/` says for each protein if it was used"
    lines = [
        "# Draft for the STROBE-MR checklist", "",
        "The numbers are the items of the [STROBE-MR statement](https://doi.org/10.1136/bmj.n2233). Read the original text of each item. This draft has only what the pipeline knows.", "",
        "## Filled in", "",
        "- **4, study design and data:** two-sample Mendelian randomisation with summary statistics", *pairs,
        "- **5, assumptions:** the variants change the protein. They are not linked to the outcome through ancestry, relatives or the choice of the people. They act on the outcome only through the protein",
        f"- **6, methods:** {chosen}. Variants near the gene are used alone if there are any. One variant: ratio of its two effects (Wald ratio). Several: weighted mean by inverse variance" + (", which takes the correlation into account" if panels else "") + ". Correction for the number of proteins: Benjamini and Hochberg",
        "- **7 and 12, check of the assumptions:** `causal_assumptions.tsv`",
        "- **8 and 13, further analyses:** colocalisation with three prior probabilities, direction of the effect, weighted median, one variant left out, Egger regression from 10 variants on, comparison with the observed difference",
        "- **9a, software:** versions in `pipeline_info/`",
        "- **11, main results:** `causal_evidence.tsv` and the folder `genetics/`. " + (", ".join(f"{name}: {count[name]}" for name in CONCLUSIONS if name in count) or "no protein with evidence"), "",
        "## To be written by you", "",
        "- **1 to 3:** title, background and objectives",
        "- **4a to 4e:** where and when the people were recruited, how they were chosen, how the variants, the proteins and the outcome were measured, ethics",
        "- **9b:** was the analysis registered before?",
        "- **10:** people at each step, description of the people, why the two studies are similar enough",
        "- **14 to 17:** key results, limits, meaning, and to whom the results apply",
        "- **18 to 20:** funding, access to the data, conflicts of interest", "",
    ]  # fmt: skip
    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--questions", required=True, help="genetic studies and models of the run (.json)")
    parser.add_argument("--genetics", nargs="+", required=True, help="results of the genetic comparison")
    parser.add_argument("--graded", nargs="*", default=[], help="graded results of the models")
    parser.add_argument("--mediation", nargs="*", default=[], help="results of the mediation")
    parser.add_argument("--regions", nargs="*", default=[], help="places in the genome that change the proteins of this study")
    parser.add_argument("--context", help="information about the proteins")
    args = parser.parse_args()

    with open(args.questions, encoding="utf-8") as handle:
        questions = json.load(handle)
    traits = {model["name"]: model for model in questions["models"]}
    # A mediation model belongs to an outcome if its last step is the trait of the model of this outcome
    on_the_way = {}
    mediation = read(args.mediation)
    for row in mediation.to_dict("records") if "on_the_way" in mediation else ():
        model = traits[row["model"]]
        if row["on_the_way"] == "possible":
            on_the_way.setdefault((model["mediation"]["outcome"], row["uniprot"]), []).append(model["trait"])
    own, changed = {}, set()
    regions = read(args.regions)
    if len(regions):
        for uniprot, part in regions.groupby("uniprot"):
            own[uniprot] = ", ".join(sorted(set(part["type"])))
        changed = set(regions.loc[regions["protein_changed"] == "yes", "uniprot"])
    context = read([args.context]) if args.context else pd.DataFrame()
    drugs = dict(zip(context["uniprot"], context["drug_target"], strict=True)) if "drug_target" in context else {}

    genetics, graded = read(args.genetics), read(args.graded)
    rows, states = [], []
    for study in questions["genetics"]:
        study["trait"] = traits.get(study.get("model"), {}).get("trait")
        found = one_outcome(study, genetics, graded, on_the_way, own, changed, drugs)
        rows += found[0]
        states += found[1]
    table = pd.DataFrame(rows, columns=COLUMNS)
    order = {name: position for position, name in enumerate(CONCLUSIONS)}
    table = table.assign(order=table["conclusion"].map(order), least=table[["genetic_fdr", "observed_fdr"]].astype(float).min(axis=1)).sort_values(["order", "least", "uniprot"], kind="stable").drop(columns=["order", "least"])
    write_tsv(table, "causal_evidence.tsv")
    write_tsv(pd.DataFrame(states, columns=["outcome", "protein_study", "uniprot", "assay", "assumption", "state", "detail"]), "causal_assumptions.tsv")
    with open("strobe_mr.md", "w", encoding="utf-8") as handle:
        handle.write(strobe(questions["genetics"], table))
    print(", ".join(f"{name}: {n}" for name, n in table["conclusion"].value_counts().items()) or "no protein with evidence", file=sys.stderr)


run(main)
