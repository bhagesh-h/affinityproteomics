#!/usr/bin/env python3
"""Draft of the sample table (SDRF) that PRIDE asks for when affinity proteomics data are submitted.

One row for each measured sample and file, control wells included. The columns and terms are those of
the templates 'affinity-proteomics' and 'human' of SDRF-Proteomics 2.0.0. What the pipeline does not know
is written as 'not available', and has to be filled in by the authors.
"""

import argparse
import re
import sys

import pandas as pd
from npx_common import run, write_tsv

UNKNOWN, NONE = "not available", "not applicable"
FLUIDS = {"plasma": "blood plasma", "serum": "blood serum", "csf": "cerebrospinal fluid"}
# Names of the PRIDE ontology. Products without a term of their own get the next more general one
PLATFORMS = {
    "target48": "Olink Target", "target96": "Olink Target 96", "flex": "Olink platform", "focus": "Olink platform", "explore384": "Olink Explore 384", "explore1536": "Olink Explore 1536",
    "explore3072": "Olink Explore 3072/384", "explore_ht": "Olink Explore HT", "reveal": "Olink Reveal", "somascan5k": "SomaScan 5K", "somascan7k": "SomaScan 7K", "somascan11k": "SomaScan 11K", "nulisa": "NULISAseq",
}  # fmt: skip
TYPES = {"SAMPLE": "study sample", "NEGATIVE_CONTROL": "negative control", "PLATE_CONTROL": "plate control", "SAMPLE_CONTROL": "quality control sample"}
SEX = {"female": "female", "f": "female", "male": "male", "m": "male"}
COLUMNS = {
    "source name": "source", "characteristics[organism]": "organism", "characteristics[organism part]": "part", "characteristics[disease]": "disease", "characteristics[age]": "age", "characteristics[sex]": "sex",
    "characteristics[individual]": "person", "characteristics[sample type]": "type", "characteristics[sample matrix]": "matrix",
}  # fmt: skip


def one_age(text):
    """'45' and '45.5' as '45Y' and '45Y6M', '40-49' as '40Y-49Y', and '80+' as '>=80Y'."""
    text = str(text).strip()
    if re.fullmatch(r"\d+(?:\.\d+)?", text):
        years, months = divmod(round(float(text) * 12), 12)
        return f"{years}Y{months}M" if months else f"{years}Y"
    if match := re.fullmatch(r"(\d+)\s*(?:-|to|–)\s*(\d+)", text):
        return f"{match[1]}Y-{match[2]}Y"
    if match := re.fullmatch(r"(?:>=\s*(\d+)|(\d+)\s*\+)", text):
        return f">={match[1] or match[2]}Y"
    return UNKNOWN


def filled(series, empty=UNKNOWN):
    """Text without empty cells, tabs and spaces at the ends."""
    text = series.astype("string").str.replace(r"\s+", " ", regex=True).str.strip()
    return text.mask(text.isna() | (text == ""), empty).astype(object)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", required=True, help="harmonised values of one dataset (.parquet)")
    parser.add_argument("--samples", help="matched sample table")
    parser.add_argument("--traits", nargs="*", default=[], help="columns of the sample table that were studied")
    parser.add_argument("--product", required=True)
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--pipeline_version", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    columns = ["sample_id", "sample_uid", "sample_type", "plate_id", "platform", "panel", "unit", "normalization", "source_file"]
    values = pd.read_parquet(args.npx, columns=columns).drop_duplicates()
    joined = {name: lambda one: "; ".join(sorted({str(text) for text in one.dropna()})) for name in ("panel", "unit", "normalization")}
    table = values.groupby(["sample_uid", "source_file"], sort=False).agg({"sample_id": "first", "sample_type": "first", "plate_id": "first", "platform": "first", **joined}).reset_index()
    study = table["sample_type"] == "SAMPLE"
    people = pd.read_csv(args.samples, sep="\t", dtype=str, keep_default_na=False).drop_duplicates("sample_id") if args.samples else pd.DataFrame({"sample_id": []}, dtype=str)
    # Control wells can have the ID of a person by accident, and never have traits
    known = table[["sample_id"]].where(study).merge(people, on="sample_id", how="left")
    given = lambda name: filled(known[name]) if name in known else pd.Series(UNKNOWN, index=table.index, dtype=object)  # noqa: E731

    fluid = FLUIDS.get(args.matrix.split("_")[0], UNKNOWN)
    parts = {
        "source": table["sample_id"], "organism": pd.Series("homo sapiens", index=table.index), "part": pd.Series(fluid, index=table.index), "disease": given("disease"), "age": given("age").map(one_age),
        "sex": given("reported_sex").str.lower().map(SEX).fillna(UNKNOWN), "person": given("subject_id"), "type": table["sample_type"].map(TYPES).fillna("study sample"), "matrix": pd.Series(fluid, index=table.index),
    }  # fmt: skip
    # A control well has no person. The rules do not allow 'not applicable' for the age
    for name in ("organism", "part", "disease", "sex", "person", "matrix"):
        parts[name] = parts[name].where(study, NONE)
    draft = [(title, parts[name]) for title, name in COLUMNS.items()]
    done = {"disease", "age", "reported_sex", "subject_id"}
    traits = [name for name in dict.fromkeys(args.traits) if name in known]
    draft += [(f"characteristics[{name}]", given(name).where(study, NONE)) for name in traits if name not in done]
    platform = table["platform"].iloc[0]
    several = table["source_file"].nunique() > 1
    draft += [
        ("assay name", table["sample_uid"] + ("::" + table["source_file"] if several else "")),
        ("technology type", pd.Series(f"protein expression profiling by {'aptamer' if platform == 'somascan' else 'antibody'} array", index=table.index)),
        ("comment[technical replicate]", table.groupby("sample_id").cumcount() + 1),
        ("comment[data file]", table["source_file"]),
        ("comment[platform]", pd.Series(PLATFORMS[args.product], index=table.index)),
        ("comment[panel name]", filled(table["panel"])),
        ("comment[quantification unit]", filled(table["unit"].str.removeprefix("log2 "))),
        ("comment[plate]", filled(table["plate_id"])),
        ("comment[normalization method]", filled(table["normalization"])),
        ("comment[sdrf version]", pd.Series("v2.0.0", index=table.index)),
        ("comment[sdrf template]", pd.Series("NT=affinity-proteomics;VV=v1.0.0", index=table.index)),
        ("comment[sdrf template]", pd.Series("NT=human;VV=v1.1.0", index=table.index)),
        ("comment[sdrf annotation tool]", pd.Series(f"NT=affinityproteomics;VV=v{args.pipeline_version}", index=table.index)),
    ]
    titles = {"disease": "disease", "age": "age", "reported_sex": "sex", "subject_id": "individual"}
    ready = dict(draft)
    draft += [(f"factor value[{titles.get(name, name)}]", ready[f"characteristics[{titles.get(name, name)}]"]) for name in traits if name != "subject_id"]

    result = pd.concat([column.rename(title).astype(str) for title, column in draft], axis=1)
    write_tsv(result, args.output)
    gaps = [title for title in ("characteristics[organism part]", "characteristics[disease]", "characteristics[age]", "characteristics[sex]") if (result.loc[study, title] == UNKNOWN).any()]
    print(f"{len(result)} rows, {study.sum()} of them samples of the study. To be completed: {', '.join(gaps) or 'nothing'}", file=sys.stderr)


run(main)
