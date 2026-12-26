#!/usr/bin/env python3
"""One number per sample for each gene set: the mean of the standardised values of its measured proteins.
Published linear models are applied as well: the weighted sum of their proteins.

Two kinds of sets are kept apart. Sets that the user chose before looking at the data can be
tested with the models. Sets that were found with the same data are only shown: a new test of
them would always look good.

A published model fits only the platform and the products it was made for, and only if nearly
all of its proteins were measured.
"""

import argparse
import re
import sys

import numpy as np
import pandas as pd
from npx_common import InputError, read_table, run, write_tsv

COLUMNS = ["dataset", "sample_id", "sample_type", "assay_type", "feature_id", "uniprot", "assay", "panel", "plate_id", "value", "unit", "below_lod", "lod", "use"]

# Below this part of measured proteins the table warns. The gene set tests use the same limit
MIN_SHARE = 0.1


def read_gmt(paths):
    sets = {}
    for path in sorted(paths):
        with open(path, encoding="utf-8") as handle:
            for line in handle:
                name, _, *members = line.rstrip("\r\n").split("\t")
                members = {one.strip() for one in members if one.strip()}
                if name and members:
                    sets[name] = members
    return sets


def score(values, features, members):
    """Scores of all samples and the number of measured proteins of one set."""
    # A protein complex has several names and counts once
    own = features[[any(not members.isdisjoint(re.split("[_;, ]+", name)) for name in names) for names in zip(features["uniprot"], features["assay"], strict=True)]]
    table = values.loc[own.index]
    # A sample needs a value for at least half of the measured proteins
    total = table.mean().where(table.notna().mean() >= 0.5)
    return (total - total.mean()) / total.std(), len(own)


def best_assays(features):
    """The assay for each UniProt ID. The table is sorted, the best assay comes first."""
    best = {}
    for feature, names in features["uniprot"].items():
        for name in filter(None, re.split("[_;, ]+", str(names))):
            best.setdefault(name, feature)
    return best


def names_in(model, column):
    return sorted({name.strip().lower() for name in str(model[column].iloc[0]).split(",") if name.strip()}) if column in model else []


def assays_of(model, features):
    """The assay for each protein of a published model: by its assay ID, its UniProt ID or its name, whatever the table gives."""
    given = {name: (model[name] if name in model else pd.Series("", index=model.index)).str.strip() for name in ("feature_id", "uniprot", "assay")}
    # SomaScan adds the version of the reagent to its ID, for example 10000-28_3
    # The best assay comes first, so the reversed order lets it win
    order = features.iloc[::-1]
    ids = {str(feature).split("_")[0]: feature for feature in order.index} | {feature: feature for feature in order.index}
    names = {str(name).upper(): feature for feature, name in order["assay"].items()}
    found = given["feature_id"].map(ids)
    found = found.fillna(given["uniprot"].map(best_assays(features)).where(given["feature_id"] == ""))
    return found.fillna(given["assay"].str.upper().map(names).where((given["feature_id"] == "") & (given["uniprot"] == "")))


def variables(samples):
    """Age and sex of the samples as numbers, for models that need them besides the proteins."""
    age = pd.to_numeric(samples["age"], errors="coerce") if "age" in samples else None
    sex = samples["reported_sex"].str.lower().map({"female": 1, "f": 1, "male": 0, "m": 0}) if "reported_sex" in samples else None
    return {"@age": age, "@female": sex}


def reason_against(model, platform, product, share, min_share):
    """Why a published model cannot be used here, or an empty text."""
    if platform not in names_in(model, "platform"):
        return f"no, made for {', '.join(names_in(model, 'platform'))}, but the values come from {platform}"
    products = names_in(model, "product")
    if products and product not in products:
        return f"no, made for {', '.join(products)}, but the values come from {product or 'several products'}"
    if share < min_share:
        return f"no, {100 * share:.0f}% of the proteins of the model were measured, {100 * min_share:.0f}% are needed"
    return ""


def published_score(model, values, min_share):
    """Weighted sum of the measured proteins, and where the scaling comes from.

    A sample needs the values that carry most of the weight. The few others are set to the mean of the study, which changes nothing between samples.
    """
    table = values.loc[model["found"]].to_numpy(dtype="float64")
    coefficient = model["coefficient"].to_numpy()[:, None]
    measured = ~np.isnan(table)
    enough = (measured * abs(coefficient)).sum(axis=0) >= min_share * abs(coefficient).sum()
    average = np.nanmean(table, axis=1)[:, None]
    table = np.where(measured, table, average)
    numbers = {name: pd.to_numeric(model[name], errors="coerce") for name in ("mean", "sd") if name in model}
    own = len(numbers) == 2 and all(column.notna().all() for column in numbers.values()) and (numbers["sd"] > 0).all()
    center, spread = (numbers["mean"].to_numpy()[:, None], numbers["sd"].to_numpy()[:, None]) if own else (average, table.std(axis=1, ddof=1, keepdims=True))
    # A protein with the same value in all samples adds nothing if it is scaled with this study
    scaled = np.divide(table - center, spread, out=np.zeros_like(table), where=spread > 0)
    start = pd.to_numeric(model["intercept"], errors="coerce").fillna(0).iloc[0] if "intercept" in model else 0
    total = np.where(enough, (scaled * coefficient).sum(axis=0) + start, np.nan)
    return pd.Series(total, index=values.columns), "scaled with the publication" if own else "scaled with this study, so only comparable within it"


def without_age(estimate, age):
    """What is left of an estimated age after the line through the real ages. The plain difference depends on the age itself."""
    both = estimate.notna() & age.notna()
    if both.sum() < 10 or age[both].nunique() < 3:
        return None
    slope, start = np.polyfit(age[both], estimate[both], 1)
    return estimate - (start + slope * age)


def published(args, raw, features, samples):
    """Rows of the summary and the scores of the published models."""
    tables = [read_table(path) for path in sorted(args.models)]
    twice = sorted(name for name, n in pd.concat([table["score"].drop_duplicates() for table in tables]).value_counts().items() if n > 1)
    if twice:
        raise InputError(f"These scores are in more than one table: {', '.join(twice)}. If --score_models has the weights of --aging_clocks, use only one of them.")
    # A table can lack optional columns that another one has
    models = pd.concat(tables, ignore_index=True).fillna("")
    models["coefficient"] = pd.to_numeric(models["coefficient"])
    models["found"] = assays_of(models, features)
    others = variables(samples)
    below = pd.to_numeric(features["percent_below_lod"], errors="coerce")
    rows, scores = [], {}
    for name, model in models.groupby("score", sort=True):
        # A score can have one set of numbers for each product
        if "product" in model:
            groups = [part for _, part in model.groupby("product", sort=True)]
            model = next((part for part in groups if args.product in names_in(part, "product")), groups[0])
        term = model["uniprot"].str.strip() if "uniprot" in model else pd.Series("", index=model.index)
        extra = model[term.str.startswith("@")]
        model = model.drop(extra.index)
        found = model.dropna(subset=["found"])
        row = {"set": name, "origin": "published", "measured": len(found), "total": len(model), "source": model["source"].iloc[0]}
        reason = reason_against(model, args.platform, args.product, len(found) / len(model), args.min_share)
        missing = [one for one in term[extra.index] if others.get(one) is None]
        if not reason and missing:
            reason = f"no, the sample table needs the column {' and '.join({'@age': 'age', '@female': 'reported_sex'}.get(one, one) for one in missing)}"
        if not reason:
            scores[name], row["scaling"] = published_score(found, raw, args.min_share)
            for one, coefficient in zip(term[extra.index], extra["coefficient"], strict=True):
                scores[name] = scores[name] + others[one] * coefficient
            weight = found["coefficient"].abs()
            row["percent_weight_below_lod"] = 100 * weight[(found["found"].map(below) > 50).to_numpy()].sum() / weight.sum()
            if names_in(model, "predicts") == ["age"]:
                gap = without_age(scores[name], pd.to_numeric(samples["age"], errors="coerce")) if "age" in samples else None
                row["scaling"] += "" if gap is not None else "; no age gap, because the sample table has too few values in a column 'age'"
                if gap is not None:
                    scores[f"{name} (age gap)"] = gap
        rows.append(row | {"scored": reason or "yes"})
    return rows, scores


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--matrix", required=True)
    parser.add_argument("--features", required=True)
    parser.add_argument("--samples", required=True)
    parser.add_argument("--chosen", nargs="*", default=[], help="GMT files with sets that were chosen before")
    parser.add_argument("--collections", nargs="*", default=[], help="GMT files of the gene set tests")
    parser.add_argument("--gene_sets", nargs="*", default=[], help="results of the gene set tests")
    parser.add_argument("--models", nargs="*", default=[], help="tables of published linear models, one row for each score and protein")
    parser.add_argument("--platform", default="olink")
    parser.add_argument("--product", default="")
    parser.add_argument("--min_share", type=float, default=0.9, help="part of the proteins of a published model that must be measured")
    parser.add_argument("--min_measured", type=int, default=3)
    parser.add_argument("--max_found", type=int, default=20)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    values = pd.read_csv(args.matrix, sep="\t", dtype={"feature_id": "str"}, index_col="feature_id")
    features = pd.read_csv(args.features, sep="\t", dtype={"feature_id": "str"}, index_col="feature_id")
    samples = pd.read_csv(args.samples, sep="\t", dtype="str", keep_default_na=False).set_index("sample").loc[values.columns]
    # One assay per protein, the one with the fewest values below the limit of detection
    features = features.assign(order=np.arange(len(features))).sort_values(["percent_below_lod", "order"], na_position="last")
    every = features[features.index.isin(values.index[values.notna().any(axis=1)])]
    features = features.drop_duplicates("uniprot")
    raw, spread = values, values.std(axis=1)
    values = values.sub(values.mean(axis=1), axis=0).div(spread.where(spread > 0), axis=0)
    features = features[features.index.isin(values.index[spread > 0])]

    wanted = [(name, "chosen_before", members) for name, members in read_gmt(args.chosen).items()]
    if args.chosen and not wanted:
        raise InputError("The file of --score_sets has no gene set. It needs one set per line: name, description and proteins, separated by tabs")
    if args.gene_sets:
        found = pd.concat([pd.read_csv(path, sep="\t") for path in sorted(args.gene_sets)], ignore_index=True)
        found = found[found["representative"] == "yes"].sort_values("fdr", kind="stable").drop_duplicates("set").head(args.max_found) if "representative" in found else found.iloc[:0]
        known = read_gmt(args.collections)
        # A set that was chosen before keeps its place there and is not listed twice
        chosen = {name for name, _, _ in wanted}
        wanted += [(name, "found_in_this_data", known[name]) for name in found.get("set", []) if name in known and name not in chosen]
    sets, scores, long = [], [], []
    about = samples[["dataset", "sample_id"]]

    def for_models(name, one, panel, unit):
        return about.assign(sample_type="SAMPLE", assay_type="assay", feature_id=name, uniprot=name, assay=name, panel=panel, plate_id=samples["plate"], value=one, unit=unit, below_lod=pd.array([pd.NA] * len(about), dtype="boolean"), lod=np.nan, use=one.notna())

    if args.models:
        sets, found_scores = published(args, raw, every, samples)
        for name, one in found_scores.items():
            scores.append(about.assign(set=name, origin="published", score=one).rename_axis("sample").reset_index())
            long.append(for_models(name, one, "published scores", "score"))
    for name, origin, members in wanted:
        one, measured = score(values, features, members) if len(members) else (None, 0)
        ready = measured >= args.min_measured
        share = measured / max(len(members), 1)
        answer = f"no, fewer than {args.min_measured} proteins were measured" if not ready else "yes" if share >= MIN_SHARE else f"yes, but it stands for only {100 * share:.0f}% of the set"
        sets.append({"set": name, "origin": origin, "measured": measured, "total": len(members), "scored": answer})
        if not ready:
            continue
        scores.append(about.assign(set=name, origin=origin, score=one).rename_axis("sample").reset_index())
        if origin == "chosen_before":
            long.append(for_models(name, one, "gene set scores", "SD"))
    write_tsv(pd.DataFrame(sets, columns=["set", "origin", "measured", "total", "scored", "source", "scaling", "percent_weight_below_lod"]), f"{args.prefix}_scored_sets.tsv")
    write_tsv(pd.concat(scores) if scores else pd.DataFrame(columns=["sample", "dataset", "sample_id", "set", "origin", "score"]), f"{args.prefix}_scores.tsv")
    if long:
        pd.concat(long)[COLUMNS].reset_index(drop=True).to_parquet(f"{args.prefix}_scores.parquet", index=False)
    print(f"{args.prefix}: {len(scores)} scores for {len(sets)} sets and published models", file=sys.stderr)


run(main)
