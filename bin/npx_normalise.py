#!/usr/bin/env python3
"""Compares the plates of a dataset and, only if asked for, applies intensity normalisation.

Intensity normalisation moves every assay on every plate to the same median. This is only
correct if the plates have similar people. Otherwise it removes real differences. Three
things are therefore checked:

  - traits of the models: are they spread over the plates as in a random order?
  - size: with few samples on a plate, chance alone moves the median
  - sample controls: the same material on every plate must not move further apart

The shifts come from OlinkAnalyze. They are added to the value and to the limit of
detection, and stay in the column plate_shift, so that every change can be undone.
"""

import argparse
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from npx_common import InputError, examples, log2_values, run, write_parquet, write_tsv

PERMUTATIONS = 9999
P_LIMIT = 0.01
MIN_PEOPLE, MIN_PER_LEVEL = 10, 3
ADVICE = {
    "intensity": "The plates have different people, and intensity normalisation removes a part of their differences. Use plate control normalisation.",
    "vendor": "The export is already intensity normalised, and this may have removed a part of the differences. Ask the laboratory for the export with plate control normalisation.",
    "none": "Differences between plates and differences of this trait are hard to tell apart. Add @plate to the covariates of the model, and read the results with care.",
}


# --- plates and traits -----------------------------------------------------------


def layouts(used):
    """Plate of each sample. Panels with the same samples on the same plates are one layout."""
    found = {}
    for panel, rows in used.groupby("panel", sort=True):
        plate = rows.drop_duplicates(["sample_id", "plate_id"])[["sample_id", "plate_id"]].dropna().sort_values(["sample_id", "plate_id"])
        key = (tuple(plate["sample_id"]), tuple(pd.factorize(plate["plate_id"])[0]))
        found.setdefault(key, (plate, []))[1].append(str(panel))
    return [(plate.reset_index(drop=True), "; ".join(panels)) for plate, panels in found.values()]


def strength(plates, trait, categorical):
    """Link between plate and trait from 0 (none) to 1 (complete): Cramer's V, or the correlation ratio of ranks."""
    n_plates, sizes = plates.max() + 1, np.bincount(plates)
    if categorical:
        levels = np.bincount(trait)
        table = np.bincount(plates * len(levels) + trait, minlength=n_plates * len(levels)).reshape(n_plates, -1)
        chi2 = len(trait) * ((table**2 / np.outer(sizes, levels)).sum() - 1)
        return np.sqrt(max(chi2, 0) / (len(trait) * (min(table.shape) - 1)))
    centred = trait - trait.mean()
    return np.sqrt((np.bincount(plates, weights=centred) ** 2 / sizes).sum() / (centred**2).sum())


def compare(plate, labels, trait, kind):
    """One row of the balance table. People are exchanged at random, not samples, if the trait belongs to the person."""
    rows = plate.assign(trait=plate["sample_id"].map(labels[trait]).replace("", np.nan), person=plate["sample_id"].map(labels["subject_id"])).dropna()
    categorical = kind != "continuous"
    if not categorical:
        rows["trait"] = pd.to_numeric(rows["trait"], errors="coerce").rank()
        rows = rows.dropna()
    personal = (rows.groupby("person")["trait"].nunique() <= 1).all()
    rows["unit"] = rows["person"] if personal else rows["sample_id"]
    rows = rows.drop_duplicates(["unit", "plate_id"])
    units = rows.drop_duplicates("unit")
    result = {"trait": trait, "compared": "people" if personal else "samples", "number": len(units), "plates": rows["plate_id"].nunique()}
    levels = units["trait"].value_counts()
    problem = None
    if result["plates"] < 2:
        problem = "only one plate"
    elif len(units) < MIN_PEOPLE:
        problem = f"fewer than {MIN_PEOPLE} {result['compared']} with a value"
    elif len(levels) < 2:
        problem = "the trait has only one value"
    elif categorical and (levels >= MIN_PER_LEVEL).sum() < 2:
        problem = f"fewer than two groups with {MIN_PER_LEVEL} {result['compared']}"
    if problem:
        return result | {"strength": np.nan, "p_value": np.nan, "result": "not possible", "detail": problem}
    plates = pd.factorize(rows["plate_id"])[0]
    unit, index = pd.factorize(rows["unit"])
    values = units.set_index("unit")["trait"].loc[index]
    values = pd.factorize(values, sort=True)[0] if categorical else values.to_numpy("float64")
    observed, random = strength(plates, values[unit], categorical), np.random.default_rng(1)
    reached = sum(strength(plates, random.permutation(values)[unit], categorical) >= observed - 1e-9 for _ in range(PERMUTATIONS))
    p_value = (1 + reached) / (1 + PERMUTATIONS)
    return result | {"strength": observed, "p_value": p_value, "result": "differs" if p_value < P_LIMIT else "no sign of a difference", "detail": ""}


# --- plates and values -------------------------------------------------------------


def plate_medians(rows, value):
    return value.groupby([rows["feature_id"], rows["plate_id"]]).median().unstack()


def spread(medians):
    """Distance between the highest and the lowest plate, for assays on two plates or more."""
    return (medians.max(axis=1) - medians.min(axis=1)).where(medians.notna().sum(axis=1) > 1)


def explained(rows, value):
    """Percent of the variance between samples that the plate explains (omega squared). About 0 if there is only chance."""
    feature, plate = rows["feature_id"], [rows["feature_id"], rows["plate_id"]]
    n, k = value.groupby(feature).size(), rows.groupby("feature_id")["plate_id"].nunique()
    total = value.groupby(feature).var(ddof=0) * n
    within = ((value - value.groupby(plate).transform("mean")) ** 2).groupby(feature).sum()
    error = within / (n - k).where(n > k)
    return (100 * (total - within - (k - 1) * error) / (total + error)).clip(lower=0).where((k > 1) & (total > 0))


def multiqc(prefix, summary, balance):
    def table(name, title, description, first, rows):
        header = [f"# id: 'npx_{name}'", f"# section_name: '{title}'", f"# description: '{description}'", "# plot_type: 'table'", "# pconfig:", f"#     id: 'npx_{name}_table'", f"#     title: '{title}'", f"#     col1_header: '{first}'", "#     no_violin: true", "#     format: '{:,.2f}'"]  # fmt: skip
        with open(f"{prefix}_{name}_mqc.tsv", "w", encoding="utf-8") as handle:
            handle.write("\n".join([*header, "\t".join([first, *list(rows[0])[1:]])]) + "\n")
            handle.writelines("\t".join("" if value is None or value != value else f"{value:.4g}" if isinstance(value, float) else str(value) for value in row.values()) + "\n" for row in rows)

    table("plates", "Plates", "Differences between plates in NPX, as the median over all assays. The sample controls are the same material on every plate, so their difference is technical. If it grows with the normalisation, do not use the normalisation.", "Dataset", [summary])
    if balance:
        table("plate_balance", "Traits on the plates", "Strength of the link between trait and plate from 0 (none) to 1 (complete), and how often chance gives a link of this size.", "Trait",
              [{"name": f"{row['dataset']}: {row['trait']}" + (f" ({row['panels']})" if sum(other["trait"] == row["trait"] for other in balance) > 1 else ""), "Plates": row["plates"], "Compared": f"{row['number']} {row['compared']}", "Strength": row["strength"], "P value": row["p_value"], "Result": row["result"]} for row in balance])  # fmt: skip


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", required=True, help="values with the column use")
    parser.add_argument("--shifts", help="shift of each assay on each plate from OlinkAnalyze. Without it nothing is changed")
    parser.add_argument("--samples", help="matched sample table of npx_check.py")
    parser.add_argument("--traits", nargs="*", default=[], help="columns of the sample table with their type, for example group:categorical")
    parser.add_argument("--quant_type", choices=["NPX", "QUANT"], default="NPX")
    parser.add_argument("--min_plate_samples", type=int, default=24)
    parser.add_argument("--allow_unrandomised", action="store_true", help="normalise although the traits differ between plates or were not checked")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    data = pd.read_parquet(args.npx).reset_index(drop=True)
    data["plate_shift"] = 0.0
    used = data[data["use"] & data["plate_id"].notna()]
    vendor = "; ".join(sorted(data["normalization"].dropna().astype("str").unique())) or "not stated"

    # --- traits ---
    balance = []
    if args.samples and args.traits:
        labels = pd.read_csv(args.samples, sep="\t", dtype="str", keep_default_na=False).drop_duplicates("sample_id").set_index("sample_id")
        advice = ADVICE["intensity" if args.shifts else "vendor" if "intensity" in vendor.lower() else "none"]
        for plate, panels in layouts(used):
            for name, kind in (trait.rsplit(":", 1) for trait in args.traits):
                row = {"dataset": args.dataset, "panels": panels} | compare(plate, labels, name, kind)
                balance.append(row | {"what_to_do": advice if row["result"] == "differs" else ""})

    # --- values ---
    before = log2_values(used, args.quant_type)
    controls = data[(data["sample_type"] == "SAMPLE_CONTROL") & (data["assay_type"] == "assay") & data["plate_id"].notna()]
    first = used.drop_duplicates("feature_id").set_index("feature_id")
    assays = first[["dataset", "uniprot", "assay", "panel"]].copy()
    counted = used[~used["sample_qc"].isin(["WARN", "FAIL"])]
    sizes = counted.groupby(["feature_id", "plate_id"]).size().unstack()
    placed = used.groupby(["feature_id", "plate_id"]).size().unstack()
    assays["plates"] = placed.notna().sum(axis=1)
    assays["smallest_plate"] = sizes.reindex_like(placed).fillna(0).where(placed.notna()).min(axis=1).astype("int64")
    assays["difference"] = spread(plate_medians(used, before))
    assays["plate_percent"] = explained(used, before)
    assays["control_difference"] = spread(plate_medians(controls, log2_values(controls, args.quant_type)))

    several = assays["plates"] > 1
    if args.shifts:
        if args.quant_type != "NPX":
            raise InputError(f"Dataset '{args.dataset}' has concentrations. Intensity normalisation is for NPX values only.")
        largest = sizes.max()
        relevant = largest[placed.loc[several[several].index].notna().any()] if several.any() else largest.iloc[:0]
        small = relevant[relevant < args.min_plate_samples]
        if len(small):
            raise InputError(
                f"Dataset '{args.dataset}': intensity normalisation needs {args.min_plate_samples} samples on each plate, but these plates have fewer: {examples(f'{plate} ({number:.0f})' for plate, number in small.items())}. "
                "With few samples the median of a plate depends on chance. Use --within_normalisation none, or lower --min_plate_samples."
            )
        doubtful = [f"{row['trait']}: {row['result']}" + (f" ({row['detail']})" if row["detail"] else f" (P = {row['p_value']:.2g})") for row in balance if row["result"] != "no sign of a difference" and row["plates"] > 1]
        if several.any() and not args.allow_unrandomised and (doubtful or not balance):
            raise InputError(
                f"Dataset '{args.dataset}': intensity normalisation needs samples that were randomised over the plates. " + (f"Compared between plates: {'; '.join(sorted(set(doubtful)))}. " if doubtful else "No trait could be compared between plates. ") +
                "It would remove real differences together with the technical ones. Use --within_normalisation none, or --allow_unrandomised_intensity if you know that the order was random."
            )  # fmt: skip
        change = several & (assays["smallest_plate"] >= args.min_plate_samples)
        assays["normalised"] = np.where(change, "yes", "no")
        assays["reason"] = np.select([~several, ~change], ["only one plate", f"fewer than {args.min_plate_samples} samples on a plate"], "")
        shifts = pd.read_parquet(args.shifts).set_index(["feature_id", "plate_id"])["shift"]
        place = pd.MultiIndex.from_frame(data[["feature_id", "plate_id"]])
        data["plate_shift"] = np.where(data["feature_id"].isin(change[change].index), shifts.reindex(place).to_numpy(), 0.0)
        if data.loc[used.index, "plate_shift"].isna().any():
            raise InputError(f"Dataset '{args.dataset}': OlinkAnalyze gave no shift for some assays, although they have enough samples. Please report this.")
        data["plate_shift"] = data["plate_shift"].fillna(0.0)
        data["value"] += data["plate_shift"]
        data["lod"] += data["plate_shift"]
        left = spread(plate_medians(counted, data.loc[counted.index, "value"]))[change[change].index].max()
        if left > 1e-6:
            raise InputError(f"Dataset '{args.dataset}': the plates still differ by {left:.3g} NPX after the normalisation. Please report this.")
        after = data.loc[used.index, "value"]
        assays["difference_after"] = spread(plate_medians(used, after))
        assays["plate_percent_after"] = explained(used, after)
        assays["control_difference_after"] = spread(plate_medians(controls, data.loc[controls.index, "value"]))
    else:
        assays["normalised"], assays["reason"] = "no", ""

    middle = lambda column: float(assays[column].median()) if column in assays else np.nan  # noqa: E731
    differs = sorted({row["trait"] for row in balance if row["result"] == "differs"})
    verdict = "no traits given" if not balance else f"differ: {', '.join(differs)}" if differs else "not possible" if all(row["result"] == "not possible" for row in balance) else "no sign of a difference"
    summary = {
        "Dataset": args.dataset, "Normalisation of the export": vendor, "Applied here": "intensity" if args.shifts else "none", "Plates": int(used["plate_id"].nunique()), "Assays on several plates": int(several.sum()),
        "Normalised assays": int((assays["normalised"] == "yes").sum()), "Difference between plates": middle("difference"), "After": middle("difference_after"),
        "Difference of the controls": middle("control_difference"), "Controls after": middle("control_difference_after"), "Traits on the plates": verdict,
    }  # fmt: skip

    schema = pq.read_schema(args.npx).remove_metadata().append(pa.field("plate_shift", pa.float64()))
    write_parquet(data, f"{args.prefix}.parquet", schema)
    columns = ["dataset", "feature_id", "uniprot", "assay", "panel", "plates", "smallest_plate", "normalised", "reason", "difference", "difference_after", "plate_percent", "plate_percent_after", "control_difference", "control_difference_after"]
    write_tsv(assays.reset_index().reindex(columns=columns), f"{args.prefix}_plate_effects.tsv")
    write_tsv(pd.DataFrame(balance, columns=["dataset", "panels", "trait", "compared", "number", "plates", "strength", "p_value", "result", "detail", "what_to_do"]), f"{args.prefix}_plate_balance.tsv")
    multiqc(args.prefix, summary, balance)
    print(f"{args.dataset}: {summary['Plates']} plates, normalised assays: {summary['Normalised assays']}, traits on the plates: {verdict}", file=sys.stderr)
    if args.shifts and summary["Controls after"] > summary["Difference of the controls"]:
        print(f"Warning: the sample controls of {args.dataset} are further apart after the normalisation than before.", file=sys.stderr)


run(main)
