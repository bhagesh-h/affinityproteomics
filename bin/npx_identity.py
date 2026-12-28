#!/usr/bin/env python3
"""Does a sample belong to the person it is labelled with, and was it handled well?

  sex         proteins of testis, epididymis and prostate against the reported sex
  person      similarity to the other samples of the same person, to find swapped samples
  haemolysis  proteins of red blood cells

Every check first tests whether it can work with this dataset. If not, it says why and the
columns stay empty. Nothing is removed. Findings go to a table joined with the other checks.
"""

import argparse
import sys

import numpy as np
import pandas as pd
import yaml
from npx_common import flag_table, run, write_tsv

MIN_PER_SEX = 5
MIN_AGE = 14  # before puberty boys have as little of these proteins as girls (PRIDE PAD000061)
MIN_SEPARATION = 3  # distance between women and men in SD
MIN_PEOPLE = 5  # with at least two samples
MIN_ASSAYS = 10
MIN_REPEATABILITY = 0.3  # share of the variance of an assay that is between people
MIN_RED_CELL_MARKERS = 3
MIN_SAMPLES = 10


def spread(values):
    """Standard deviation from the median absolute deviation, so that wrong labels have little influence."""
    return 1.4826 * (values - values.median()).abs().median()


def sample_matrix(samples):
    """Samples x assays. A sample ID that was measured twice stays two samples."""
    repeated = samples.duplicated(["sample_id", "feature_id"], keep=False)
    twice = samples["sample_id"].isin(samples.loc[repeated, "sample_id"])
    samples = samples.assign(measured=samples["sample_id"].where(~twice, samples["sample_uid"]), plate=samples["plate_id"].where(twice))
    names = samples.drop_duplicates("measured").set_index("measured")[["sample_id", "plate"]].rename(columns={"plate": "plate_id"})
    good = samples[samples["sample_qc"] != "FAIL"]
    matrix = good.pivot_table(index="measured", columns="feature_id", values="value").reindex(names.index)
    return matrix, names


def protein_columns(samples, wanted):
    """Assays of the wanted proteins, as feature_id -> UniProt ID."""
    assays = samples.drop_duplicates("feature_id").set_index("feature_id")["uniprot"]
    return assays[assays.isin(wanted)]


def sex_check(matrix, samples, reported, markers, age=None):
    result = pd.DataFrame({"sex_score": np.nan, "sex_check": ""}, index=matrix.index)
    columns = protein_columns(samples, markers)
    if columns.empty:
        return result, "no", "the panel has none of the marker proteins"
    if reported is None:
        return result, "no", "the sample table has no column reported_sex"
    young = pd.Series(False, index=reported.index) if age is None else pd.to_numeric(age, errors="coerce") < MIN_AGE
    known = reported.isin(["male", "female"]) & ~young
    counts = reported[known].value_counts()
    if counts.reindex(["male", "female"], fill_value=0).min() < MIN_PER_SEX:
        return result, "no", f"needs at least {MIN_PER_SEX} women and {MIN_PER_SEX} men{f' of {MIN_AGE} years and older' if young.any() else ''}"
    values = matrix.loc[~young, columns.index]
    score = ((values - values.mean()) / values.std().replace(0, np.nan)).mean(axis=1)
    men, women = score[known & (reported == "male")], score[known & (reported == "female")]
    width = np.sqrt((spread(men) ** 2 + spread(women) ** 2) / 2)
    separation = (men.median() - women.median()) / width if width > 0 else 0
    if separation < MIN_SEPARATION:
        return result, "no", f"the marker proteins do not separate women and men in this dataset (distance {separation:.1f} SD, needed {MIN_SEPARATION})"
    # 0 is the middle, -1 the typical woman, +1 the typical man
    middle = (men.median() + women.median()) / 2
    result["sex_score"] = (score - middle) / ((men.median() - women.median()) / 2)
    side = np.sign(result["sex_score"]) * reported.map({"male": 1, "female": -1})
    clear = result["sex_score"].abs() >= 0.5
    checked = known & result["sex_score"].notna()
    result.loc[checked, "sex_check"] = np.where(~clear[checked], "unclear", np.where(side[checked] > 0, "agrees", "disagrees"))
    result.loc[young, "sex_check"] = "too young"
    note = f", {young.sum()} samples of people below {MIN_AGE} years are not checked" if young.any() else ""
    if age is None:
        note = f". The sample table has no column age. If it has children, boys below {MIN_AGE} years are flagged without a reason"
    return result, "yes", f"{len(columns)} assays, distance between women and men {separation:.1f} SD{note}"


def repeatability(values, person):
    """Share of the variance of each assay that is between people (intraclass correlation)."""
    groups = values.groupby(person)
    size = groups.size()
    people, total = len(size), len(values)
    between = ((groups.mean() - values.mean()) ** 2).mul(size, axis=0).sum() / (people - 1)
    within = ((values - groups.transform("mean")) ** 2).sum() / (total - people)
    typical = (total - (size**2).sum() / total) / (people - 1)
    return (between - within) / (between + (typical - 1) * within)


def person_check(matrix, person):
    columns = ["samples_of_person", "correlation_with_person", "closest_other_person", "correlation_with_other", "person_check"]
    result = pd.DataFrame(index=matrix.index, columns=columns, dtype="object")
    if person is None:
        return result, "no", "needs a sample table with subject_id"
    person = person.replace("", np.nan).dropna()
    repeated = person.value_counts()
    result["samples_of_person"] = person.reindex(matrix.index).map(repeated)
    if (repeated >= 2).sum() < MIN_PEOPLE:
        return result, "no", f"needs at least {MIN_PEOPLE} people with two or more samples"
    values = matrix.loc[matrix.index.isin(person.index)]
    values = values.loc[:, values.notna().mean() >= 0.8]
    values = values[values.notna().mean(axis=1) >= 0.5]
    values = values.fillna(values.median())
    person = person.reindex(values.index)
    several = person.isin(repeated.index[repeated >= 2])
    share = repeatability(values[several], person[several])
    values = values[share.index[share >= MIN_REPEATABILITY]]
    values = values.loc[:, values.std() > 1e-9]
    if values.shape[1] < MIN_ASSAYS:
        return result, "no", f"fewer than {MIN_ASSAYS} assays differ more between people than within a person"
    similar = np.corrcoef(((values - values.mean()) / values.std()).to_numpy())
    np.fill_diagonal(similar, np.nan)
    # Best match with any sample of a person. An average would be pulled down by a swapped partner
    best = pd.DataFrame(similar, index=values.index).T.groupby(person.to_numpy()).max().T
    own = pd.Series([best.at[sample, person[sample]] for sample in best.index], index=best.index)
    others = best.mask(np.equal.outer(person.to_numpy(), best.columns.to_numpy()))
    other = others.max(axis=1)
    result.loc[best.index, "correlation_with_person"] = own
    result.loc[best.index, "correlation_with_other"] = other
    result.loc[best.index, "closest_other_person"] = others.idxmax(axis=1)
    # Swapped: as similar to someone else as samples of one person are (all but the lowest tenth),
    # and as different from the own person as strangers usually are. A person with one sample has
    # nothing to compare with, so the limit is higher. Tested with swaps in PRIDE PAD000041
    usual_own, usual_other = own.median(), other.median()
    stranger = own <= usual_other
    matches = (stranger & (other > usual_other) & (other >= own.quantile(0.1))) | (own.isna() & (other >= own.quantile(0.75)))
    result.loc[best.index, "person_check"] = np.where(matches, "matches another person", np.where(own.isna(), "one sample only", np.where(stranger, "unclear", "agrees")))
    if usual_own <= usual_other:
        result[columns[1:]] = np.nan
        return result, "no", "samples of one person are not more similar than samples of different people"
    return result, "yes", f"{values.shape[1]} assays, usual correlation {usual_own:.2f} within a person and {usual_other:.2f} with the closest other person"


def haemolysis_check(matrix, samples, markers):
    result = pd.DataFrame({"red_cell_score": np.nan, "red_cell_distance": np.nan}, index=matrix.index)
    columns = protein_columns(samples, markers)
    # A protein that is mostly below its limit of detection would only add noise
    known = samples[samples["feature_id"].isin(columns.index) & samples["below_lod"].notna()]
    hidden = known["below_lod"].astype("bool").groupby(known["feature_id"]).mean()
    columns = columns.drop(hidden.index[hidden > 0.5])
    if columns.nunique() < MIN_RED_CELL_MARKERS:
        return result, "no", f"needs at least {MIN_RED_CELL_MARKERS} detected red cell proteins, found {columns.nunique()}"
    if len(matrix) < MIN_SAMPLES:
        return result, "no", f"needs at least {MIN_SAMPLES} samples"
    values = matrix[columns.index]
    score = (values - values.median()).mean(axis=1)
    result["red_cell_score"] = score
    width = spread(score)
    result["red_cell_distance"] = (score - score.median()) / width if width > 0 else np.nan
    return result, "yes", f"{len(columns)} assays"


def multiqc(prefix, dataset, checks):
    header = [
        "# id: 'npx_identity'", "# section_name: 'Sample identity'",
        "# description: 'Does a sample fit the reported sex and the other samples of the same person, and does it contain proteins of broken red blood cells? "
        "The column Reason says why a check was not possible.'",
        "# plot_type: 'table'", "# pconfig:", "#     id: 'npx_identity_table'", "#     title: 'Sample identity'", "#     col1_header: 'Check'", "#     no_violin: true",
        "#     format: '{:,.0f}'",
    ]  # fmt: skip
    with open(f"{prefix}_identity_mqc.tsv", "w", encoding="utf-8") as handle:
        handle.write("\n".join(header) + "\nCheck\tPossible\tSamples flagged\tReason or basis\n")
        for row in checks.itertuples():
            handle.write(f"{dataset}: {row.check}\t{row.possible}\t{row.flagged if row.possible == 'yes' else ''}\t{row.detail}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", required=True, help="values with the column below_lod")
    parser.add_argument("--samples", help="matched sample table of npx_check.py")
    parser.add_argument("--markers", required=True, help="proteins used by the checks (.yml)")
    parser.add_argument("--outlier_sd", type=float, default=3, help="limit of the red cell score in robust standard deviations")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    with open(args.markers, encoding="utf-8") as handle:
        markers = yaml.safe_load(handle)
    data = pd.read_parquet(args.npx)
    samples = data[(data["assay_type"] == "assay") & (data["sample_type"] == "SAMPLE")].copy()
    matrix, table = sample_matrix(samples)

    reported = person = age = None
    if args.samples:
        labels = pd.read_csv(args.samples, sep="\t", dtype="str", keep_default_na=False).drop_duplicates("sample_id").set_index("sample_id")
        if "reported_sex" in labels:
            reported = table["sample_id"].map(labels["reported_sex"])
        if "age" in labels:
            age = table["sample_id"].map(labels["age"])
        person = table["sample_id"].map(labels["subject_id"])
        table["subject_id"] = person

    sex, *sex_state = sex_check(matrix, samples, reported, markers["male"], age)
    people, *people_state = person_check(matrix, person)
    red, *red_state = haemolysis_check(matrix, samples, markers["red_cells"])
    table = table.join(sex).join(people).join(red)
    numbers = ["samples_of_person", "correlation_with_person", "correlation_with_other"]
    table[numbers] = table[numbers].astype("float64")
    table.insert(0, "dataset", args.dataset)

    def flags_of(rows, rule, value, limit):
        return [
            {"dataset": args.dataset, "level": "sample", "sample_id": row.sample_id, "plate_id": row.plate_id, "rule": rule, "value": value(row), "limit": limit}
            for row in rows.itertuples()
        ]  # fmt: skip

    # A red cell score of 1 NPX means about twice the usual amount. Less is not worth a flag, even in a very even dataset
    broken = table[(table["red_cell_distance"] > args.outlier_sd) & (table["red_cell_score"] >= 1)]
    found = {
        "reported sex": flags_of(table[table["sex_check"] == "disagrees"], "sex_disagrees", lambda row: f"{row.sex_score:.3g}", "0"),
        "same person": flags_of(table[table["person_check"] == "matches another person"], "matches_another_person", lambda row: f"{row.correlation_with_other:.3g}", None),
        "haemolysis": flags_of(broken, "red_cell_proteins", lambda row: f"{row.red_cell_distance:.3g}", f"{args.outlier_sd:g}"),
    }
    states = dict(zip(found, (sex_state, people_state, red_state), strict=True))
    checks = pd.DataFrame([{"dataset": args.dataset, "check": name, "possible": states[name][0], "flagged": len(rows), "detail": states[name][1]} for name, rows in found.items()])

    write_tsv(table, f"{args.prefix}_identity.tsv")
    write_tsv(checks, f"{args.prefix}_identity_checks.tsv")
    write_tsv(flag_table([row for rows in found.values() for row in rows]), f"{args.prefix}_identity_flags.tsv")
    multiqc(args.prefix, args.dataset, checks)
    for row in checks.itertuples():
        print(f"{args.dataset}, {row.check}: {f'{row.flagged} flagged' if row.possible == 'yes' else 'not possible'}, {row.detail}", file=sys.stderr)


run(main)
