#!/usr/bin/env python3
"""Joins connected datasets and measures how well the bridging worked.

The shifts come from OlinkAnalyze, or from the BAMBOO method for datasets of one product. To test them, half of the bridge samples is used to
calculate the shift, and the other half shows how large the remaining difference is. This
is repeated with different halves. A bridge sample is the same material twice, so only the
measurement in the reference is used in the analysis.
"""

import argparse
import sys

import npx_bamboo
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from npx_common import examples, run, write_parquet, write_tsv

SPLITS = 50
MAX_OFFSET, MIN_CORRELATION = 0.3, 0.5


def matrix(data, dataset, samples, features, column="value"):
    """Values of the bridge samples: one row per assay, one column per bridge sample."""
    rows = data[(data["dataset"] == dataset) & data["use"] & data["sample_id"].isin(samples)]
    return rows.assign(chosen=rows[column].astype("float64")).pivot_table(index="feature_id", columns="sample_id", values="chosen").reindex(index=features, columns=samples).to_numpy("float64")


def correlation(first, second):
    """Spearman correlation of each row, from pairs without a missing value."""
    gap = np.isnan(first) | np.isnan(second)
    ranks = [pd.DataFrame(np.where(gap, np.nan, values)).rank(axis=1).to_numpy() for values in (first, second)]
    ranks = [values - np.nanmean(values, axis=1, keepdims=True) for values in ranks]
    size = np.sqrt(np.nansum(ranks[0] ** 2, axis=1) * np.nansum(ranks[1] ** 2, axis=1))
    return np.where((size > 0) & ((~gap).sum(axis=1) >= 5), np.nansum(ranks[0] * ranks[1], axis=1) / np.where(size > 0, size, 1), np.nan)


def held_out(difference, random):
    """Mean absolute difference that is left in bridge samples that were not used for the shift."""
    n, left = difference.shape[1], []
    for _ in range(SPLITS):
        order = random.permutation(n)
        left.append(np.abs(np.nanmedian(difference[:, order[n // 2 :]], axis=1) - np.nanmedian(difference[:, order[: n // 2]], axis=1)))
    return np.nanmean(left, axis=0)


def held_out_bamboo(first, second, below, random):
    """The same as held_out for BAMBOO. All its steps are repeated without the other half."""
    n, left = first.shape[1], []
    for _ in range(SPLITS):
        order = random.permutation(n)
        train, test = order[: n // 2], order[n // 2 :]
        intercept, slope, factor, _, _ = npx_bamboo.fit(first[:, train], second[:, train], below[:, train])
        left.append(np.abs(np.nanmedian(first[:, test] - (intercept + slope * second[:, test]), axis=1) - factor))
    return np.nanmean(left, axis=0)


def explained(data):
    """Median percent of the variance of an assay that the dataset explains."""
    group = data.groupby(["feature_id", "dataset"])["value"]
    total = data.groupby("feature_id")["value"].var(ddof=0)
    within = ((data["value"] - group.transform("mean")) ** 2).groupby(data["feature_id"]).mean()
    several = data.groupby("feature_id")["dataset"].nunique() > 1
    return float((100 * (1 - within / total))[several & (total > 0)].median())


def components(stages, bridges, reference):
    """The two main directions in which all samples differ, before and after the shift.

    Bridge samples are shown twice, once for each measurement. After a good shift, both are close together.
    """
    tables = []
    for stage, rows in stages.items():
        rows = rows[rows["use"]]
        values = rows.pivot_table(index=["dataset", "sample_id"], columns="feature_id", values="value")
        values = values.loc[:, values.notna().mean() > 0.9]
        spread = values.std()
        values = ((values - values.mean()) / spread).loc[:, spread > 0].fillna(0)
        if len(values) < 10 or values.shape[1] < 10:
            continue
        data = values.to_numpy()
        # The smaller of the two products has the same components and is much faster
        weights, vectors = np.linalg.eigh(data @ data.T if len(data) <= data.shape[1] else data.T @ data)
        order = np.argsort(weights)[::-1][:2]
        scores = vectors[:, order] * np.sqrt(np.maximum(weights[order], 0)) if len(data) <= data.shape[1] else data @ vectors[:, order]
        # The sign of a component has no meaning. It is fixed, so that equal data give equal results
        scores = scores * np.where(scores[np.abs(scores).argmax(axis=0), [0, 1]] < 0, -1, 1)
        table = values.index.to_frame(index=False).assign(stage=stage, PC1=scores[:, 0], PC2=scores[:, 1])
        table["percent_PC1"], table["percent_PC2"] = 100 * weights[order] / weights.sum()
        tables.append(table)
    columns = ["stage", "dataset", "sample_id", "pair", "PC1", "PC2", "percent_PC1", "percent_PC2"]
    if not tables:
        return pd.DataFrame(columns=columns)
    table = pd.concat(tables)
    # The measurements of one bridge sample have the same name in the column pair
    pairs = {(line.dataset, line.sample_id): line.sample_id_reference for line in bridges.itertuples()}
    pairs |= {(reference, name): name for name in bridges["sample_id_reference"]}
    return table.assign(pair=[pairs.get(key, "") for key in zip(table["dataset"], table["sample_id"], strict=True)])[columns]


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", nargs="+", required=True)
    parser.add_argument("--plan", required=True)
    parser.add_argument("--bridges", required=True)
    parser.add_argument("--shifts", required=True)
    parser.add_argument("--method", choices=["median", "bamboo"], default="median", help="for datasets of one product")
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    text = {"sep": "\t", "dtype": "str", "keep_default_na": False}
    plan, bridges = pd.read_csv(args.plan, **text), pd.read_csv(args.bridges, **text)
    shifts = pd.read_parquet(args.shifts)
    plan = plan[plan["connected"] == "yes"]
    reference = plan["reference"].iloc[0]
    members = [reference, *plan["dataset"]]
    parts = {}
    for path in args.npx:
        part = pd.read_parquet(path)
        name = part["dataset"].iloc[0]
        if name in members:
            parts[name] = part[(part["sample_type"] == "SAMPLE") & (part["assay_type"] == "assay")].reset_index(drop=True)
    schema = pq.read_schema(args.npx[0]).remove_metadata()

    random = np.random.default_rng(1)
    quality, joined, before, after = [], [parts[reference].assign(bridge_shift=0.0)], [parts[reference]], [parts[reference]]
    low = parts[reference][parts[reference]["use"]].groupby("feature_id")["below_lod"].mean() * 100
    names = parts[reference].drop_duplicates("feature_id").set_index("feature_id")[["uniprot", "assay", "panel", "block"]]
    notes = {}
    for name, kind in zip(plan["dataset"], plan["kind"], strict=True):
        pairs, table = bridges[bridges["dataset"] == name], shifts[shifts["dataset"] == name].reset_index(drop=True)
        first = matrix(parts[reference], reference, pairs["sample_id_reference"].tolist(), table["reference_feature_id"])
        second = matrix(parts[name], name, pairs["sample_id"].tolist(), table["feature_id"])
        difference = first - second
        with np.errstate(all="ignore"):
            table["difference_before"] = np.abs(np.nanmedian(difference, axis=1))
            table["difference_held_out"] = held_out(difference, random)
            table["correlation"] = correlation(first, second)
        # New value = intercept + slope * value + factor of the assay. The median only has a factor
        intercept, slope, table["factor"], table["flagged"] = 0.0, 1.0, table["shift"], False
        if args.method == "bamboo" and kind == "same product":
            sides = ((parts[reference], reference, pairs["sample_id_reference"], "reference_feature_id"), (parts[name], name, pairs["sample_id"], "feature_id"))
            below = np.logical_or(*(matrix(data, dataset, samples.tolist(), table[ids], "below_lod") > 0 for data, dataset, samples, ids in sides))
            usual = np.nanmedian(table["difference_held_out"])
            with np.errstate(all="ignore"):
                intercept, slope, table["factor"], table["flagged"], out = npx_bamboo.fit(first, second, below)
                table["difference_held_out"] = held_out_bamboo(first, second, below, random)
            table["method"] = "BAMBOO"
            # The change depends on the value. The table has the one of a typical value
            level = parts[name][parts[name]["use"]].groupby("feature_id")["value"].median()
            table["shift"] = intercept + (slope - 1) * table["feature_id"].map(level) + table["factor"]
            notes[name] = f"BAMBOO: new value = {intercept:.3f} + {slope:.4f} x value + factor of the assay."
            if out.any():
                notes[name] += f" Bridge samples left out because they differ from the others: {examples(pairs.loc[out, 'sample_id'], 10)}."
            notes[name] += f" With the median, the difference in new samples would be {usual:.3f}."
        table["bridge_samples"] = (~np.isnan(difference)).sum(axis=1)
        # Several assays of one product can match one assay of the other. Only the best pair is used, so that no value counts twice
        table = table.sort_values(["correlation", "reference_feature_id", "feature_id"], ascending=[False, True, True], na_position="last")
        first_pair = table[~table.duplicated("reference_feature_id")]
        table["used"] = np.where(table.index.isin(first_pair.index[~first_pair.duplicated("feature_id")]), "yes", "no, another assay fits better")
        # BAMBOO flags assays with fewer than 6 bridge samples above the limit of detection
        poor = table["flagged"] | (table["difference_held_out"] > MAX_OFFSET) | ~(table["correlation"] >= MIN_CORRELATION)
        table["result"] = np.where(poor, "poor", "good")
        quality.append(table.assign(assay=table["reference_feature_id"].map(names["assay"])))

        chosen = table[table["used"] == "yes"].set_index("feature_id")
        part = parts[name][parts[name]["feature_id"].isin(chosen.index)].copy()
        factor = part["feature_id"].map(chosen["factor"])
        part["feature_id"] = part["feature_id"].map(chosen["reference_feature_id"])
        for column in names:
            part[column] = part["feature_id"].map(names[column])
        before.append(part.copy())
        shift, lod_shift = (intercept + factor if slope == 1 else intercept + (slope - 1) * part[column] + factor for column in ("value", "lod"))
        part["value"] += shift
        after.append(part.copy())
        part["lod"] += lod_shift
        part["bridge_shift"] = shift
        twice = part["sample_id"].isin(pairs["sample_id"]) & part["use"]
        part.loc[twice, "use"], part.loc[twice, "excluded_by"] = False, "measured_in_reference"
        joined.append(part)

    quality = pd.concat(quality, ignore_index=True)
    quality["percent_below_lod"] = quality["reference_feature_id"].map(low)
    data = pd.concat(joined, ignore_index=True)
    # sample_id must be unique over the datasets
    write_parquet(data, f"{args.prefix}.parquet", schema.append(pa.field("bridge_shift", pa.float64())))
    columns = ["dataset", "feature_id", "reference_feature_id", "assay", "method", "used", "result", "bridge_samples", "shift", "difference_before", "difference_held_out", "correlation", "percent_below_lod"]
    write_tsv(quality.sort_values(["dataset", "reference_feature_id", "feature_id"])[columns], f"{args.prefix}_bridge_quality.tsv")

    write_tsv(components({"before": pd.concat(before), "after": pd.concat(after)}, bridges[bridges["dataset"].isin(plan["dataset"])], reference), f"{args.prefix}_bridge_components.tsv")

    share = [explained(pd.concat(rows)[lambda x: x["use"]]) for rows in (before, joined)]
    rows = []
    for line in plan.itertuples():
        one = quality[(quality["dataset"] == line.dataset) & (quality["used"] == "yes")]
        rows.append({
            "Dataset": line.dataset, "Reference": reference, "Kind": line.kind, "Bridge samples": line.bridge_samples, "Recommended": line.recommended, "Assays": len(one), "Poorly bridged": int((one["result"] == "poor").sum()),
            "Difference before": one["difference_before"].median(), "Difference in new samples": one["difference_held_out"].median(), "Correlation": one["correlation"].median(), "Note": " ".join(filter(None, [line.detail, notes.get(line.dataset)])),
        })  # fmt: skip
    write_tsv(pd.DataFrame(rows).assign(**{"Variance by dataset before": share[0], "Variance by dataset after": share[1]}), f"{args.prefix}_bridge_summary.tsv")
    header = ["# id: 'npx_bridging'", "# section_name: 'Bridging'", "# description: 'Datasets that were made comparable through samples measured in both. The difference in new samples is the median absolute difference in NPX that is left in bridge samples that were not used for the calculation.'", "# plot_type: 'table'", "# pconfig:", "#     id: 'npx_bridging_table'", "#     title: 'Bridging'", "#     col1_header: 'Dataset'", "#     no_violin: true", "#     format: '{:,.2f}'"]  # fmt: skip
    with open(f"{args.prefix}_bridging_mqc.tsv", "w", encoding="utf-8") as handle:
        handle.write("\n".join([*header, "\t".join(rows[0])]) + "\n")
        handle.writelines("\t".join(f"{value:.4g}" if isinstance(value, float) else str(value) for value in row.values()) + "\n" for row in rows)
    print(f"Joined {', '.join(members)}: {data.loc[data['use'], 'feature_id'].nunique()} assays, difference in new samples {rows[0]['Difference in new samples']:.3f} NPX", file=sys.stderr)


run(main)
