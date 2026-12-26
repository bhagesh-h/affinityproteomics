#!/usr/bin/env python3
"""Joins the findings of all quality checks, applies the chosen actions and counts what is left.

No row is removed. The values get two columns:

  use          true if the value goes into the analysis
  excluded_by  the first rule that took the value out, empty if it is used

Rules for samples come before rules for assays, so that the share of values below the
limit of detection is counted in the samples that are really used.
"""

import argparse
import re
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import yaml
from npx_common import InputError, examples, run, write_parquet, write_tsv

ORDER = {"FAIL": 0, "WARN": 1, "PASS": 2, "NOT_AVAILABLE": 3}
OUTLIERS = ["unusual_spread", "unusual_median", "pca_outlier"]
IDENTITY = ["sex_disagrees", "matches_another_person"]
MOST_PLATES = 24  # in the picture of the plates


class Selection:
    """Values that are still in use, and a record of every rule that took some out."""

    def __init__(self, data):
        self.data = data
        self.excluded = pd.Series("", index=data.index, dtype="object")
        self.steps, self.records = [], []
        self.count("all rows of the export", 0)

    @property
    def left(self):
        return self.excluded == ""

    def count(self, step, removed):
        used = self.data[self.left]
        self.steps.append({"step": step, "values_removed": removed, "samples": used["sample_id"].nunique(), "assays": used["feature_id"].nunique(), "values": len(used), "without_value": int(used["value"].isna().sum())})

    def exclude(self, rule, where):
        """Takes values out and returns how many. A value that is already out keeps its first rule."""
        where = where & self.left
        self.excluded[where] = rule
        self.count(rule, int(where.sum()))
        return where

    def record(self, rule, where, level, columns):
        """One row for each excluded sample, block or assay."""
        taken = self.exclude(rule, where)
        if taken.any():
            counts = self.data[taken].groupby(columns, dropna=False).size().rename("values_removed").reset_index()
            self.records.append(counts.assign(level=level, rule=rule))


def match(data, flags, rules, columns):
    """Rows of the values that a finding is about."""
    keys = flags.loc[flags["rule"].isin(rules), columns].drop_duplicates()
    if keys.empty:
        return pd.Series(False, index=data.index)
    text = lambda frame: pd.MultiIndex.from_frame(frame[columns].astype("object").where(frame[columns].notna(), "").astype("str"))  # noqa: E731
    return pd.Series(text(data).isin(text(keys)), index=data.index)


def below_lod_share(used, group):
    """Share of samples below the LOD for each assay, one column for each group."""
    known = used[used["below_lod"].notna()]
    below = known["below_lod"].astype("bool")
    if group is None:
        return below.groupby(known["feature_id"]).mean().to_frame("all samples")
    return below.groupby([known["feature_id"], known["sample_id"].map(group)]).mean().unstack()


def best_replicate(samples, labels, findings, handling):
    """Samples that are not used because another sample of their replicate group is better."""
    group = samples["sample_id"].map(labels["replicate_group"]).replace("", np.nan)
    table = samples.assign(group=group, order=range(len(samples))).dropna(subset="group")
    table = table[table["used"] > 0]
    if handling == "best_qc":
        table["findings"] = table["sample_id"].map(findings).fillna(0)
        table = table.sort_values(["findings", "used", "detected", "order"], ascending=[True, False, False, True], kind="stable")
    return table.loc[table.duplicated("group"), "sample_id"]


def worst(status, by):
    status = status.fillna("NOT_AVAILABLE")
    return status.groupby(by).agg(lambda values: min(values, key=lambda value: ORDER.get(value, 1)))


def used_part(index, left, by_rule):
    """no: nothing is used, partly: a rule took values out, yes: all measured values are used."""
    return np.select([~index.isin(left.index), index.isin(by_rule)], ["no", "partly"], "yes")


def listed(flags, key, used):
    """Rules with a finding for each sample or assay."""
    rules = flags.dropna(subset=key).groupby(key)["rule"].agg(lambda names: "; ".join(sorted(set(names))))
    rules = rules.reindex(used.index).fillna("")
    return rules.mask((rules == "") & (used == "no"), "not_measured")


def status_of(table, judged):
    """FAIL: not used at all. FLAG: a finding, or partly used. NOT_AVAILABLE: no check could say anything."""
    status = np.select([table["used"] == "no", (table["findings"] != "") | (table["used"] == "partly"), ~judged], ["FAIL", "FLAG", "NOT_AVAILABLE"], "PASS")
    table.insert(table.columns.get_loc("used"), "status", status)
    return table


def samples_and_plates(prefix, dataset, samples, base):
    """For MultiQC: numbers of each sample, status of the laboratory for each block, and the plates as they were pipetted."""

    def save(name, header, table, first):
        with open(f"{prefix}_{name}_mqc.tsv", "w", encoding="utf-8") as handle:
            handle.write("".join(f"# {line}\n" for line in header) + "\t".join([first, *map(str, table.columns)]) + "\n")
            table.to_csv(handle, sep="\t", header=False, float_format="%.4g", lineterminator="\n")

    # Numbers from one place, so that a sample can be found in all other tables
    table = samples.set_index(dataset + ": " + samples["sample_id"])[["status", "percent_detected", "failed_blocks", "warned_blocks", "values_used"]]
    save("samples", [
        "id: 'npx_samples'", "plot_type: 'generalstats'", "headers:",
        "    - status:", "        title: 'Quality'", "        color: '#0072B2'", "        description: 'PASS, FLAG (with a finding), FAIL (not used) or NOT_AVAILABLE'",
        "    - percent_detected:", "        title: '% Detected'", "        color: '#0072B2'", "        description: 'Assays above the limit of detection'", "        min: 0", "        max: 100", "        scale: 'RdYlGn'", "        format: '{:,.1f}'",
        "    - failed_blocks:", "        title: 'Failed blocks'", "        color: '#0072B2'", "        description: 'Blocks that the laboratory software rejected'", "        format: '{:,.0f}'", "        scale: 'Reds'",
        "    - warned_blocks:", "        title: 'Warned blocks'", "        color: '#0072B2'", "        description: 'Blocks with a warning of the laboratory software'", "        format: '{:,.0f}'", "        scale: 'Oranges'",
        "    - values_used:", "        title: 'Values used'", "        color: '#0072B2'", "        description: 'Values that are used in the analysis'", "        format: '{:,.0f}'", "        scale: false",
    ], table, "Sample")  # fmt: skip

    status = base.assign(place=dataset + ": " + base["panel"].fillna("no panel").astype("str") + ", block " + base["block"].fillna("not given").astype("str"), sample_qc=base["sample_qc"].fillna("NOT_AVAILABLE"))
    status = worst(status["sample_qc"], [status["place"], status["sample_id"]])
    counts = status.groupby([status.index.get_level_values(0), status]).size().unstack(fill_value=0).reindex(columns=["PASS", "WARN", "FAIL", "NOT_AVAILABLE"], fill_value=0)
    save("blocks", [
        "id: 'npx_blocks'", "section_name: 'Status of the laboratory for each block'",
        "description: 'Samples of each block of a panel by the status of the laboratory software. One block with many failed samples points to a problem with this block, and not with the samples.'",
        "plot_type: 'bargraph'", "pconfig:", "    id: 'npx_blocks_plot'", "    title: 'Samples by status and block'", "    ylab: 'Samples'",
        "categories:", *(line for name, colour in (("PASS", "#009E73"), ("WARN", "#E69F00"), ("FAIL", "#D55E00"), ("NOT_AVAILABLE", "#999999")) for line in (f"    {name}:", f"        name: '{name}'", f"        color: '{colour}'")),
    ], counts, "Block")  # fmt: skip

    # How far a sample lies above or below the others, averaged over its assays. A corner or a row of one colour is a technical problem
    placed = base[base["well_id"].notna() & base["value"].notna()]
    well = placed["well_id"].astype("str").str.extract(r"^([A-Pa-p])0*([1-9][0-9]?)$")
    placed = placed.assign(row=well[0].str.upper(), column=pd.to_numeric(well[1]))[well[0].notna()]
    if placed.empty:
        return
    shift = (placed["value"] - placed.groupby("feature_id")["value"].transform("median")).groupby([placed["plate_id"].fillna("no plate").astype("str"), placed["row"], placed["column"]]).mean()
    widest = shift.abs().groupby(level=0).max().sort_values(ascending=False, kind="stable").index
    shift = shift[shift.index.get_level_values(0).isin(widest[:MOST_PLATES])].unstack()
    shift = shift.reindex(columns=range(1, (12 if shift.columns.max() <= 12 else 24) + 1)).sort_index()
    shift.index = [f"{plate}, {row}" for plate, row in shift.index]
    # MultiQC puts names that are numbers in the wrong place
    shift.columns = [f"col {number}" for number in shift.columns]
    more = f" Only the {MOST_PLATES} plates with the largest differences are shown." if len(widest) > MOST_PLATES else ""
    save("plate_layout", [
        f"id: 'npx_plate_layout_{re.sub('[^A-Za-z0-9]+', '_', dataset)}'", f"section_name: 'Plate layout: {dataset}'",
        f"description: 'Each field is a well. The number says how far the sample lies above or below the others, as the mean over its assays. A row, a column or a corner with one colour is a sign of a technical problem. Empty fields are controls or empty wells.{more}'",
        "plot_type: 'heatmap'", "pconfig:", f"    id: 'npx_plate_layout_{re.sub('[^A-Za-z0-9]+', '_', dataset)}_plot'", f"    title: 'Difference from the other samples: {dataset}'", "    ylab: 'Plate and row'", "    square: false", "    xcats_samples: false", "    ycats_samples: false", "    cluster_rows: false", "    cluster_cols: false",
        "    colstops: [[0, '#0072B2'], [0.5, '#FFFFFF'], [1, '#D55E00']]", f"    min: {-max(0.5, shift.abs().max().max()):.3g}", f"    max: {max(0.5, shift.abs().max().max()):.3g}",
    ], shift, "Well")  # fmt: skip


def multiqc(prefix, dataset, attrition, findings, summary):
    def table(name, title, description, first, columns, rows, number="{:,.0f}"):
        header = [f"# id: 'npx_{name}'", f"# section_name: '{title}'", f"# description: '{description}'", "# plot_type: 'table'", "# pconfig:", f"#     id: 'npx_{name}_table'", f"#     title: '{title}'", f"#     col1_header: '{first}'", "#     no_violin: true", f"#     format: '{number}'"]  # fmt: skip
        with open(f"{prefix}_{name}_mqc.tsv", "w", encoding="utf-8") as handle:
            handle.write("\n".join([*header, "\t".join([first, *columns])]) + "\n")
            handle.writelines("\t".join("" if value is None or value != value else str(value) for value in row) + "\n" for row in rows)

    table("qc_summary", "Quality control summary", "Samples and assays by result. The column vendor default shows how many would be left with the default settings of clean_npx() of OlinkAnalyze.", "Dataset", list(summary), [[dataset, *summary.values()]])
    table("qc_attrition", "What is left after each rule", "Samples, assays and values in use after each rule. Rules that removed nothing are not shown.", "Step", ["Values removed", "Samples", "Assays", "Values"],
          [[f"{dataset}: {number}. {row.step.replace('_', ' ')}", row.values_removed, row.samples, row.assays, row.values] for number, row in enumerate(attrition.itertuples(index=False), 1) if row.values_removed or number == 1])  # fmt: skip
    if len(findings):
        table("qc_findings", "Findings of the quality control", "Every rule with a finding, what it means and what to do.", "Finding", ["Count", "Action", "Meaning", "What to do"],
              [[f"{dataset}: {row.rule}", row.count, row.action, row.meaning, row.what_to_do] for row in findings.itertuples(index=False)])  # fmt: skip


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--npx", required=True, help="values with the columns lod and below_lod")
    parser.add_argument("--flags", nargs="+", required=True, help="findings of the quality checks")
    parser.add_argument("--assay_metrics", required=True)
    parser.add_argument("--sample_metrics", required=True)
    parser.add_argument("--identity", required=True)
    parser.add_argument("--samples", help="matched sample table of npx_check.py")
    parser.add_argument("--vendor_default", help="what clean_npx() keeps, only for Olink data")
    parser.add_argument("--rules", required=True, help="meaning of every rule (.yml)")
    parser.add_argument("--sample_fail_action", choices=["mask_block", "exclude", "flag"], default="mask_block")
    parser.add_argument("--max_failed_fraction", type=float, default=0.5)
    parser.add_argument("--outlier_action", choices=["flag", "exclude"], default="flag")
    parser.add_argument("--identity_action", choices=["flag", "exclude"], default="flag")
    parser.add_argument("--replicate_handling", choices=["best_qc", "first", "keep"], default="best_qc")
    parser.add_argument("--assay_warn_action", choices=["flag", "mask", "exclude"], default="flag")
    parser.add_argument("--lod_action", choices=["report", "exclude"], default="report")
    parser.add_argument("--max_below_lod", type=float, default=0.25)
    parser.add_argument("--lod_group", help="column of the sample table")
    parser.add_argument("--lod_group_rule", choices=["all", "any"], default="all")
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--prefix", required=True)
    args = parser.parse_args()

    with open(args.rules, encoding="utf-8") as handle:
        rules = yaml.safe_load(handle)
    data = pd.read_parquet(args.npx).reset_index(drop=True)
    text = {"dtype": {"sample_id": "str", "block": "str", "panel": "str", "plate_id": "str", "feature_id": "str"}, "sep": "\t", "keep_default_na": False, "na_values": [""]}
    flags = pd.concat([pd.read_csv(path, **text) for path in sorted(args.flags)], ignore_index=True).astype({"value": "object", "limit": "object"})
    labels = pd.read_csv(args.samples, sep="\t", dtype="str", keep_default_na=False).drop_duplicates("sample_id").set_index("sample_id") if args.samples else None

    def flag(level, rule, column, values):
        nonlocal flags
        rows = [{"dataset": args.dataset, "level": level, column: key, "rule": rule, "value": value, "limit": limit} for key, value, limit in values]
        if rows:
            flags = pd.concat([flags, pd.DataFrame(rows, columns=flags.columns, dtype="object")], ignore_index=True)

    # --- samples ---
    selection = Selection(data)
    selection.exclude("control", (data["sample_type"] != "SAMPLE") | (data["assay_type"] != "assay"))
    base = data[selection.left]

    if labels is not None and "exclude" in labels:
        out = labels.index[labels["exclude"].str.lower() == "true"]
        out = [sample for sample in out if sample in set(base["sample_id"])]
        flag("sample", "excluded_by_user", "sample_id", [(sample, labels.at[sample, "exclude_reason"] if "exclude_reason" in labels else "", None) for sample in out])
        selection.record("excluded_by_user", data["sample_id"].isin(out), "sample", ["sample_id"])
    place = ["sample_id", "plate_id", "panel"]
    failed = base["sample_qc"] == "FAIL"
    if args.sample_fail_action == "exclude":
        selection.record("sample_vendor_fail", data["sample_id"].isin(base.loc[failed, "sample_id"]), "sample", ["sample_id"])
    elif args.sample_fail_action == "mask_block":
        selection.record("sample_vendor_fail", data["sample_qc"] == "FAIL", "sample_block", [*place, "block"])
        share = failed.groupby(base["sample_id"]).mean()
        share = share[share > args.max_failed_fraction]
        flag("sample", "too_many_failed", "sample_id", [(sample, f"{value:.3g}", f"{args.max_failed_fraction:g}") for sample, value in share.items()])
        selection.record("too_many_failed", data["sample_id"].isin(share.index), "sample", ["sample_id"])
    # After the rejected blocks, because some exports leave out their values
    selection.exclude("not_measured", data["value"].isna())
    if args.outlier_action == "exclude":
        for rule in OUTLIERS:
            selection.record(rule, match(data, flags, [rule], place), "sample_panel", place)
    if args.identity_action == "exclude":
        for rule in IDENTITY:
            selection.record(rule, match(data, flags, [rule], ["sample_id"]), "sample", ["sample_id"])
    if labels is not None and "replicate_group" in labels and args.replicate_handling != "keep":
        used = data[selection.left]
        table = pd.DataFrame({"sample_id": base["sample_id"].unique()})
        table["used"] = table["sample_id"].map(used.groupby("sample_id").size()).fillna(0)
        table["detected"] = table["sample_id"].map((~used["below_lod"].fillna(True).astype("bool")).groupby(used["sample_id"]).sum()).fillna(0)
        out = best_replicate(table, labels, flags.groupby("sample_id")["rule"].size(), args.replicate_handling)
        flag("sample", "replicate_not_used", "sample_id", [(sample, labels.at[sample, "replicate_group"], None) for sample in out])
        selection.record("replicate_not_used", data["sample_id"].isin(out), "sample", ["sample_id"])

    # --- assays ---
    warned = base["assay_qc"].isin(["WARN", "FAIL"])
    if args.assay_warn_action == "mask":
        selection.record("assay_vendor_warning", data["assay_qc"].isin(["WARN", "FAIL"]), "assay_plate", ["feature_id", "plate_id"])
    elif args.assay_warn_action == "exclude":
        selection.record("assay_vendor_warning", data["feature_id"].isin(base.loc[warned, "feature_id"]), "assay", ["feature_id"])
    group = None
    if args.lod_group:
        if labels is None or args.lod_group not in labels:
            raise InputError(f"--lod_group {args.lod_group}: the sample table of dataset '{args.dataset}' has no such column.")
        group = labels[args.lod_group].replace("", np.nan)
    share = below_lod_share(data[selection.left], group)
    decisive = share.min(axis=1) if args.lod_group_rule == "all" else share.max(axis=1)
    decisive = decisive[decisive > args.max_below_lod]
    flag("assay", "low_detectability", "feature_id", [(feature, f"{value:.3g}", f"{args.max_below_lod:g}") for feature, value in decisive.items()])
    if args.lod_action == "exclude":
        selection.record("low_detectability", data["feature_id"].isin(decisive.index), "assay", ["feature_id"])

    data["use"] = selection.left
    data["excluded_by"] = selection.excluded.where(~selection.left, None)

    # --- one row for each sample and assay ---
    used, measured = data[data["use"]], base[base["value"].notna()]
    by_rule = data[data["excluded_by"].notna() & ~data["excluded_by"].isin(["control", "not_measured"])]
    metrics = pd.read_csv(args.sample_metrics, **text)
    metrics["detected"], metrics["with_lod"] = metrics["assays_detected"], metrics["assays_with_lod"]
    metrics["failed"] = metrics["percent_failed"] * metrics["assays"] / 100
    sums = metrics.groupby("sample_id", sort=False)[["assays", "blocks", "failed_blocks", "warned_blocks", "failed", "detected", "with_lod"]].sum()
    samples = pd.DataFrame(index=pd.Index(base["sample_id"].unique(), name="sample_id"))
    samples["dataset"] = args.dataset
    if labels is not None:
        samples["subject_id"] = labels["subject_id"]
    samples["plates"] = base.groupby("sample_id")["plate_id"].agg(lambda plates: "; ".join(sorted(plates.dropna().astype("str").unique())))
    total, left = measured.groupby("sample_id").size(), used.groupby("sample_id").size()
    samples["used"] = used_part(samples.index, left, by_rule["sample_id"])
    samples["findings"] = listed(flags, "sample_id", samples["used"])
    samples["vendor_status"] = worst(base["sample_qc"], base["sample_id"])
    samples["values_measured"], samples["values_used"] = total, left
    samples[["values_measured", "values_used"]] = samples[["values_measured", "values_used"]].fillna(0).astype("int64")
    samples = samples.join(sums[["blocks", "failed_blocks", "warned_blocks"]])
    samples["percent_failed"] = 100 * sums["failed"] / sums["assays"]
    samples["percent_detected"] = 100 * sums["detected"] / sums["with_lod"].where(sums["with_lod"] > 0)
    identity = pd.read_csv(args.identity, **text).drop_duplicates("sample_id").set_index("sample_id")
    samples = samples.join(identity[["sex_check", "person_check", "red_cell_score"]])
    compared = metrics.groupby("sample_id")["iqr_distance"].agg(lambda values: values.notna().any())
    samples = status_of(samples, (samples["vendor_status"] != "NOT_AVAILABLE") | compared.reindex(samples.index).fillna(False).astype("bool"))
    samples = samples.reset_index()
    samples.insert(0, "dataset", samples.pop("dataset"))

    assays = pd.read_csv(args.assay_metrics, **text).set_index("feature_id", drop=False)
    total, left = measured.groupby("feature_id").size(), used.groupby("feature_id").size()
    front = assays[["dataset", "feature_id", "uniprot", "assay", "panel", "block"]].copy()
    # Values that are left out because of the sample say nothing about the assay
    front["used"] = used_part(front.index, left, by_rule.loc[by_rule["excluded_by"].isin(["assay_vendor_warning", "low_detectability"]), "feature_id"])
    front["findings"] = listed(flags[flags["level"].isin(["assay", "assay_plate"])], "feature_id", front["used"])
    front["values_measured"], front["values_used"] = total, left
    front[["values_measured", "values_used"]] = front[["values_measured", "values_used"]].fillna(0).astype("int64")
    front = front.join(assays[["vendor_status", "percent_below_lod", "detectability", "intra_cv", "inter_cv", "correlation_with_them"]])
    front = status_of(front, (front["vendor_status"] != "NOT_AVAILABLE") | front["percent_below_lod"].notna() | front["intra_cv"].notna())

    # --- lists ---
    actions = {rule: "values not used" for rule in data["excluded_by"].dropna().unique()}
    explained = flags.assign(action=flags["rule"].map(actions).fillna("flag only"), meaning=flags["rule"].map(lambda rule: rules[rule]["meaning"]), what_to_do=flags["rule"].map(lambda rule: rules[rule]["what_to_do"]))
    findings = explained.groupby("rule").agg(count=("rule", "size"), action=("action", "first"), meaning=("meaning", "first"), what_to_do=("what_to_do", "first")).reset_index()
    columns = ["dataset", "level", "sample_id", "feature_id", "panel", "block", "plate_id", "rule", "values_removed", "meaning"]
    exclusions = pd.concat(selection.records, ignore_index=True) if selection.records else pd.DataFrame(columns=columns)
    exclusions["dataset"], exclusions["meaning"] = args.dataset, exclusions["rule"].map(lambda rule: rules[rule]["meaning"])
    attrition = pd.DataFrame(selection.steps)
    attrition.insert(0, "dataset", args.dataset)
    vendor = pd.read_csv(args.vendor_default, sep="\t").iloc[0] if args.vendor_default else None
    last = attrition.iloc[-1]
    choices = [{"dataset": args.dataset, "choice": "this run", "samples": last["samples"], "assays": last["assays"], "values": last["values"], "detail": "with the parameters of this run"}]
    if vendor is not None:
        choices.append({"dataset": args.dataset, "choice": "clean_npx() of OlinkAnalyze", "samples": vendor["samples"], "assays": vendor["assays"], "values": vendor["values"], "detail": vendor["detail"]})
    comparison = pd.DataFrame(choices).astype({"samples": "Int64", "assays": "Int64", "values": "Int64"})

    schema = pq.read_schema(args.npx).remove_metadata().append(pa.field("use", pa.bool_())).append(pa.field("excluded_by", pa.string()))
    write_parquet(data, f"{args.prefix}.parquet", schema)
    write_tsv(samples, f"{args.prefix}_sample_qc.tsv")
    write_tsv(front, f"{args.prefix}_assay_qc.tsv")
    write_tsv(explained, f"{args.prefix}_findings.tsv")
    write_tsv(exclusions.reindex(columns=columns), f"{args.prefix}_exclusions.tsv")
    write_tsv(attrition, f"{args.prefix}_attrition.tsv")
    write_tsv(comparison, f"{args.prefix}_vendor_default.tsv")

    def number(table, status):
        return int((table["status"] == status).sum())

    summary = {f"{name} {label}": number(table, status) for name, table in (("Samples", samples), ("Assays", front)) for label, status in (("passed", "PASS"), ("flagged", "FLAG"), ("not used", "FAIL"), ("not judged", "NOT_AVAILABLE"))}
    if vendor is not None:
        summary["Samples, vendor default"] = None if pd.isna(vendor["samples"]) else int(vendor["samples"])
        summary["Assays, vendor default"] = None if pd.isna(vendor["assays"]) else int(vendor["assays"])
    multiqc(args.prefix, args.dataset, attrition.drop(columns="dataset"), findings, summary)
    samples_and_plates(args.prefix, args.dataset, samples, base)
    print(f"{args.dataset}: {last['samples']} samples, {last['assays']} assays and {last['values']} values in use. Rules that removed values: {examples(set(actions) - {'control', 'not_measured'}, 20) or 'none'}", file=sys.stderr)


run(main)
