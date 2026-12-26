#!/usr/bin/env python3
"""Published aging clocks as one table of weights, in the format of --score_models.

The weights are taken from the container if it has them (folder AGING_CLOCKS), and otherwise
downloaded in a fixed version. Every clock here is a weighted sum of protein values:

  pac                 The age is read off a Gompertz model of the risk of death. Its formula is
                      linear in the proteins, so it can be written as a weighted sum.
  organage_olink      Weighted sums of NPX values. The authors advise to use the first of the five folds.
  organage_somascan   Mean of 500 weighted sums of standardised log10 values. The mean of sums is
                      the sum with the mean weights. Values of the 5K and 11K versions are changed to
                      the 7K version with the factors of the authors.
"""

import argparse
import hashlib
import io
import json
import math
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from npx_common import InputError, download, run, write_tsv

COLUMNS = ["score", "platform", "product", "uniprot", "assay", "feature_id", "coefficient", "mean", "sd", "intercept", "predicts", "source", "licence"]
LOG2_OF_10 = math.log2(10)


def pac(raw, _products):
    """Numbers from the R function of the authors. The function itself is not run."""
    text = raw["weights"].decode()
    names = re.findall(r'"([^"]+)"', re.search(r"predictors=c\((.*?)\)", text, re.DOTALL)[1])
    weights = [float(one) for one in re.search(r"betas=c\((.*?)\)", text, re.DOTALL)[1].split(",")]
    shape, rate, shape_age, rate_age, per_year = (float(re.search(rf"^\s*{name}=([-+\d.eE]+)", text, re.MULTILINE)[1]) for name in ("shape", "rate", "shape0", "rate0", "beta_age"))
    if len(names) != len(weights) or names[0] != "age":
        raise InputError("The file of the clock 'pac' has another layout than expected.")
    # Same risk of death within 10 years as an average person of the age that is returned
    start = math.log(shape_age * rate * math.expm1(10 * shape) / (shape * rate_age * math.expm1(10 * shape_age))) / per_year
    table = pd.DataFrame({"assay": [name.upper() for name in names], "coefficient": np.array(weights) / per_year}).assign(mean=0, sd=1, intercept=start, score="")
    table.loc[0, ["assay", "uniprot"]] = ["", "@age"]
    return [table]


def organage_olink(raw, _products):
    tables = []
    for organ, content in raw.items():
        first = pd.read_csv(io.BytesIO(content), nrows=1).T[0]
        start = first.pop("Intercept") if "Intercept" in first else 0
        first = first[first != 0]
        tables.append(pd.DataFrame({"assay": first.index, "coefficient": first.to_numpy(), "mean": 0, "sd": 1, "intercept": start, "score": organ}))
    return tables


def organage_somascan(raw, products):
    scaling = pd.read_csv(io.BytesIO(raw["scaling"]))
    tables = []
    for organ in sorted(set(raw) - {"scaling", "somascan5k", "somascan11k"}):
        models = pd.read_csv(io.BytesIO(raw[organ]))
        weights = models.drop(columns=["organ", "bootstrap_seed", "y_intercept"]).apply(pd.to_numeric).dropna(axis="columns", how="all")
        if weights.isna().any(axis=None):
            raise InputError(f"The weights of the clock for '{organ}' have gaps.")
        start = models["y_intercept"].astype("str").str.strip("[]").astype("float64").mean()
        mean = weights.mean()
        mean = mean[mean != 0]
        names = mean.index.str.removeprefix("X").str.replace(".", "-")
        own = scaling[scaling["organ"] == organ].set_index("protein_seqid")
        for product in products:
            table = pd.DataFrame({"feature_id": names, "coefficient": mean.to_numpy(), "mean": own["kadrc_mean"].reindex(names).to_numpy() * LOG2_OF_10, "sd": own["kadrc_std"].reindex(names).to_numpy() * LOG2_OF_10})
            if product in raw:
                factors = pd.Series(json.loads(raw[product])).reindex(names).to_numpy(dtype="float64")
                table["mean"] -= np.log2(factors)
            table.loc[table["feature_id"] == "Sex_F", ["feature_id", "uniprot", "mean", "sd"]] = ["", "@female", 0, 1]
            if table[["mean", "sd"]].isna().any(axis=None):
                raise InputError(f"The scaling of the clock for '{organ}' has gaps.")
            tables.append(table.assign(intercept=start, score=organ, product=product))
    return tables


READERS = {"pac": pac, "organage_olink": organage_olink, "organage_somascan": organage_somascan}


def fingerprint(clock):
    """Changes with every address, checksum and rule of the clock, and with this script."""
    return hashlib.sha256(json.dumps(clock, sort_keys=True).encode() + Path(__file__).read_bytes()).hexdigest()[:16]


def weights(name, clock):
    """Weights of one clock from the container or from the source, and where they came from."""
    stored = Path(os.environ.get("AGING_CLOCKS", "/opt/aging_clocks")) / f"{name}_{fingerprint(clock)}.tsv.gz"
    if stored.is_file():
        return pd.read_csv(stored, sep="\t", keep_default_na=False, dtype={"feature_id": "str"}), "container"
    raw = {}
    for part, (path, checksum) in clock["files"].items():
        url = path if "://" in path else clock["base"] + path
        raw[part], _ = download(f"{name}: {part}", {"url": url, "sha256": checksum, "pause": 0 if url.startswith("file:") else 10}, "Use the container, or give the file aging_clocks.tsv of another run with --score_models.")
    products = [product.strip() for product in str(clock["product"]).split(",")]
    table = pd.concat(READERS[clock["format"]](raw, products), ignore_index=True)
    if "product" not in table:
        table["product"] = clock["product"]
    table["score"] = (name + " " + table["score"]).str.strip()
    table = table.assign(platform=clock["platform"], predicts="age", source=clock["source"], licence=clock["licence"])
    for column in ("uniprot", "assay", "feature_id"):
        table[column] = table[column].fillna("") if column in table else ""
    return table[COLUMNS], "download"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sources", required=True, help="address, version and licence of each clock (.yml)")
    parser.add_argument("--clocks", required=True, help="names, separated by commas")
    parser.add_argument("--accept_noncommercial", action="store_true", help="the user has read the licences that forbid commercial use")
    parser.add_argument("--store", help="write the weights into this folder, to build the container")
    args = parser.parse_args()

    with open(args.sources, encoding="utf-8") as handle:
        sources = yaml.safe_load(handle)
    names = list(sources) if args.clocks == "all" else [name.strip() for name in args.clocks.split(",") if name.strip()]
    unknown = sorted(set(names) - set(sources))
    if unknown:
        raise InputError(f"--aging_clocks has unknown names: {', '.join(unknown)}. Possible: {', '.join(sources)}.")
    restricted = [name for name in names if not sources[name]["commercial"]]
    if restricted and not args.accept_noncommercial:
        raise InputError(f"These clocks must not be used for commercial purposes: {', '.join(restricted)}. If this fits your work, use --accept_noncommercial_clocks.")
    tables, rows = [], []
    for name in names:
        clock = sources[name]
        table, origin = weights(name, clock)
        if args.store:
            Path(args.store).mkdir(parents=True, exist_ok=True)
            table.to_csv(Path(args.store) / f"{name}_{fingerprint(clock)}.tsv.gz", sep="\t", index=False, float_format="%.17g", compression={"method": "gzip", "mtime": 0})
        tables.append(table)
        rows.append({"clock": name, "title": clock["title"], "scores": table["score"].nunique(), "product": clock["product"], "licence": clock["licence"], "source": clock["source"], "weights_from": origin})
    # All digits, because small weights of thousands of proteins add up
    pd.concat(tables).to_csv("aging_clocks.tsv", sep="\t", index=False, float_format="%.17g", lineterminator="\n")
    write_tsv(pd.DataFrame(rows), "aging_clocks_sources.tsv")
    print("; ".join(f"{row['clock']}: {row['scores']} scores from the {row['weights_from']}" for row in rows), file=sys.stderr)


run(main)
