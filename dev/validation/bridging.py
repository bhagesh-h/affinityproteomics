#!/usr/bin/env python3
"""Two methods of bridging, tested with made-up plates after the design of Smits et al. 2025.

Two plates have 88 samples and 92 proteins each. All people of group 1 are on plate 1 and all of group 2 on plate 2,
which is the hardest case. The bridge samples are on both plates. Plate 2 gets errors, the bridging removes them, and
a t test of every protein should then give the same answer as without errors.

Usage: bridging.py <output folder>, needs numpy and scipy
"""

import csv
import itertools
import pathlib
import sys

import numpy as np
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "bin"))
import npx_bamboo

SAMPLES, PROTEINS, REPEATS, FDR = 88, 92, 50, 0.05
OUTLIERS = [-3, -2.5, -1.5, 1.5, 2.5, 3]


def significant(one, two):
    p = stats.ttest_ind(one, two, axis=1).pvalue
    order = np.argsort(p)
    smallest = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    found = np.empty(len(p), bool)
    found[order] = smallest < FDR
    return found


def one_study(random, bridges, slope, outliers, shifted, different):
    middle, spread = random.uniform(0, 15, PROTEINS), random.uniform(0.1, 2, PROTEINS)
    draw = lambda n: random.normal(middle[:, None], spread[:, None], (PROTEINS, n))  # noqa: E731
    shared, group1, group2 = draw(bridges), draw(SAMPLES - bridges), draw(SAMPLES - bridges)
    group2[random.choice(PROTEINS, different, replace=False)] += 2.5
    truth = significant(group1, group2)

    # Errors of plate 2: of single proteins, of the measurement, and of the whole plate
    error = np.zeros(PROTEINS)
    error[random.choice(PROTEINS, shifted, replace=False)] = 2.5
    measured = [plate + random.normal(error[:, None], 0.15, plate.shape) for plate in (shared, group2)]
    measured = [plate + slope * plate for plate in measured]
    odd = random.choice(bridges, outliers, replace=False)
    measured[0][:, odd] += random.choice(OUTLIERS, outliers)

    answers = {"no bridging": measured[1], "median": measured[1] + np.median(shared - measured[0], axis=1)[:, None]}
    intercept, line, factor, _, _ = npx_bamboo.fit(shared, measured[0], np.zeros(shared.shape, bool))
    answers["bamboo"] = intercept + line * measured[1] + factor[:, None]
    result = {}
    for name, values in answers.items():
        found = significant(group1, values)
        result[name] = [(found == truth).mean(), found[truth].mean() if truth.any() else np.nan, (~found[~truth]).mean()]
    return result


def main():
    random = np.random.default_rng(1)
    rows = []
    for slope, outliers, bridges in itertools.product([0, 0.025, 0.05, 0.1], [0, 1, 2, 3], [5, 10, 15, 24]):
        if slope and outliers:
            continue
        studies = [one_study(random, bridges, slope, outliers, shifted, different) for shifted in (0, 10, 20) for different in (5, 15) for _ in range(REPEATS)]
        for name in studies[0]:
            accuracy, positive, negative = np.nanmean([study[name] for study in studies], axis=0) * 100
            rows.append({"plate_error": slope, "outlying_bridges": outliers, "bridges": bridges, "method": name, "accuracy": f"{accuracy:.1f}", "true_positive": f"{positive:.1f}", "true_negative": f"{negative:.1f}"})
    with open(pathlib.Path(sys.argv[1]) / "bridging.tsv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    find = {(row["plate_error"], row["outlying_bridges"], row["bridges"], row["method"]): row["accuracy"] for row in rows}
    print("| Error of the whole plate | Outlying bridge samples | Bridge samples | No bridging | Median | BAMBOO |\n| --- | --- | --- | --- | --- | --- |")
    for slope, outliers, bridges in dict.fromkeys(key[:3] for key in find):
        print(f"| {100 * slope:g}% | {outliers} | {bridges} |", " | ".join(find[slope, outliers, bridges, name] for name in ("no bridging", "median", "bamboo")), "|")


main()
