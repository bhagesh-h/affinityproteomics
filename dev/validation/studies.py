#!/usr/bin/env python3
"""Make studies whose answer is known, to check the statistics of the pipeline. All values are made up.

Usage: studies.py <check> <output folder>

Every study is one folder with the values, the sample table, one or more models and the truth of each protein.
"""

import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

PROTEINS = 200
PLATE_SIZE = 25
BASE = {"trait": "group", "trait_type": "binary", "reference": "control", "question": "Known answer"}


def names(count):
    return [f"P{index:03d}" for index in range(count)]


def levels(rng, people, proteins=PROTEINS, noise=0.6):
    """Log2 values with patterns that many proteins share, as in real blood samples. Most proteins have an SD near 0.8."""
    shared = rng.standard_normal((people, 6)) @ rng.normal(0, 0.2, (6, proteins))
    return rng.uniform(2, 8, proteins) + shared + rng.normal(0, noise, (people, proteins))


def measure(values, share_below):
    """What the instrument reports: near the background, high and low levels become more and more alike."""
    lod = np.array([np.quantile(values[:, index], share) if share else values[:, index].min() - 3 for index, share in enumerate(share_below)])
    background = lod - 1
    return np.logaddexp2(values, background), np.logaddexp2(lod, background)


def write(folder, values, samples, models, truth, lod=None):
    folder.mkdir(parents=True)
    people, proteins = values.shape
    lod = np.full(proteins, -5.0) if lod is None else lod
    ids = names(proteins)
    long = pd.DataFrame(
        {
            "dataset": "study", "sample_id": np.repeat(samples["sample_id"], proteins), "sample_type": "SAMPLE", "assay_type": "assay",
            "feature_id": ids * people, "uniprot": ids * people, "assay": ids * people, "panel": "Explore", "plate_id": np.repeat(samples["plate"], proteins),
            "value": values.ravel(), "unit": "NPX", "below_lod": values.ravel() < np.tile(lod, people), "lod": np.tile(lod, people), "use": True,
        }
    )  # fmt: skip
    long.to_parquet(folder / "npx.parquet", index=False)
    samples.assign(dataset="study").to_csv(folder / "samples.tsv", sep="\t", index=False)
    for model in models:
        (folder / f"{model['name']}.model.json").write_text(json.dumps(model))
    truth.to_csv(folder / "truth.tsv", sep="\t", index=False)


def people_table(rng, people, group=None):
    plates = np.repeat([f"Plate{index + 1}" for index in range(-(-people // PLATE_SIZE))], PLATE_SIZE)[:people]
    group = rng.permutation(np.arange(people) % 2) if group is None else group
    ids = [f"S{index:03d}" for index in range(people)]
    return pd.DataFrame({"sample_id": ids, "subject_id": ids, "plate": plates, "group": np.where(group == 1, "case", "control"), "age": rng.normal(55, 10, people).round(1)})


def no_effect(rng, folder):
    """Groups at random: nothing should be found."""
    samples = people_table(rng, 80)
    values = levels(rng, 80) + 0.02 * (samples["age"].to_numpy()[:, None] - 55) * (rng.random(PROTEINS) < 0.3)
    truth = pd.DataFrame({"feature_id": names(PROTEINS), "contrast": "case-control", "truth": 0.0, "kind": "unchanged", "model": "groups"})
    write(folder, values, samples, [BASE | {"name": "groups", "covariates": ["age"]}], truth)


def known_effects(rng, folder):
    """40 of 200 proteins differ, with up to 60% of the values below the LOD. 20 others look different for a technical reason."""
    samples = people_table(rng, 100)
    case = (samples["group"] == "case").to_numpy(copy=True)
    # The groups are a little uneven on one plate, where some assays failed
    last = (samples["plate"] == "Plate4").to_numpy()
    move = rng.choice(np.flatnonzero(last & ~case), 5, replace=False)
    swap = rng.choice(np.flatnonzero(~last & case), 5, replace=False)
    case[move], case[swap] = True, False
    samples["group"] = np.where(case, "case", "control")
    kind = np.array(["changed"] * 40 + ["failed plate"] * 10 + ["outliers"] * 10 + ["unchanged"] * 140)
    effect = np.where(kind == "changed", rng.choice([-0.6, 0.6], PROTEINS), 0.0)
    values = levels(rng, 100) + np.outer(case, effect)
    below = np.tile([0, 0.2, 0.4, 0.6], PROTEINS // 4)
    measured, lod = measure(values, below)
    measured[np.ix_(last, kind == "failed plate")] += 1.5
    for index in np.flatnonzero(kind == "outliers"):
        measured[rng.choice(100, 3, replace=False), index] += rng.uniform(3, 6, 3)
    truth = pd.DataFrame({"feature_id": names(PROTEINS), "contrast": "case-control", "truth": effect, "kind": kind, "below": below, "model": "groups"})
    write(folder, measured, samples, [BASE | {"name": "groups"}], truth, lod)


def uneven_plates(rng, folder):
    """Most cases are on the first plates, and every plate has its own shift."""
    people = 100
    plate = np.repeat(range(4), PLATE_SIZE)
    case = np.concatenate([rng.permutation(PLATE_SIZE) < count for count in (20, 15, 10, 5)]).astype(int)
    samples = people_table(rng, people, case)
    effect = np.where(np.arange(PROTEINS) < 30, rng.choice([-0.6, 0.6], PROTEINS), 0.0)
    values = levels(rng, people) + np.outer(case, effect) + rng.normal(0, 0.4, (4, PROTEINS))[plate]
    models = [BASE | {"name": "with_plate", "covariates": ["@plate"]}, BASE | {"name": "without_plate"}]
    truth = pd.concat([pd.DataFrame({"feature_id": names(PROTEINS), "contrast": "case-control", "truth": effect, "kind": np.where(effect, "changed", "unchanged"), "model": model["name"]}) for model in models])
    write(folder, values, samples, models, truth)


def kinds_of_models(rng, folder):
    """Stages in order, a number, a difference between subgroups, two visits of each person, and time to an event."""
    people = 120
    samples = people_table(rng, people)
    case = (samples["group"] == "case").to_numpy()
    stage, sex = rng.integers(0, 3, people), rng.permutation(np.arange(people) % 2)
    samples["stage"], samples["sex"] = np.array(["none", "mild", "severe"])[stage], np.array(["female", "male"])[sex]
    planted = np.arange(PROTEINS) < 60
    draw = lambda size: np.where(planted, rng.normal(0, size, PROTEINS), 0.0)
    by_stage, by_age, by_group, extra = draw(0.3), draw(0.02), draw(0.5), draw(0.6)
    values = levels(rng, people) + np.outer(stage, by_stage) + np.outer(samples["age"] - 55, by_age) + np.outer(case, by_group) + np.outer(case * sex, extra)
    models = [
        BASE | {"name": "stages", "trait": "stage", "trait_type": "ordinal", "levels": ["none", "mild", "severe"], "covariates": ["age", "group", "sex"]},
        BASE | {"name": "number", "trait": "age", "trait_type": "continuous", "unit_size": 10, "covariates": ["group", "sex", "stage"]},
        BASE | {"name": "subgroups", "interaction": "sex", "covariates": ["age", "stage"]},
    ]
    for model in models[:2]:
        del model["reference"]
    # The first two models do not know that the group effect depends on the sex. This only adds noise, because nobody was chosen by it
    rows = [("stages", "stage", by_stage), ("number", "age", 10 * by_age), ("subgroups", "case-control in sex female", by_group), ("subgroups", "case-control in sex male", by_group + extra), ("subgroups", "case-control difference male-female", extra)]
    truth = pd.concat([pd.DataFrame({"feature_id": names(PROTEINS), "model": model, "contrast": contrast, "truth": effect, "kind": np.where(planted, "changed", "unchanged")}) for model, contrast, effect in rows])
    write(folder / "one_visit", values, samples, models, truth)

    # Two visits. A person differs from others more than from themselves
    both = pd.concat([samples.head(60).assign(visit=visit, sample_id=lambda table, visit=visit: table["sample_id"] + visit) for visit in ("V1", "V2")], ignore_index=True)
    second, member = (both["visit"] == "V2").to_numpy(), np.tile(case[:60], 2)
    own = np.tile(levels(rng, 60), (2, 1))
    by_visit, by_member = draw(0.3), draw(0.5)
    values = own + rng.normal(0, 0.4, own.shape) + np.outer(second, by_visit) + np.outer(member, by_member)
    models = [
        BASE | {"name": "visits", "trait": "visit", "reference": "V1", "random": ["subject_id"], "covariates": ["group"]},
        BASE | {"name": "people_twice", "random": ["subject_id"], "covariates": ["visit"]},
    ]
    rows = [("visits", "V2-V1", by_visit), ("people_twice", "case-control", by_member)]
    truth = pd.concat([pd.DataFrame({"feature_id": names(PROTEINS), "model": model, "contrast": contrast, "truth": effect, "kind": np.where(planted, "changed", "unchanged")}) for model, contrast, effect in rows])
    write(folder / "two_visits", values, both, models, truth)

    # Only one protein changes the risk, because the effect of one protein alone is smaller if others also change the risk
    people, proteins = 150, 40
    samples = people_table(rng, people)
    values = rng.uniform(2, 8, proteins) + rng.normal(0, 0.8, (people, proteins))
    risk = np.where(np.arange(proteins) == 0, 0.6, 0.0)
    time = rng.exponential(1 / (0.1 * np.exp((values - values.mean(axis=0)) @ risk)))
    end = rng.uniform(5, 15, people)
    samples["years"], samples["event"] = np.maximum(np.minimum(time, end), 0.01).round(3), (time <= end).astype(int)
    truth = pd.DataFrame({"feature_id": names(proteins), "model": "time_to_event", "contrast": "event per NPX", "truth": risk, "kind": np.where(risk, "changed", "unchanged")})
    write(folder / "time", values, samples, [{"name": "time_to_event", "question": "Known answer", "trait_type": "survival", "time": "years", "event": "event", "covariates": ["age"]}], truth)


def two_kinds_of_data(rng, folder):
    """Results of gene sets for proteins and RNA of the same people, which go together also without any effect. 500 studies for each case."""
    folder.mkdir(parents=True)
    upper = np.vectorize(lambda z: math.erfc(abs(z) / 2**0.5))
    for name, related, share, effect in (
        ("nothing planted, independent", 0, 0, (0, 0)), ("nothing planted, dependent", 0.3, 0, (0, 0)), ("nothing planted, strongly dependent", 0.6, 0, (0, 0)),
        ("same direction in both", 0.3, 0.1, (2.8, 2.8)), ("opposite directions", 0.3, 0.1, (3.5, -3.5)), ("only in the proteins", 0.3, 0.1, (4.5, 0)),
    ):  # fmt: skip
        own = folder / name.replace(", ", "_").replace(" ", "_")
        own.mkdir()
        parts = ([], [], [])
        for study in range(500):
            z = rng.multivariate_normal([0, 0], [[1, related], [related, 1]], 100)
            hit = np.arange(100) < 100 * share
            z[hit] += effect
            for kind in (0, 1):
                p = upper(z[:, kind])
                order = np.argsort(p)
                fdr = np.empty(100)
                fdr[order] = np.minimum.accumulate((p[order] * 100 / np.arange(1, 101))[::-1])[::-1]
                parts[kind].append(pd.DataFrame({"contrast": f"study {study}", "collection": "sets", "set": names(100), "direction": np.where(z[:, kind] > 0, "higher", "lower"), "p": p, "fdr": fdr, "measured": 10, "carried_by": ""}))
            # Sets with opposite effects have no joint effect
            parts[2].append(pd.DataFrame({"contrast": f"study {study}", "set": names(100), "truth": hit * float(sum(effect) != 0), "case": name}))
        for part, file in zip(parts, ("protein_sets.tsv", "rna_sets.tsv", "truth.tsv"), strict=True):
            pd.concat(part).to_csv(own / file, sep="\t", index=False)
        for file in ("protein_results.tsv", "rna_results.tsv"):
            (own / file).write_text("feature_id\tuniprot\tassay\tcontrast\n")


def mediation(rng, folder):
    """An exposure changes ten proteins, and one of them can change the outcome. In the last case the outcome changes the protein."""
    people, proteins = 200, 40
    for name, through, direct in (("all through the protein", 0.4, 0), ("half through the protein", 0.4, 0.4), ("nothing through a protein", 0, 0.8), ("outcome changes the protein", 0, 0.8)):
        samples = people_table(rng, people)
        exposed = (samples["group"] == "case").to_numpy()
        # The proteins do not depend on each other. If they did, neighbours of the right protein would be on the way as well
        values = 5 + rng.normal(0, 0.8, (people, proteins)) + np.outer(exposed, np.arange(proteins) < 10) * 0.8
        outcome = direct * exposed + through / 0.8 * values[:, 0] + rng.normal(0, 1, people)
        if name == "outcome changes the protein":
            values[:, 0] = 5 + 0.6 * outcome + rng.normal(0, 0.8, people)
        samples["outcome"] = outcome.round(4)
        kind = np.where(np.arange(proteins) == 0, name, "not on the way")
        truth = pd.DataFrame({"feature_id": names(proteins), "model": "path", "truth": np.where(np.arange(proteins) == 0, through, 0), "kind": kind, "case": name})
        model = BASE | {"name": "path", "covariates": ["age"], "mediation": {"outcome": "outcome", "outcome_type": "continuous", "order": "in_time" if through else "exploratory"}}
        write(folder / name.replace(" ", "_"), values, samples, [model], truth)


STUDIES = {"no_effect": 200, "known_effects": 100, "uneven_plates": 50, "kinds_of_models": 40, "two_kinds_of_data": 1, "mediation": 300}

if __name__ == "__main__":
    check, output = sys.argv[1], Path(sys.argv[2])
    seeds = np.random.SeedSequence([20261226, list(STUDIES).index(check)]).spawn(STUDIES[check])
    for number, seed in enumerate(seeds):
        globals()[check](np.random.default_rng(seed), output / f"{number:03d}")
    print(f"{check}: {len(seeds)} studies in {output}")
