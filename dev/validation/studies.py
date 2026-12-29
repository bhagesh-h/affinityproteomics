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
            "feature_id": ids * people, "uniprot": ids * people, "assay": ids * people, "panel": "Explore", "block": "", "plate_id": np.repeat(samples["plate"], proteins),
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


def protein_groups(rng, folder):
    """Three groups of 25 proteins that rise and fall together, one of them higher in the cases. In every second study no protein follows another."""
    people, planted = 100, folder.name[-1] in "02468"
    samples = people_table(rng, people)
    case = (samples["group"] == "case").to_numpy()
    follows = rng.normal(0, 1, (people, 3)) + np.outer(case, [0.8, 0, 0])
    member = np.repeat([0, 1, 2, 3], [25, 25, 25, PROTEINS - 75])
    size = np.where(member[:, None] == np.arange(3), rng.uniform(0.4, 0.8, (PROTEINS, 1)), 0) * planted
    plate = samples["plate"].str[-1].astype(int).to_numpy() - 1
    values = rng.uniform(2, 8, PROTEINS) + rng.normal(0, 0.6, (people, PROTEINS)) + rng.normal(0, 0.3, (4, PROTEINS))[plate] + follows @ size.T
    truth = pd.DataFrame({"feature_id": names(PROTEINS), "group": np.where((member < 3) & planted, member + 1, 0)})
    models = [BASE | {"name": "groups"}]
    for turn in range(4):
        samples[f"random{turn}"] = rng.permutation(samples["group"])
        models.append(BASE | {"name": f"random{turn}", "trait": f"random{turn}"})
    write(folder, values, samples, models, truth)


def write_kinds(folder, blocks, samples, truth):
    folder.mkdir(parents=True)
    for name, values in blocks.items():
        table = pd.DataFrame(values.T.round(4), columns=samples["sample"], index=[f"{name}{index}" for index in range(values.shape[1])])
        table.to_csv(folder / f"study_block_{name}.tsv.gz", sep="\t", index_label="feature")
    samples.to_csv(folder / "samples.tsv", sep="\t", index=False)
    truth.to_csv(folder / "truth.tsv", sep="\t", index=False)


KINDS = {"proteins": 300, "rna": 1000, "metabolites": 100}


def patterns(rng, folder):
    """Patterns in several kinds of data, in one kind only, and from the two batches of the proteins. The last case has none that is shared."""
    where = {"shared by all": KINDS, "shared by two": ["proteins", "rna"], "only in the RNA": ["rna"], "batch of the proteins": ["proteins"]}
    alone = {"only in the proteins": ["proteins"], "only in the RNA": ["rna"], "only in the metabolites": ["metabolites"]}
    for name, people, plan in [(f"{people:03d}_people", people, where) for people in (15, 20, 30, 50, 100, 200)] + [("nothing_shared", 50, alone)]:
        samples = people_table(rng, people)
        batch = rng.permutation(np.arange(people) % 2)
        samples = samples.assign(sample=samples["sample_id"], plate=np.where(batch == 1, "Plate2", "Plate1"))
        truth = pd.DataFrame({pattern: 2.0 * batch - 1 if "batch" in pattern else rng.standard_normal(people) for pattern in plan})
        blocks = {}
        for kind, features in KINDS.items():
            blocks[kind] = rng.normal(0, 1, (people, features))
            for pattern, kinds in plan.items():
                if kind in kinds:
                    # A fifth of the features follows the pattern, which explains 20 to 50% of their differences
                    size = rng.uniform(0.5, 1, features) * rng.choice([-1, 1], features) * (rng.random(features) < 0.2)
                    blocks[kind] += np.outer(truth[pattern], size)
        write_kinds(folder / name, blocks, samples, truth.assign(sample=samples["sample"]))


def separation(rng, folder):
    """Two groups that no kind of data can separate, or that ten features of each kind separate a little."""
    for people in (30, 50, 100, 200):
        for name, difference in (("no difference", 0), ("difference in every kind of data", 0.5)):
            samples = people_table(rng, people)
            samples = samples.assign(sample=samples["sample_id"])
            case = (samples["group"] == "case").to_numpy()
            pattern = rng.standard_normal(people)
            blocks = {}
            for kind, features in KINDS.items():
                blocks[kind] = rng.normal(0, 1, (people, features)) + np.outer(pattern, 0.7 * (rng.random(features) < 0.2)) + difference * np.outer(case, np.arange(features) < 10)
            target = folder / f"{people:03d}_{name.replace(' ', '_')}"
            write_kinds(target, blocks, samples, pd.DataFrame({"people": [people], "case": [name]}))
            (target / "groups.model.json").write_text(json.dumps(BASE | {"name": "groups", "prediction": True}))


def prediction(rng, folder):
    """Traits that the proteins cannot predict, of three kinds, and two groups that differ in 20 proteins by half an SD."""
    for people in (60, 100, 200):
        samples = people_table(rng, people)
        case = (samples["group"] == "case").to_numpy()
        # Independent of the group, of the proteins and of the age
        samples["random"], samples["number"] = rng.permutation(samples["group"]), rng.normal(0, 1, people).round(4)
        samples["years"], samples["event"] = rng.exponential(5, people).round(3) + 0.01, (rng.random(people) < 0.6).astype(int)
        values = levels(rng, people) + 0.4 * np.outer(case, np.arange(PROTEINS) < 20)
        own = {"covariates": ["age"], "prediction": True}
        models = [
            BASE | own | {"name": "difference"},
            BASE | own | {"name": "no_groups", "trait": "random"},
            {"name": "no_number", "trait": "number", "trait_type": "continuous", "question": "Known answer"} | own,
            {"name": "no_time", "trait_type": "survival", "time": "years", "event": "event", "question": "Known answer"} | own,
        ]
        # The time to an event needs many minutes for each study with 200 people
        write(folder / f"{people:03d}_people", values, samples, models[: 4 if people < 200 else 3], pd.DataFrame({"people": [people]}))


STUDIES = {"no_effect": 200, "known_effects": 100, "uneven_plates": 50, "kinds_of_models": 40, "two_kinds_of_data": 1, "mediation": 300, "protein_groups": 200, "patterns": 40, "separation": 40, "prediction": 20}

if __name__ == "__main__":
    check, output = sys.argv[1], Path(sys.argv[2])
    seeds = np.random.SeedSequence([20261226, list(STUDIES).index(check)]).spawn(STUDIES[check])
    for number, seed in enumerate(seeds):
        globals()[check](np.random.default_rng(seed), output / f"{number:03d}")
    print(f"{check}: {len(seeds)} studies in {output}")
