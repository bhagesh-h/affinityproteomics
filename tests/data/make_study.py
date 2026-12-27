#!/usr/bin/env python3
"""Study of the test profile (tests/data/study): one study that uses all steps of the pipeline.

    python3 tests/data/make_study.py <MGH folder> <proteinatlas.tsv.zip> tests/data/study

Real data, CC BY 4.0, of COVID-19 patients of the Massachusetts General Hospital:
    Filbin and others, 2021, https://doi.org/10.17632/nf853r8xsj.2
    LaSalle and others, 2022, https://doi.org/10.5281/zenodo.7076472
    The folder needs the files listed in FILES. The archive MGH_Olink_COVID_Apr_27_2021.tar.gz must be unpacked.
Gene positions: Human Protein Atlas 24.0, CC BY-SA 4.0.

What is changed or made up, because no public study has it:
    - Two batches. The people of plates 5 and 6 are the second one. 20 people of the first batch are in it once more, with
      noise added. Every assay of the second batch is shifted by its own amount (batch_shift.csv).
    - `age` is the middle of the published age group.
    - `days` and `discharged`: the visit window in which a patient was first seen as discharged.
    - The genotypes, the genetic studies and the published variants. No genotype of a real person is used.
The people that are not part of the test study give the independent results: replication.csv, disease_profiles.csv and
score_models.csv.
"""

import gzip
import io
import math
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

SOURCE, ATLAS, OUT = map(Path, sys.argv[1:4])
FILES = {
    "npx": "data/unpacked/MGH_COVID_OLINK_NPX.txt",
    "clinical": "data/unpacked/MGH_COVID_Clinical_Info.txt",
    "somascan": "data/Somalogic_Proteomics.xlsx",
    "rna": "rna/Neutrophil_RNAseq_Count_Matrix.txt.gz",
    "cells": "rna/unpacked/TableS1.xlsx",
    "sets": "rna/neutrophil_state_gene_sets.gmt",
}
FIRST, SECOND = ["Plate1", "Plate2", "Plate3"], ["Plate5", "Plate6"]
BRIDGES = 20
AGE = {"1": 27, "2": 43, "3": 57, "4": 72, "5": 85}
YES_NO = {"0": "no", "1": "yes"}
# Proteins with a made-up variant next to their gene
VARIANTS = ["IL6R", "PCSK9", "CD33", "VEGFA", "CCL2", "TNFRSF1A", "MMP3", "CD40"]
# Regions of the made-up genetic studies: variants of the protein and of the disease with their strength
SPOTS, LEAD = 81, 40
REGIONS = {"IL6R": ({LEAD: 22}, {LEAD: 11}), "PCSK9": ({LEAD: 22, 65: 14}, {LEAD: 10, 65: 7}), "CD33": ({LEAD: 22}, {58: 12}), "CD40": ({LEAD: 22}, {})}
CELLS = {
    "Mature_Neutrophil": "cell_neutrophil_mature", "Immature_Neutrophil": "cell_neutrophil_immature", "Monocyte": "cell_monocyte",
    "T_NK": "cell_t_nk", "B": "cell_b", "Plasmablast": "cell_plasmablast",
}  # fmt: skip
rng = np.random.default_rng(1536)


def packed(name, text):
    (OUT / name).write_bytes(gzip.compress(text.encode(), mtime=0))


def table(name, frame, **options):
    frame.to_csv(OUT / name, index=False, lineterminator="\n", **options)


def people():
    """One row for each sample, with the clinical data."""
    clinical = pd.read_csv(SOURCE / FILES["clinical"], sep=";", dtype=str)
    npx = pd.read_csv(SOURCE / FILES["npx"], sep=";", dtype={"SampleID": "str", "subject_id": "str", "Timepoint": "str", "Index": "str"})
    npx["plate"] = npx["PlateID"].str.split("_").str[1]
    wells = npx[["SampleID", "subject_id", "Timepoint", "plate"]].drop_duplicates()
    samples = wells[wells["subject_id"].notna()].merge(clinical, on="subject_id", validate="many_to_one")
    out = pd.DataFrame({"sample_id": samples["SampleID"], "subject_id": "P" + samples["subject_id"].str.zfill(3), "timepoint": samples["Timepoint"], "plate": samples["plate"]})
    out["covid"] = samples["COVID"].map({"0": "negative", "1": "positive"})
    out["severity"] = samples["Acuity_max"].map({"1": "severe", "2": "severe"}).fillna("mild")
    out["severe"] = (out["severity"] == "severe").astype(int)
    out["course"] = samples["Acuity_max"].map({"1": "died", "2": "ventilated", "3": "oxygen", "4": "hospital", "5": "discharged"})
    out["age"] = samples["Age_cat"].map(AGE)
    for name, column in {"heart": "HEART", "kidney": "KIDNEY", "diabetes": "DIABETES"}.items():
        out[name] = samples[column].map(YES_NO)
    out["days"], out["discharged"] = 28, 0
    for column, day in (("Acuity_28", 28), ("Acuity_7", 7), ("Acuity_3", 3), ("Acuity_0", 1)):
        home = samples[column] == "5"
        out.loc[home, ["days", "discharged"]] = [day, 1]
    return npx, out


def effects(values, design):
    """Difference and standard error for each protein with least squares. The first column of the design is tested."""
    x = np.column_stack([design.to_numpy(float), np.ones(len(design))])
    y = values.to_numpy(float)
    inverse = np.linalg.inv(x.T @ x)
    beta = inverse @ x.T @ y
    spread = ((y - x @ beta) ** 2).sum(axis=0) / (len(x) - x.shape[1])
    return pd.DataFrame({"effect": beta[0], "se": np.sqrt(spread * inverse[0, 0])}, index=values.columns)


def corrected(p):
    order = np.argsort(p)
    ranked = np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    out = np.empty(len(p))
    out[order] = np.minimum(ranked, 1)
    return out


def other_people(wide, samples, proteins):
    """Results of the people that are not in the test study."""
    samples = samples.set_index("sample_id").loc[wide.index]
    clinical = pd.DataFrame({"age": samples["age"] / 10, **{name: (samples[name] == "yes") * 1 for name in ("heart", "kidney", "diabetes")}})
    single = proteins.drop_duplicates("uniprot")
    wide = wide[single["OlinkID"]].set_axis(single["uniprot"], axis=1)
    sick = samples["covid"] == "positive"
    covid = effects(wide, clinical.assign(trait=sick * 1)[["trait", *clinical]])
    severe = effects(wide[sick], clinical[sick].assign(trait=samples.loc[sick, "severe"])[["trait", *clinical]])
    parts = [part.assign(model=name).rename_axis("uniprot").reset_index()[["model", "uniprot", "effect", "se"]] for name, part in (("covid", covid), ("severity", severe))]
    table("replication.csv", pd.concat(parts), float_format="%.4f")

    profiles = []
    for name, label in (("kidney", "kidney disease"), ("diabetes", "diabetes"), ("heart", "heart disease")):
        found = effects(wide, clinical[[name, *[other for other in clinical if other != name]]].assign(covid=sick * 1))
        p = np.array([math.erfc(abs(z) / math.sqrt(2)) for z in found["effect"] / found["se"]])
        profiles.append(found.assign(profile=label, fdr=corrected(p)).rename_axis("uniprot").reset_index()[["profile", "uniprot", "effect", "fdr"]])
    table("disease_profiles.csv", pd.concat(profiles), float_format="%.4g")

    rows = []
    aged = effects(wide, clinical[["age", "heart", "kidney", "diabetes"]])
    for name, part, target, predicts in (("severity_score", severe, samples["severe"], "other"), ("protein_age", aged, samples["age"], "age")):
        best = (part["effect"] / part["se"]).abs().nlargest(12).index
        mean, sd = wide[best].mean(), wide[best].std()
        scaled = (wide[best] - mean) / sd
        # Ridge regression, so that proteins that rise together share the weight
        weight = np.linalg.solve(scaled.T @ scaled + 50 * np.eye(12), scaled.T @ (target - target.mean()))
        source = "people of the same study that are not in the test study"
        rows += [[name, "olink", "explore1536", one, weight[i], mean[one], sd[one], target.mean(), predicts, source, "CC BY 4.0"] for i, one in enumerate(best)]
    table("score_models.csv", pd.DataFrame(rows, columns="score platform product uniprot coefficient mean sd intercept predicts source licence".split()), float_format="%.4f")


def genetics(wide, samples, proteins):
    """Made-up genotypes that follow the protein values, and studies of the same variants."""
    with zipfile.ZipFile(ATLAS) as archive:
        atlas = pd.read_csv(io.BytesIO(archive.read(archive.namelist()[0])), sep="\t", dtype=str, keep_default_na=False)
    atlas = atlas[atlas["Chromosome"].str.fullmatch(r"\d+")].drop_duplicates("Gene").set_index("Gene")
    place = {gene: (int(atlas.at[gene, "Chromosome"]), int(atlas.at[gene, "Position"].split("-")[0])) for gene in atlas.index}
    persons, size = list(samples["subject_id"]), len(samples)
    by_name = proteins.drop_duplicates("Assay").set_index("Assay")
    found = {}

    def copies(latent):
        share = rng.uniform(0.25, 0.5)
        rank = latent.argsort().argsort() / size
        return (rank >= (1 - share) ** 2).astype(int) + (rank >= 1 - share**2)

    for gene in VARIANTS:
        chromosome, start = place[gene]
        own = wide[by_name.at[gene, "OlinkID"]].to_numpy()
        lead = 0.85 * (own - own.mean()) / own.std() + 0.5 * rng.normal(size=size)
        lead = (lead - lead.mean()) / lead.std()
        chain = {LEAD: lead}
        for step in (1, -1):
            for at in range(LEAD + step, SPOTS if step == 1 else -1, step):
                chain[at] = 0.9 * chain[at - step] + math.sqrt(1 - 0.81) * rng.normal(size=size)
        for at in range(SPOTS):
            found[chromosome, start - 82000 + 2000 * at] = copies(chain[at])
    genes = [one for one in proteins["Assay"] if one in place and one not in VARIANTS]
    for gene in rng.choice(genes, 1400, replace=False):
        chromosome, start = place[gene]
        found.setdefault((chromosome, start - int(rng.integers(5_000, 90_000))), copies(rng.normal(size=size)))
    found = dict(sorted(found.items()))
    lines = ["##fileformat=VCFv4.2", "##source=made up for the tests of affinityproteomics, not the genotypes of any person"]
    lines += [f"##contig=<ID={one}>" for one in sorted({chromosome for chromosome, _ in found})]
    lines += ['##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *(f"G{one[1:]}" for one in persons)])]
    lines += ["\t".join([str(chromosome), str(position), ".", "A", "G", ".", "PASS", ".", "GT", *(("0/0", "0/1", "1/1")[one] for one in calls)]) for (chromosome, position), calls in found.items()]
    packed("genotypes.vcf.gz", "\n".join(lines) + "\n")
    table("genotype_samples.csv", pd.DataFrame({"genotype_id": ["G" + one[1:] for one in persons], "subject_id": persons}))

    head = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "effect_allele_frequency", "beta", "standard_error", "p_value"]
    published, disease, known, consequences = [], [], [], []
    for gene in VARIANTS:
        chromosome, start = place[gene]
        uniprot = by_name.at[gene, "UniProt"]
        spots = [start - 82000 + 2000 * at for at in range(SPOTS)]
        calls = np.array([found[chromosome, spot] for spot in spots], dtype=float)
        frequency = calls.mean(axis=1) / 2
        scaled = (calls - calls.mean(axis=1, keepdims=True)) / calls.std(axis=1, keepdims=True) / math.sqrt(size)
        # The study of this run has the same variant, except for the last protein
        lead = LEAD if gene != VARIANTS[-1] else SPOTS - 1
        known.append([uniprot, chromosome, spots[lead], "G", "A", round(frequency[lead], 4), 0.8, 0.02, 1e-40])
        if gene not in REGIONS:
            continue
        for acts, people, rows, start_of_row in ((REGIONS[gene][0], 10000, published, [uniprot, gene]), (REGIONS[gene][1], 50000, disease, [])):
            hidden = sum((z * scaled[at] for at, z in acts.items()), np.zeros(size)) + rng.normal(size=size)
            for at, z in enumerate(scaled @ hidden):
                error = 1 / math.sqrt(2 * frequency[at] * (1 - frequency[at]) * people)
                rows.append([*start_of_row, chromosome, spots[at], "G", "A", f"{frequency[at]:.4f}", f"{z * error:.6f}", f"{error:.6f}", f"{math.erfc(abs(z) / math.sqrt(2)):.3e}", *(["yes"] if start_of_row else [])])
        consequences.append([chromosome, spots[LEAD], "A", "G", gene, "missense_variant" if gene == "CD33" else "upstream_gene_variant"])
    packed("protein_study.tsv.gz", pd.DataFrame(published, columns=["uniprot", "protein", *head, "cis"]).to_csv(sep="\t", index=False, lineterminator="\n"))
    packed("disease_study.tsv.gz", pd.DataFrame(disease, columns=head).to_csv(sep="\t", index=False, lineterminator="\n"))
    table("published_pqtl.csv", pd.DataFrame(known, columns=["uniprot", *head]))
    table("variant_consequences.csv", pd.DataFrame(consequences, columns=["chromosome", "position", "ref", "alt", "gene", "consequence"]))
    (OUT / "genetic_studies.csv").write_text(
        "role,name,file,type,n,case_fraction,build,ancestry,people,model,source\n"
        "protein,this_study,own,quantitative,,,GRCh38,EUR,,,made up\n"
        "protein,other_study,protein_study.tsv.gz,quantitative,10000,,GRCh38,EUR,,,made up\n"
        "outcome,made_up_disease,disease_study.tsv.gz,binary,50000,0.3,GRCh38,EUR,separate,severity,made up\n"
        "linkage,these_people,own,,,,GRCh38,EUR,,,made up\n"
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    npx, samples = people()
    proteins = npx[["OlinkID", "UniProt", "Assay"]].drop_duplicates("OlinkID").sort_values("OlinkID").rename(columns={"UniProt": "uniprot"})
    counts = pd.read_csv(SOURCE / FILES["rna"], sep="\t")
    day = samples[samples["timepoint"] == "D0"]
    with_rna = day[day["sample_id"].isin(counts.columns)]
    first = with_rna[with_rna["plate"].isin(FIRST)]
    second = with_rna[with_rna["plate"].isin(SECOND)]
    bridges = first.sample(BRIDGES, random_state=1)
    later = samples[samples["timepoint"].isin(["D3", "D7"]) & samples["plate"].isin(FIRST) & samples["subject_id"].isin(first["subject_id"]) & (samples["covid"] == "positive")]

    # --- proteins of the two batches ---
    wells = npx["Timepoint"].isna()
    one = npx[npx["SampleID"].isin([*first["sample_id"], *later["sample_id"]]) | (wells & npx["plate"].isin(FIRST))]
    two = npx[npx["SampleID"].isin(second["sample_id"]) | (wells & npx["plate"].isin(SECOND))]
    again = npx[npx["SampleID"].isin(bridges["sample_id"])].copy()
    again["NPX"] += rng.normal(0, 0.15, len(again))
    again[["PlateID", "plate"]] = ["20200772_Plate5", "Plate5"]
    again["SampleID"] = again["SampleID"] + "_again"
    two = pd.concat([two, again], ignore_index=True)
    shift = pd.Series(rng.normal(0.4, 0.4, len(proteins)).round(3), index=proteins["OlinkID"])
    two["NPX"] = (two["NPX"] + two["OlinkID"].map(shift)).round(4)
    two["LOD"] = (two["LOD"] + two["OlinkID"].map(shift)).round(4)
    table("batch_shift.csv", shift.rename("shift").rename_axis("OlinkID").reset_index())
    for name, part in (("first_batch", one), ("second_batch", two)):
        part = part.drop(columns=["subject_id", "Timepoint", "plate"]).sort_values(["OlinkID", "PlateID", "SampleID", "Index"], kind="stable")
        part.to_parquet(OUT / f"{name}.parquet", index=False, compression="zstd", compression_level=19)
    (OUT / "samplesheet.csv").write_text("dataset,npx_file,product,matrix\nfirst_batch,first_batch.parquet,explore1536,plasma_edta\nsecond_batch,second_batch.parquet,explore1536,plasma_edta\n")

    # --- samples ---
    everybody = pd.concat([first, later, second]).assign(dataset=lambda t: np.where(t["plate"].isin(FIRST), "first_batch", "second_batch"), is_bridge="")
    twice = bridges.assign(dataset="second_batch", sample_id=lambda t: t["sample_id"] + "_again", is_bridge="true")
    everybody.loc[everybody["sample_id"].isin(bridges["sample_id"]), "is_bridge"] = "true"
    study = pd.concat([first, second])
    share = pd.read_excel(SOURCE / FILES["cells"], sheet_name="1I-Genomic Parameters").set_index("Public.Sample.ID")[list(CELLS)].rename(columns=CELLS).astype(float).round(4)
    out = pd.concat([everybody, twice]).merge(share, left_on="sample_id", right_index=True, how="left")
    out["omics_id"] = out["sample_id"].where(out["sample_id"].isin(study["sample_id"]), "")
    out["patients_first_day"] = np.where((out["covid"] == "positive") & (out["timepoint"] == "D0"), "yes", "no")
    out = out.drop(columns="plate").sort_values(["dataset", "subject_id", "timepoint"])
    table("samples.csv", out[["dataset", "sample_id", "subject_id", "timepoint", "is_bridge", *[c for c in out if c not in ("dataset", "sample_id", "subject_id", "timepoint", "is_bridge")]]])

    # --- RNA and SomaScan of the first day ---
    ids = list(study["sample_id"])
    rna = counts.dropna(subset=["Symbol"]).set_index("Symbol")[ids]
    rna = rna / rna.sum() * 1e6
    rna = rna.loc[rna.mean(axis=1).sort_values(ascending=False).index]
    rna = rna[~rna.index.duplicated() & (rna >= 1).mean(axis=1).ge(0.2).to_numpy()]
    spread = np.log2(rna + 1).var(axis=1).sort_values(ascending=False)
    chosen = sorted(set(spread.index[:3000]) | (set(rna.index) & set(proteins["Assay"])))
    packed("rna.tsv.gz", rna.loc[chosen].to_csv(sep="\t", index_label="gene", float_format="%.3g", lineterminator="\n"))
    soma = pd.read_excel(SOURCE / FILES["somascan"], header=None, dtype=object)
    names = soma.iloc[0, 3:].astype(str)
    soma.index = soma[0].astype(str) + "_D" + soma[1].astype(str)
    gene = proteins.drop_duplicates("uniprot").set_index("uniprot")["Assay"]
    keep = names[names.isin(gene.index) & ~names.duplicated()]
    present = [one for one in ids if one in soma.index]
    values = soma.loc[~soma.index.duplicated()].loc[present, keep.index].astype(float).T
    values = values.loc[values.var(axis=1).sort_values(ascending=False).index[:600]]
    values.insert(0, "gene", keep[values.index].map(gene))
    values.insert(0, "uniprot", keep[values.index])
    packed("somascan.tsv.gz", values.sort_values("uniprot").to_csv(sep="\t", index=False, float_format="%.2f", lineterminator="\n"))
    (OUT / "omics.csv").write_text("name,type,matrix,is_log_scale,sample_column\nneutrophil_rna,rna,rna.tsv.gz,false,omics_id\nsomascan,other,somascan.tsv.gz,true,omics_id\n")
    sets = [line.split("\t") for line in (SOURCE / FILES["sets"]).read_text().splitlines()]
    measured = set(proteins["Assay"])
    sets = [[row[0], "https://doi.org/10.5281/zenodo.7076472", *sorted(measured & set(row[2:]))] for row in sets if len(measured & set(row[2:])) >= 8]
    (OUT / "score_sets.gmt").write_text("".join("\t".join(row) + "\n" for row in sets))

    wide = npx[~wells].pivot(index="SampleID", columns="OlinkID", values="NPX")
    rest = day[~day["subject_id"].isin(study["subject_id"])]
    other_people(wide.loc[rest["sample_id"]].fillna(wide.mean()), samples, proteins)
    genetics(wide.loc[study["sample_id"]].fillna(wide.mean()), study, proteins.rename(columns={"uniprot": "UniProt"}))
    print(f"{len(first)} and {len(second)} people, {len(later)} later visits, {len(rest)} other people, {len(chosen)} genes, {len(values)} SomaScan proteins, {len(sets)} sets")
    print(study.groupby(["covid", "severity"]).size())


main()
