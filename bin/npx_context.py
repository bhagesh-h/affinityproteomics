#!/usr/bin/env python3
"""What is known about each measured protein: function, place in the body, and links to other measured proteins.

The sources have a fixed version and a checksum. The user can give the table of an earlier
run instead, then nothing is downloaded. The table never changes a result.
"""

import argparse
import gzip
import io
import re
import sys
import zipfile
from pathlib import Path

import pandas as pd
import yaml
from npx_common import InputError, download, read_atlas, run, write_tsv

COLUMNS = ["uniprot", "assay", "name", "function", "location", "tissues", "tissue_specificity", "blood_cells", "drug_target", "linked_to", "drugs", "drug_stage", "drug_diseases"]
MIN_SCORE = 700  # STRING calls links with this score or more highly reliable
LONGEST = 220  # characters of the function
LINKS = ["protein_1", "protein_2", "score", "signal", "receptor", "blocks_receptor"]
# Stages of a drug in Open Targets, the most advanced first. "Approved" includes drugs whose approval was withdrawn later
STAGES = {"APPROVAL": "approved", "PREAPPROVAL": "before approval", "PHASE_3": "phase 3", "PHASE_2_3": "phase 2", "PHASE_2": "phase 2", "PHASE_1_2": "phase 1", "PHASE_1": "phase 1", "EARLY_PHASE_1": "phase 1"}


def first_sentences(text):
    """The start of a longer text, cut at the end of a sentence."""
    text = re.sub(r"\s*\((?:Probable|By similarity|PubMed:[^)]*)\)", "", text).strip()
    if len(text) <= LONGEST:
        return text
    ends = [match.end() for match in re.finditer(r"[a-z0-9)]\.(?= [A-Z])", text[:LONGEST])]
    return text[: ends[-1]] if ends else text[:LONGEST].rsplit(" ", 1)[0] + " ..."


def read_string(info, links):
    """Function of each gene, and the reliable links as pairs of gene names."""
    names, functions = {}, {}
    with gzip.open(io.BytesIO(info), "rt", encoding="utf-8") as handle:
        next(handle)
        for line in handle:
            protein, gene, _, text = line.rstrip("\n").split("\t")
            names[protein] = gene
            # The text starts with the name of the protein
            functions[gene] = first_sentences(text.split("; ", 1)[1]) if "; " in text else ""
    pairs = []
    with gzip.open(io.BytesIO(links), "rt", encoding="utf-8") as handle:
        next(handle)
        for line in handle:
            one, other, score = line.split()
            if int(score) >= MIN_SCORE and one < other:
                pairs.append((names[one], names[other], int(score)))
    return functions, pd.DataFrame(pairs, columns=["protein_1", "protein_2", "score"])


def read_signals(interactions, complexes):
    """UniProt IDs of each signal and of each part of its receptor. Small molecules are left out: their enzymes are not the signal."""
    table = pd.read_csv(io.BytesIO(interactions), dtype=str, keep_default_na=False)
    table = table[(table["is_ppi"].str.lower() == "true") & (table["directionality"] == "Ligand-Receptor")]
    parts = pd.read_csv(io.BytesIO(complexes), dtype=str, keep_default_na=False).set_index("complex_name")
    parts = {name: [one for one in row if one] for name, row in zip(parts.index, parts.filter(regex=r"^uniprot_").to_numpy(), strict=True)}
    pairs = [
        (signal, receptor, "yes" if row.modulatory_effect == "Inhibitory" else "no")
        for row in table.itertuples()
        for signal in parts.get(row.partner_a, [row.partner_a])
        for receptor in parts.get(row.partner_b, [row.partner_b])
    ]
    return pd.DataFrame(pairs, columns=["signal", "receptor", "blocks_receptor"]).drop_duplicates(["signal", "receptor"])


def read_drugs(targets, molecules, diseases, limit=3):
    """Drugs that act on each gene (Ensembl ID), the most advanced first, and what they were tested for."""
    names = pd.read_parquet(io.BytesIO(diseases), columns=["id", "name"]).set_index("id")["name"]
    drugs = pd.read_parquet(io.BytesIO(molecules), columns=["id", "name", "parentId", "maximumClinicalStage"]).set_index("id")
    # A salt is the same drug as the substance in it
    parent = drugs["parentId"].where(drugs["parentId"].isin(drugs.index)).dropna()
    table = pd.read_parquet(io.BytesIO(targets), columns=["drugId", "targetId", "diseases"])
    # The stage of the drug itself, not of this table: there, aspirin counts as withdrawn because of a single product
    own = table["drugId"].map(parent).fillna(table["drugId"])
    table = table.assign(drug=own.map(drugs["name"]), stage=own.map(drugs["maximumClinicalStage"]).map(STAGES)).dropna(subset=["drug", "stage"])
    order = list(dict.fromkeys(STAGES.values()))
    table = table.assign(order=table["stage"].map(order.index)).sort_values(["targetId", "order", "drug"], kind="stable")
    rows = []
    for gene, own in table.groupby("targetId", sort=False):
        best = own.drop_duplicates("drug")
        # Names of substances are written in small letters, codes such as AMG-145 stay as they are
        shown = [f"{name if re.search(r'[0-9]', name) else name.lower()} ({stage})" for name, stage in zip(best["drug"].head(limit), best["stage"].head(limit), strict=True)]
        tested = [names.get(one["diseaseId"]) for entry in best["diseases"].head(limit) for one in entry if one is not None]
        rows.append([gene, ", ".join(shown) + (f" and {len(best) - limit} more" if len(best) > limit else ""), best["stage"].iloc[0], ", ".join([one for one in dict.fromkeys(tested) if one][:5])])
    return pd.DataFrame(rows, columns=["ensembl", "drugs", "drug_stage", "drug_diseases"])


def read_diseases(raw, atlas, keys):
    """Differences between people with a disease and healthy people, for the measured proteins, in the format of --disease_profiles.

    The healthy people of the atlas are adults. A disease of children cannot be told apart from their age, so these are left out.
    """
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        table = pd.read_csv(io.BytesIO(archive.read(archive.namelist()[0])), sep="\t", dtype=str, keep_default_na=False)
    table = table[(table["Control"] == "Healthy") & (table["Class"] != "Pediatric")]
    ids = keys.merge(atlas[["uniprot", "ensembl"]].rename(columns={"uniprot": "key"}), on="key")[["uniprot", "ensembl"]].drop_duplicates()
    table = table.rename(columns={"ENSG ID": "ensembl", "Disease": "profile", "logFC": "effect", "p-value adjusted": "fdr"}).merge(ids, on="ensembl")
    table = table.assign(source="Human Disease Blood Atlas").drop_duplicates(["profile", "uniprot"])
    return table[["profile", "uniprot", "effect", "fdr", "source"]].sort_values(["profile", "uniprot"], ignore_index=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--features", nargs="+", required=True, help="tables with the measured proteins")
    parser.add_argument("--sources", required=True, help="address, version and licence of each source (.yml)")
    parser.add_argument("--annotation", help="table of the user, used instead of a download")
    parser.add_argument("--drug_information", action="store_true", help="also download the drugs that act on each protein")
    parser.add_argument("--disease_atlas", action="store_true", help="also download published differences of many diseases")
    args = parser.parse_args()

    measured = pd.concat([pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False) for path in sorted(args.features)], ignore_index=True)
    measured = measured[["uniprot", "assay"]].drop_duplicates("uniprot").sort_values("uniprot", ignore_index=True)
    # A protein complex has several IDs. Each part is looked up, and the first known one is used
    keys = measured.assign(key=measured["uniprot"].str.split("[_;, ]+")).explode("key")
    links = pd.DataFrame(columns=LINKS)
    if args.annotation:
        table = pd.read_csv(args.annotation, sep="\t" if args.annotation.lower().endswith(".tsv") else ",", dtype=str, keep_default_na=False)
        if "uniprot" not in table:
            raise InputError(f"The table {Path(args.annotation).name} has no column 'uniprot'. Use the file protein_context.tsv of another run, or a table with the same columns.")
        sources = [{"source": "table of the user", "version": Path(args.annotation).name, "licence": "not known", "address": "", "sha256": ""}]
        table = table.assign(key=table["uniprot"].str.split("[_;, ]+")).explode("key").drop(columns=["uniprot", "assay"], errors="ignore")
        found = keys.merge(table.drop_duplicates("key"), on="key", how="left")
    else:
        with open(args.sources, encoding="utf-8") as handle:
            wanted = yaml.safe_load(handle)
        wanted = {name: source for name, source in wanted.items() if not source.get("optional") or getattr(args, source["optional"])}
        advice = "Without network access, give the file protein_context.tsv of another run with --context_annotation, or use --skip_context."
        raw, sources = {}, []
        for name, source in wanted.items():
            raw[name], checksum = download(name, source, advice)
            sources.append({"source": name, "version": source["version"], "licence": source["licence"], "address": source["url"], "sha256": checksum})
        atlas = read_atlas(raw["human_protein_atlas"])
        functions, links = read_string(raw["string_proteins"], raw["string_links"])
        atlas["function"] = atlas["gene"].map(functions).fillna("")
        found = keys.merge(atlas.drop_duplicates("uniprot").rename(columns={"uniprot": "key"}), on="key", how="left")
        genes = found.dropna(subset=["gene"]).drop_duplicates("gene").set_index("gene")["assay"]
        links = links[links["protein_1"].isin(genes.index) & links["protein_2"].isin(genes.index)]
        # Each pair once. Two parts of the same assay are no link between proteins
        pairs = [(*sorted((genes[one], genes[other])), score) for one, other, score in links.itertuples(index=False) if genes[one] != genes[other]]
        links = pd.DataFrame(pairs, columns=links.columns).drop_duplicates(["protein_1", "protein_2"])
        # Which of the two is the signal, and which one the receptor
        assays = keys.drop_duplicates("key").set_index("key")["assay"]
        signals = read_signals(raw["cellphonedb_interactions"], raw["cellphonedb_complexes"])
        signals = signals.assign(signal=signals["signal"].map(assays), receptor=signals["receptor"].map(assays)).dropna()
        signals = signals[signals["signal"] != signals["receptor"]].drop_duplicates(["signal", "receptor"])
        both = signals[["signal", "receptor"]]
        signals = signals.assign(protein_1=both.min(axis=1).astype(object), protein_2=both.max(axis=1).astype(object))
        links = links.merge(signals.drop_duplicates(["protein_1", "protein_2"]), on=["protein_1", "protein_2"], how="outer")[LINKS]
        links = links.sort_values(["score", "protein_1", "protein_2"], ascending=[False, True, True], ignore_index=True)
        both = pd.concat([links, links.rename(columns={"protein_1": "protein_2", "protein_2": "protein_1"})])
        found["linked_to"] = found["assay"].map(both.groupby("protein_1", sort=False)["protein_2"].agg(lambda one: ", ".join(one.head(5)))).fillna("")
        if args.disease_atlas:
            diseases = read_diseases(raw["disease_atlas"], atlas, keys)
            write_tsv(diseases, "disease_atlas.tsv")
            print(f"{diseases['uniprot'].nunique()} of {len(measured)} proteins were measured in the disease atlas, with {diseases['profile'].nunique()} diseases", file=sys.stderr)
        if args.drug_information:
            found = found.merge(read_drugs(raw["open_targets_drugs"], raw["open_targets_molecules"], raw["open_targets_diseases"]), on="ensembl", how="left")
    known = found.drop(columns=["assay", "key"]).groupby("uniprot").first().reset_index()
    table = measured.merge(known, on="uniprot", how="left").reindex(columns=COLUMNS).fillna("")
    write_tsv(table, "protein_context.tsv")
    write_tsv(links, "protein_links.tsv")
    write_tsv(pd.DataFrame(sources), "protein_context_sources.tsv")
    print(f"{(table[COLUMNS[2:]] != '').any(axis=1).sum()} of {len(table)} proteins have information, {len(links)} links between them", file=sys.stderr)


run(main)
