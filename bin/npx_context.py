#!/usr/bin/env python3
"""What is known about each measured protein: function, place in the body, and links to other measured proteins.

The sources have a fixed version and a checksum. The user can give the table of an earlier
run instead, then nothing is downloaded. The table never changes a result.
"""

import argparse
import csv
import gzip
import io
import re
import sys
import zipfile
from pathlib import Path

import pandas as pd
import yaml
from npx_common import InputError, download, run, write_tsv

COLUMNS = ["uniprot", "assay", "name", "function", "location", "tissues", "tissue_specificity", "blood_cells", "drug_target", "linked_to"]
MIN_SCORE = 700  # STRING calls links with this score or more highly reliable
LONGEST = 220  # characters of the function


def first_sentences(text):
    """The start of a longer text, cut at the end of a sentence."""
    text = re.sub(r"\s*\((?:Probable|By similarity|PubMed:[^)]*)\)", "", text).strip()
    if len(text) <= LONGEST:
        return text
    ends = [match.end() for match in re.finditer(r"[a-z0-9)]\.(?= [A-Z])", text[:LONGEST])]
    return text[: ends[-1]] if ends else text[:LONGEST].rsplit(" ", 1)[0] + " ..."


def highest(text, limit=3):
    """'liver: 47.6;lung: 3.1' becomes the names, the highest first."""
    pairs = [part.rsplit(":", 1) for part in str(text).split(";") if ":" in part]
    return ", ".join(name.strip() for name, _ in sorted(pairs, key=lambda pair: -float(pair[1]))[:limit])


def where(row):
    """One plain word for the place of the protein."""
    kinds = row["Protein class"]
    if row["Secretome location"].startswith("Secreted to blood"):
        return "released into the blood"
    if row["Secretome location"].startswith("Secreted") or ("Predicted secreted proteins" in kinds and "Predicted membrane proteins" not in kinds and "Predicted intracellular proteins" not in kinds):
        return "released from cells"
    if "Predicted membrane proteins" in kinds:
        return "in the membrane of cells"
    return "inside cells" if "Predicted intracellular proteins" in kinds else ""


def read_atlas(raw):
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        table = pd.read_csv(io.BytesIO(archive.read(archive.namelist()[0])), sep="\t", dtype=str, keep_default_na=False, quoting=csv.QUOTE_MINIMAL)
    table["location"] = [where(row) for _, row in table[["Protein class", "Secretome location"]].iterrows()]
    table["tissues"] = table["RNA tissue specific nTPM"].map(highest)
    table["blood_cells"] = table["RNA blood cell specific nTPM"].map(highest)
    table["drug_target"] = ["yes" if "FDA approved drug targets" in kinds else "no" for kinds in table["Protein class"]]
    table = table.rename(columns={"Gene": "gene", "Gene description": "name", "RNA tissue specificity": "tissue_specificity", "Uniprot": "uniprot"})
    table["uniprot"] = table["uniprot"].str.split(", ")
    return table[["uniprot", "gene", "name", "location", "tissues", "tissue_specificity", "blood_cells", "drug_target"]].explode("uniprot", ignore_index=True)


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


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--features", nargs="+", required=True, help="tables with the measured proteins")
    parser.add_argument("--sources", required=True, help="address, version and licence of each source (.yml)")
    parser.add_argument("--annotation", help="table of the user, used instead of a download")
    args = parser.parse_args()

    measured = pd.concat([pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False) for path in sorted(args.features)], ignore_index=True)
    measured = measured[["uniprot", "assay"]].drop_duplicates("uniprot").sort_values("uniprot", ignore_index=True)
    # A protein complex has several IDs. Each part is looked up, and the first known one is used
    keys = measured.assign(key=measured["uniprot"].str.split("[_;, ]+")).explode("key")
    links = pd.DataFrame(columns=["protein_1", "protein_2", "score"])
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
        links = pd.DataFrame(pairs, columns=links.columns).sort_values(["score", "protein_1", "protein_2"], ascending=[False, True, True]).drop_duplicates(["protein_1", "protein_2"])
        both = pd.concat([links, links.rename(columns={"protein_1": "protein_2", "protein_2": "protein_1"})])
        found["linked_to"] = found["assay"].map(both.groupby("protein_1", sort=False)["protein_2"].agg(lambda one: ", ".join(one.head(5)))).fillna("")
    known = found.drop(columns=["assay", "key"]).groupby("uniprot").first().reset_index()
    table = measured.merge(known, on="uniprot", how="left").reindex(columns=COLUMNS).fillna("")
    write_tsv(table, "protein_context.tsv")
    write_tsv(links, "protein_links.tsv")
    write_tsv(pd.DataFrame(sources), "protein_context_sources.tsv")
    print(f"{(table[COLUMNS[2:]] != '').any(axis=1).sum()} of {len(table)} proteins have information, {len(links)} links between them", file=sys.stderr)


run(main)
