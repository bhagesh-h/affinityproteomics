#!/usr/bin/env python3
"""Downloads gene set collections with a fixed version, or checks the file of the user.

The output is one GMT file for each collection (name, description, members) and a table with
the version, the licence and the checksum.
"""

import argparse
import hashlib
import io
import re
import sys
import zipfile
from pathlib import Path

import pandas as pd
import yaml
from npx_common import InputError, download, read_atlas, run, write_tsv

# Classes of the Human Protein Atlas with at least four times the gene activity of the other tissues or cells
MAINLY = {"tissue": ["Tissue enriched", "Group enriched"], "blood_cells": ["Immune cell enriched", "Group enriched"]}


def from_atlas(raw, kind):
    """Proteins that are mainly made in one tissue or one kind of blood cell, as gene sets.

    Proteins that cells release on purpose are kept apart from the others. The others reach the
    blood mostly from damaged cells, so the two groups mean different things.
    """
    table = read_atlas(raw, limit=None)
    column, specificity = ("tissues", "tissue_specificity") if kind == "tissue" else ("blood_cells", "blood_cell_specificity")
    table = table[table[specificity].isin(MAINLY[kind])]
    sets = {}
    for _, row in table.drop_duplicates("gene").iterrows():
        origin = "released" if row["location"].startswith("released") else "from inside or the surface of cells"
        for name in filter(None, row[column].split(", ")):
            sets.setdefault(f"{name} ({origin})", set()).add(row["gene"])
    return [[name, "mainly made here, Human Protein Atlas", *sorted(genes)] for name, genes in sorted(sets.items())]


def from_complexes(raw):
    """Protein complexes as gene sets of UniProt IDs, without small molecules and RNA."""
    lines = [line.split("\t") for line in raw.decode("utf-8").splitlines()[1:]]
    sets = []
    for name, title, parts in ((line[0], line[1], line[4]) for line in lines if len(line) > 4):
        proteins = sorted(set(re.findall(r"\b(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})\b", parts)))
        if len(proteins) > 1:
            sets.append([f"{title} ({name})", "Complex Portal", *proteins])
    return sets


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--sources", required=True, help="address, version and licence of each collection (.yml)")
    parser.add_argument("--collections", default="", help="names, separated by commas")
    parser.add_argument("--gene_sets", nargs="*", default=[], help="GMT files of the user, used instead of a download")
    args = parser.parse_args()

    with open(args.sources, encoding="utf-8") as handle:
        sources = yaml.safe_load(handle)
    todo = []
    for path in map(Path, args.gene_sets):
        todo.append((path.name.split(".")[0], path.read_bytes(), {"version": "file of the user", "licence": "not known", "url": path.name}))
    if not todo:
        names = [name.strip() for name in args.collections.split(",") if name.strip()]
        unknown = sorted(set(names) - set(sources))
        if unknown:
            raise InputError(f"--gene_set_collections has unknown names: {', '.join(unknown)}. Possible: {', '.join(sorted(sources))}.")
        files = {}
        for name in names:
            # Tissues and blood cells come from the same file
            url = sources[name]["url"]
            if url not in files:
                files[url], _ = download(name, sources[name], "Without network access, give a GMT file with --gene_sets, or use --skip_enrichment.")
            todo.append((name, files[url], sources[name]))
    rows = []
    for name, raw, source in todo:
        checksum = hashlib.sha256(raw).hexdigest()
        if source.get("format") == "human_protein_atlas":
            raw = "\n".join("\t".join(line) for line in from_atlas(raw, name)).encode()
        if source.get("format") == "complex_portal":
            raw = "\n".join("\t".join(line) for line in from_complexes(raw)).encode()
        if raw[:2] == b"PK":
            with zipfile.ZipFile(io.BytesIO(raw)) as archive:
                raw = archive.read(archive.namelist()[0])
        lines = [line.split("\t") for line in raw.decode("utf-8").splitlines() if line.strip()]
        if not lines or any(len(line) < 3 for line in lines):
            raise InputError(f"The gene sets '{name}' are not in the GMT format. Each line needs a name, a description and the members, separated by tabs.")
        Path(f"{name}.gmt").write_text("".join("\t".join(line) + "\n" for line in lines), encoding="utf-8")
        rows.append({"collection": name, "version": source["version"], "sets": len(lines), "members": len({gene for line in lines for gene in line[2:]}), "licence": source["licence"], "source": source["url"], "sha256": checksum})
    write_tsv(pd.DataFrame(rows), "gene_sets.tsv")
    print("; ".join(f"{row['collection']}: {row['sets']} sets" for row in rows), file=sys.stderr)


run(main)
