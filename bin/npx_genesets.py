#!/usr/bin/env python3
"""Downloads gene set collections with a fixed version, or checks the file of the user.

This is the only step that needs the network. The output is one GMT file for each collection
(name, description, members) and a table with the version, the licence and the checksum.
"""

import argparse
import hashlib
import io
import sys
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd
import yaml
from npx_common import InputError, run, write_tsv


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
        for name in names:
            try:
                with urllib.request.urlopen(sources[name]["url"], timeout=60) as answer:
                    raw = answer.read()
            except (urllib.error.URLError, TimeoutError) as error:
                raise InputError(f"The gene sets '{name}' could not be downloaded from {sources[name]['url']} ({error}). Without network access, give a GMT file with --gene_sets, or use --skip_enrichment.") from error
            todo.append((name, raw, sources[name]))
    rows = []
    for name, raw, source in todo:
        checksum = hashlib.sha256(raw).hexdigest()
        if source.get("sha256", checksum) != checksum:
            raise InputError(f"The file of '{name}' is not the expected one (checksum {checksum}). The source has changed it. Give a GMT file with --gene_sets.")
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
