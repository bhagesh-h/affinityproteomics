#!/usr/bin/env python3
"""Make the test file reveal_subset.csv.gz from PRIDE record PAD000009 (CC0).

NIST SRM 1950 reference plasma with IL-10 and VEGF-D added, so it contains no data
from individual people. All samples and controls are kept, together with every
internal control assay, every assay with a warning, assays of several proteins,
the two added proteins, and other assays drawn at random up to 150.

Usage: make_reveal_subset.py <..._NPX_2025-05-30_fixed.npx.csv> <output folder>
"""

import gzip
import random
import sys
from pathlib import Path

ASSAYS = 150


def main():
    source, folder = Path(sys.argv[1]), Path(sys.argv[2])
    header, *lines = source.read_text(encoding="utf-8").splitlines()
    names = header.split(";")
    column = {name: index for index, name in enumerate(names)}
    rows = [line.split(";") for line in lines]
    keep, others = set(), set()
    for row in rows:
        special = (
            row[column["AssayType"]] != "assay"
            or row[column["AssayQC"]] == "WARN"
            or "_" in row[column["UniProt"]]
            or row[column["Assay"]] in ("IL10", "VEGFD")
        )
        (keep if special else others).add(row[column["OlinkID"]])
    others -= keep
    keep |= set(random.Random(42).sample(sorted(others), ASSAYS - len(keep)))
    chosen = [line for line, row in zip(lines, rows, strict=True) if row[column["OlinkID"]] in keep]
    content = "\n".join([header, *chosen]) + "\n"
    # A fixed time stamp gives the same file each time
    with open(folder / "reveal_subset.csv.gz", "wb") as raw, gzip.GzipFile("", "wb", mtime=0, fileobj=raw) as handle:
        handle.write(content.encode())

    samples = sorted({row[column["SampleID"]] for row in rows if row[column["SampleType"]] == "SAMPLE"})
    with open(folder / "reveal_samples.csv", "w", encoding="utf-8") as handle:
        handle.write("dataset,sample_id,subject_id,replicate_group,spike_level\n")
        for sample in samples:
            # Names end in the level of the added proteins, for example 'L14_NIST N4'
            level = sample.rsplit(" ", 1)[-1]
            handle.write(f"reveal,{sample},NIST_SRM_1950,{level},{level[-1]}\n")
    print(len(keep), "assays,", len(chosen), "rows,", len(samples), "samples")


main()
