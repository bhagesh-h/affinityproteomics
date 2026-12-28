#!/usr/bin/env python3
"""Recognise the form of a vendor export: file type, separators, layout, kind of values."""

import argparse

from npx_common import InputError, inspect_export, run, to_json


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    info = inspect_export(args.input)
    if info["quant_type"] == "Ct":
        raise InputError(
            f"{info['file']} contains Ct values. This pipeline starts from NPX or QUANT values. "
            "Export the project from the vendor software as NPX."
        )
    if info["quant_type"] == "unknown" and info["layout"] == "wide":
        raise InputError(
            f"{info['file']} is a wide export without the line 'NPX data' above the line 'Panel', so nobody can see if it has NPX or Ct values. "
            "The first lines were probably deleted. Use the original export of the vendor software."
        )
    if info["quant_type"] == "unknown":
        found = ", ".join(info["columns"][:8]) or "none"
        raise InputError(
            f"{info['file']} has no column 'NPX', 'Quantified_value' or 'NPQ' (first columns: {found}). "
            "Export the project from the vendor software in the long format."
        )
    if info["layout"] == "long" and info["n_rows"] == 0:
        raise InputError(f"{info['file']} has column names but no rows.")
    to_json(info, args.output)


run(main)
