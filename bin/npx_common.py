"""Shared code of the NPX reader: opening files, recognising their form, tables."""

import csv
import gzip
import hashlib
import io
import json
import os
import re
import sys
import time
import traceback
import urllib.error
import urllib.request
import zipfile
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

# Canonical columns, in the order of the output table
CANONICAL = [
    "dataset", "sample_id", "sample_uid", "sample_type", "plate_id", "well_id", "platform", "feature_id",
    "uniprot", "assay", "assay_type", "panel", "block", "panel_version", "data_analysis_ref_id", "value", "unit",
    "pc_npx", "ext_npx", "count", "lod_imported", "sample_qc", "assay_qc", "normalization", "software_version",
    "source_file", "source_row",
]  # fmt: skip
NUMERIC = ["value", "pc_npx", "ext_npx", "lod_imported"]
MISSING = {"", "NA", "N/A", "NaN", "nan", "NULL", "null", "None"}
DATA_SUFFIXES = (".csv", ".txt", ".tsv", ".parquet", ".xlsx", ".adat")


class InputError(Exception):
    """A problem in the input that the user has to solve. The run stops (exit status 2)."""

    status = 2


class SourceError(InputError):
    """A file from the internet is missing. A run without this step is still useful (exit status 1)."""

    status = 1


def leave(code):
    """End the program at once, without the usual clean-up of Python.

    pyarrow closes a Parquet file in a background thread. If Python is already shutting down
    at that moment, the thread waits forever, and the program never ends. All output files are
    written and closed when this is called.
    """
    sys.stdout.flush()
    sys.stderr.flush()
    os._exit(code)


def run(main):
    """Run a script and show input problems as one readable message."""
    code = 1
    try:
        main()
        code = 0
    except InputError as error:
        print(f"ERROR: {error}", file=sys.stderr)
        code = error.status
    except Exception:
        traceback.print_exc()
    leave(code)


def column_key(name):
    """Column names are compared without case, spaces and punctuation."""
    return re.sub(r"[^a-z0-9]", "", str(name).lower())


def load_synonyms(path):
    """Map from column key to (canonical name, rank). Rank 1 is preferred."""
    with open(path, newline="", encoding="utf-8") as handle:
        return {column_key(row["source"]): (row["target"], int(row["rank"])) for row in csv.DictReader(handle, delimiter="\t")}


def examples(values, limit=5):
    """Short, sorted list for messages."""
    values = sorted({str(value) for value in values})
    return ", ".join(values[:limit]) + (f" and {len(values) - limit} more" if len(values) > limit else "")


def flag_table(rows):
    """Findings of the quality control in one layout, so that they can be joined."""
    columns = ["dataset", "level", "sample_id", "feature_id", "panel", "block", "plate_id", "rule", "value", "limit"]
    return pd.DataFrame(rows, columns=columns).sort_values(["rule", "sample_id", "feature_id", "panel", "block", "plate_id"], kind="stable", na_position="last")


def download(name, source, advice):
    """Content and checksum of a public file with a fixed version. A server that is busy gets two more chances."""
    for attempt in range(3):
        try:
            with urllib.request.urlopen(source["url"], timeout=60) as answer:
                raw = answer.read()
            break
        except (urllib.error.URLError, TimeoutError, ConnectionError) as error:
            if attempt == 2:
                raise SourceError(f"'{name}' could not be downloaded from {source['url']} ({error}). {advice}") from error
            time.sleep(source.get("pause", 10))
    checksum = hashlib.sha256(raw).hexdigest()
    if source.get("sha256", checksum) != checksum:
        raise SourceError(f"The file of '{name}' is not the expected one (checksum {checksum}). The source has changed it. {advice}")
    return raw, checksum


def write_tsv(frame, path):
    frame.to_csv(path, sep="\t", index=False, lineterminator="\n", na_rep="", float_format="%.6g")


def write_parquet(frame, path, schema=None):
    """Parquet without pandas metadata, so that equal data gives equal files. The schema keeps the type of columns without any value."""
    table = pa.Table.from_pandas(frame, schema=schema, preserve_index=False).replace_schema_metadata(None)
    pq.write_table(table, path, compression="zstd")


# --- information about proteins ---------------------------------------------------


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


def read_atlas(raw, limit=3):
    """Table of the Human Protein Atlas in plain words, with up to `limit` tissues and blood cells for each protein, or all of them with None."""
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        table = pd.read_csv(io.BytesIO(archive.read(archive.namelist()[0])), sep="\t", dtype=str, keep_default_na=False, quoting=csv.QUOTE_MINIMAL)
    table["location"] = [where(row) for _, row in table[["Protein class", "Secretome location"]].iterrows()]
    table["tissues"] = [highest(text, limit) for text in table["RNA tissue specific nTPM"]]
    table["blood_cells"] = [highest(text, limit) for text in table["RNA blood cell specific nTPM"]]
    table["drug_target"] = ["yes" if "FDA approved drug targets" in kinds else "no" for kinds in table["Protein class"]]
    table = table.rename(columns={"Gene": "gene", "Gene description": "name", "RNA tissue specificity": "tissue_specificity", "RNA blood cell specificity": "blood_cell_specificity", "Uniprot": "uniprot", "Ensembl": "ensembl"})
    table["uniprot"] = table["uniprot"].str.split(", ")
    # Genome build GRCh38
    table["chromosome"] = table["Chromosome"]
    table[["start", "end"]] = table["Position"].str.extract(r"^(\d+)-(\d+)$").fillna("")
    return table[["uniprot", "gene", "name", "location", "tissues", "tissue_specificity", "blood_cells", "blood_cell_specificity", "drug_target", "chromosome", "start", "end", "ensembl"]].explode("uniprot", ignore_index=True)


# --- opening files ---------------------------------------------------------------


def _from_zip(raw, name):
    """The data file of a vendor ZIP export, checked against its checksum file."""
    notes = []
    with zipfile.ZipFile(io.BytesIO(raw)) as archive:
        members = [m for m in archive.namelist() if not m.endswith("/") and not m.startswith("__MACOSX")]
        checksums = [m for m in members if re.search(r"(md5|sha256|checksum)", Path(m).name, re.I)]
        data = [m for m in members if m.lower().endswith(DATA_SUFFIXES) and m not in checksums]
        if len(data) != 1:
            raise InputError(
                f"{name} contains {len(data)} data files ({examples(data) or 'none'}). "
                "Unpack it and list each file in its own samplesheet row."
            )
        content = archive.read(data[0])
        for member in checksums:
            expected = re.findall(r"\b(?:[0-9a-f]{64}|[0-9a-f]{32})\b", archive.read(member).decode("utf-8", "replace").lower())
            digests = {hashlib.md5(content).hexdigest(), hashlib.sha256(content).hexdigest()}
            if expected and not digests & set(expected):
                raise InputError(f"{name}: {data[0]} does not match the checksum in {member}. Copy or download the file again.")
            if expected:
                notes.append(f"checksum in {member} matches")
    return content, Path(data[0]).name, notes


def open_export(path):
    """Content of an export, unpacked. Returns bytes, file name inside, compression, notes."""
    path = Path(path)
    raw = path.read_bytes()
    if not raw:
        raise InputError(f"{path.name} is empty.")
    name, compression, notes = path.name, "none", []
    if raw[:2] == b"\x1f\x8b":
        try:
            raw = gzip.decompress(raw)
        except (OSError, EOFError) as error:
            raise InputError(f"{path.name} is a damaged gzip file ({error}).") from error
        name, compression = re.sub(r"\.gz$", "", name, flags=re.I), "gzip"
    elif raw[:4] == b"PK\x03\x04" and not path.name.lower().endswith(".xlsx"):
        raw, name, notes = _from_zip(raw, path.name)
        compression = "zip"
    return raw, name, compression, notes


def decode(raw):
    """Text with \\n line ends, plus the encoding and line ends that were found."""
    if raw[:3] == b"\xef\xbb\xbf":
        text, encoding = raw[3:].decode("utf-8"), "utf-8 with byte order mark"
    elif raw[:2] in (b"\xff\xfe", b"\xfe\xff"):
        text, encoding = raw.decode("utf-16"), "utf-16"
    else:
        try:
            text, encoding = raw.decode("utf-8"), "utf-8"
        except UnicodeDecodeError:
            text, encoding = raw.decode("cp1252", errors="replace"), "windows-1252"
    crlf = text.count("\r\n")
    cr, lf = text.count("\r") - crlf, text.count("\n") - crlf
    kinds = [label for label, n in (("CRLF", crlf), ("CR", cr), ("LF", lf)) if n]
    return text.replace("\r\n", "\n").replace("\r", "\n"), encoding, "+".join(kinds) or "none"


def excel_rows(raw, file):
    """Rows of the first worksheet as text. Whole numbers are written without '.0'."""
    import openpyxl

    book = openpyxl.load_workbook(io.BytesIO(raw), read_only=True, data_only=True)
    sheet = book.worksheets[0]
    # Some programs write a wrong size into the file, for example one cell for the whole table
    sheet.reset_dimensions()

    def text(cell):
        if cell is None:
            return ""
        if isinstance(cell, float) and cell.is_integer():
            return str(int(cell))
        return str(cell)

    # A second worksheet with values must not be left out without a word
    names = [sheet.title]
    for other in book.worksheets[1:]:
        other.reset_dimensions()
        top = [[text(cell) for cell in row] for row in other.iter_rows(max_row=12, values_only=True)]
        if any("olinkid" in {column_key(cell) for cell in row} for row in top):
            names.append(other.title)
    if len(names) > 1:
        raise InputError(f"{file} has {len(names)} worksheets with measurements: {examples(names)}. Save each of them as its own file, and give each file its own row in the samplesheet.")
    rows = [[text(cell) for cell in row] for row in sheet.iter_rows(values_only=True)]
    width = max(map(len, rows), default=0)
    return [row + [""] * (width - len(row)) for row in rows]


def find_delimiter(text):
    """The separator with the most columns in the first lines."""
    lines = [line for line in text.split("\n", 12)[:12] if line.strip()]
    best = {mark: max(len(row) for row in csv.reader(lines, delimiter=mark)) for mark in (",", ";", "\t", "|")}
    delimiter = max(best, key=best.get)
    if best[delimiter] < 2:
        raise InputError("No column separator found. Expected a comma, semicolon or tab separated table.")
    return delimiter


def wide_header(rows):
    """Rows of the header block of a wide vendor export, or None for a long table."""
    labels = {column_key(row[0]): index for index, row in enumerate(rows[:12]) if row and row[0]}
    if "olinkid" in labels and "assay" in labels:
        return labels
    return None


def is_adat(text):
    """ADAT files of SomaScan start with a header block, sometimes after a checksum line."""
    return any(line.rstrip("\t") == "^HEADER" for line in text.split("\n", 3)[:3])


def adat_parts(text, file):
    """Header, table of the reagents and table of the samples with one column per reagent."""
    lines = text.split("\n")
    starts = [index for index, line in enumerate(lines) if line.rstrip("\t") == "^TABLE_BEGIN"]
    if not starts:
        raise InputError(f"{file} has no line '^TABLE_BEGIN'. The ADAT file is not complete.")
    header = {}
    for line in lines[: starts[0]]:
        name, _, value = line.partition("\t")
        header.setdefault(name.lstrip("!"), value.strip())
    rows = [line.split("\t") for line in lines[starts[0] + 1 :] if line.strip()]
    width = max((len(row) for row in rows), default=0)
    if not rows or any(len(row) != width for row in rows):
        raise InputError(f"{file}: the rows of the table do not have the same number of columns. The ADAT file is not complete.")
    # The rows about the reagents begin with empty cells, then comes the name of the row
    offset = next((index for index, cell in enumerate(rows[0]) if cell), 0)
    top = next((index for index, row in enumerate(rows) if row[0]), len(rows))
    reagents = pd.DataFrame({row[offset]: row[offset + 1 :] for row in rows[:top]})
    if "SeqId" not in reagents or top == len(rows):
        raise InputError(f"{file} has no row 'SeqId' or no samples. The ADAT file is not complete.")
    names = [name.strip() for name in rows[top][:offset]]
    samples = pd.DataFrame([row[:offset] for row in rows[top + 1 :]], columns=names)
    values = pd.DataFrame([row[offset + 1 :] for row in rows[top + 1 :]])
    return header, reagents, samples, values


def adat_metadata(header, samples):
    """What the file says about itself. The material of the rows counts more than the one of the header."""
    found = sorted({name.strip() for name in samples.get("SampleMatrix", []) if name.strip()})
    metadata = {"Product": f"SomaScan {header.get('AssayVersion', '')}".strip(), "ProcessSteps": header.get("ProcessSteps", ""), "SampleMatrix": found[0] if len(found) == 1 else "" if found else header.get("StudyMatrix", "")}
    notes = []
    if found and header.get("StudyMatrix") and [header["StudyMatrix"]] != found:
        notes.append(f"sample material: '{header['StudyMatrix']}' in the header, {examples(found)} in the rows; the rows are used")
    return metadata, notes


def adat_long(text, file):
    """One row per sample and reagent, with the values on their linear scale and a limit of detection from the buffer wells."""
    header, reagents, samples, values = adat_parts(text, file)

    def of(table, name):
        return table[name].str.strip() if name in table else pd.Series("", index=table.index)

    human = (of(reagents, "Organism") == "Human") & (of(reagents, "Type") == "Protein")
    kind = pd.Series("other", index=reagents.index).mask(human, "assay").mask(of(reagents, "Type").str.startswith("Hybridization Control"), "hyb_ctrl")
    gene = of(reagents, "EntrezGeneSymbol").str.replace(r"[|\s]+", ";", regex=True)
    numbers = values.apply(pd.to_numeric, errors="coerce")
    buffer = numbers[(of(samples, "SampleType") == "Buffer").to_numpy()]
    # As calc_eLOD() of SomaDataIO: median and 3.3 times the scaled median absolute deviation, on the linear scale
    middle = buffer.median()
    limit = middle + 3.3 * 1.4826 * (buffer - middle).abs().median() if len(buffer) >= 3 else pd.Series(float("nan"), index=numbers.columns)
    many, wells = len(reagents), len(samples)
    left = {"PlateID": "PlateId", "WellID": "PlatePosition", "SampleID": "SampleId", "SampleType": "SampleType", "SampleQC": "RowCheck"}
    long = pd.DataFrame({name: of(samples, source).repeat(many).to_numpy() for name, source in left.items()})
    right = {
        "SeqId": of(reagents, "SeqId"), "UniProt": of(reagents, "UniProt").str.replace(r"[|\s]+", ";", regex=True), "Assay": gene.where(gene != "", of(reagents, "Target")),
        "AssayType": kind, "AssayQC": of(reagents, "ColCheck"), "LOD": limit.reset_index(drop=True),
    }  # fmt: skip
    for name, column in right.items():
        long[name] = pd.concat([column] * wells, ignore_index=True)
    long["RFU"] = values.to_numpy().ravel()
    version = header.get("AssayVersion", "")
    return long.assign(Panel=f"SomaScan {version}".strip(), PanelVersion=version, Normalization=header.get("ProcessSteps", ""))


# Tables with one row for each peptide and run, and the columns that tell them apart. The matrix has one column for each run instead
PEPTIDE_TABLES = {
    "DIA-NN": {"Run", "Precursor.Id", "Protein.Group", "Precursor.Normalised"},
    "DIA-NN (matrix of the peptides)": {"Precursor.Id", "Protein.Group", "Precursor.Charge", "Stripped.Sequence"},
    "quantms": {"ProteinName", "PeptideSequence", "PrecursorCharge", "Run", "Intensity"},
}


def inspect_export(path):
    """Describe an export without interpreting its values."""
    raw, inner, compression, notes = open_export(path)
    info = {
        "file": Path(path).name, "inner_file": inner, "sha256": hashlib.sha256(Path(path).read_bytes()).hexdigest(),
        "compression": compression, "format": None, "encoding": None, "line_ends": None, "delimiter": None,
        "layout": "long", "quant_type": "unknown", "software": None, "metadata": {}, "columns": [], "n_rows": 0,
        "notes": notes,
    }  # fmt: skip
    if raw[:4] == b"PAR1":
        file = pq.ParquetFile(io.BytesIO(raw))
        info.update(format="parquet", columns=file.schema_arrow.names, n_rows=file.metadata.num_rows)
        skip = {b"ARROW:schema", b"pandas", b"r"}
        metadata = file.schema_arrow.metadata or {}
        info["metadata"] = {k.decode("utf-8", "replace"): v.decode("utf-8", "replace") for k, v in sorted(metadata.items()) if k not in skip}
    else:
        if raw[:4] == b"PK\x03\x04":
            info["format"] = "excel"
            rows = excel_rows(raw, info["file"])
            head = rows[:12]
        elif raw[:4] == b"\xd0\xcf\x11\xe0":
            raise InputError(f"{info['file']} is an old Excel file (.xls). Save it as .xlsx or export it again as CSV or Parquet.")
        elif b"\x00" in raw[:1000] and raw[:2] not in (b"\xff\xfe", b"\xfe\xff"):
            raise InputError(f"{info['file']} is not a text, Excel or Parquet file.")
        else:
            text, info["encoding"], info["line_ends"] = decode(raw)
            if is_adat(text):
                header, _, samples, values = adat_parts(text, info["file"])
                info["metadata"], more = adat_metadata(header, samples)
                info.update(format="adat", delimiter="\t", quant_type="RFU", software=header.get("GeneratedBy"), columns=list(samples.columns), n_rows=int(values.size), notes=[*notes, *more])
                return info
            info["format"], info["delimiter"] = "delimited", find_delimiter(text)
            rows = None
            head = list(csv.reader(text.split("\n", 12)[:12], delimiter=info["delimiter"]))
        labels = wide_header(head)
        if labels:
            info["layout"] = "wide"
            first = [cell for cell in head[0] if cell]
            info["software"] = first[1] if len(first) > 1 else None
            panels = head[labels["panel"]][1:] if "panel" in labels else []
            info["metadata"] = {"Panels": ";".join(sorted({p for p in panels if p}))}
            kinds = {"ctdata": "Ct", "npxdata": "NPX", "quantifieddata": "QUANT"}
            info["quant_type"] = next((kinds[column_key(r[0])] for r in head if r and column_key(r[0]) in kinds), "unknown")
        else:
            info["columns"] = [name.strip() for name in head[0]] if head else []
            if rows is not None:
                info["n_rows"] = sum(any(row) for row in rows[1:])
            else:
                info["n_rows"] = sum(1 for line in text.split("\n")[1:] if line.strip())
    if info["layout"] == "long":
        keys = {column_key(name) for name in info["columns"]}
        kind = {"npx": "NPX", "npq": "NPQ", "log2intensity": "log2 intensity", "quantifiedvalue": "QUANT", "ct": "Ct"}
        info["quant_type"] = next((label for key, label in kind.items() if key in keys), "unknown")
        for software, needed in PEPTIDE_TABLES.items():
            if needed <= set(info["columns"]) and ("Run" in needed) == ("Run" in info["columns"]):
                info.update(layout="peptides", quant_type="peptides", software=software)
    return info


def read_long(path, info):
    """A long table as text. Nothing is guessed: no numbers, no dates, no missing values."""
    raw = open_export(path)[0]
    if info["format"] == "parquet":
        table = pq.read_table(io.BytesIO(raw))
        # Numbers keep their full precision, only text columns are compared as text
        return pd.DataFrame({name: table[name].to_pandas() for name in table.column_names})
    if info["format"] == "excel":
        rows = [row for row in excel_rows(raw, info["file"]) if any(row)]
        return pd.DataFrame(rows[1:], columns=[name.strip() for name in rows[0]], dtype="str")
    text = decode(raw)[0]
    if info["format"] == "adat":
        return adat_long(text, info["file"])
    try:
        frame = pd.read_csv(io.StringIO(text), sep=info["delimiter"], dtype="str", keep_default_na=False, na_filter=False, index_col=False)
    except pd.errors.ParserError as error:
        raise InputError(f"{info['file']} is not a complete table: {error}") from error
    frame.columns = [name.strip() for name in frame.columns]
    return frame


def read_table(path):
    """A user table (CSV or TSV) as text."""
    raw, name, _, _ = open_export(path)
    if raw[:4] in (b"PK\x03\x04", b"PAR1"):
        raise InputError(f"{name} must be a CSV or TSV file.")
    text = decode(raw)[0]
    frame = pd.read_csv(io.StringIO(text), sep=find_delimiter(text), dtype="str", keep_default_na=False, na_filter=False, index_col=False)
    frame.columns = [column.strip() for column in frame.columns]
    return frame


def to_json(data, path):
    Path(path).write_text(json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
