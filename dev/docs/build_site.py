#!/usr/bin/env python3
"""Collect the pages of the documentation website (MkDocs, mkdocs.yml).

Every text exists once. README.md becomes the home page, docs/*.md the guides, and CITATIONS.md and
CHANGELOG.md pages of their own. Links between these files are changed to the pages of the website.
Links to other files of the repository, such as LICENSE, lead to GitHub.

Usage: python3 dev/docs/build_site.py [output folder, default .site/src]
Then:  mkdocs build   (or both with: dev/nfdev docs)
"""

import os
import re
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
GITHUB = "https://github.com/bhagesh-h/affinityproteomics/blob/main/"

# File in the repository, and its page in the website
PAGES = {
    "README.md": "index.md",
    "CITATIONS.md": "citations.md",
    "CHANGELOG.md": "changelog.md",
    "docs/usage.md": "usage.md",
    "docs/output.md": "output.md",
    "docs/interpretation.md": "interpretation.md",
    "docs/validation.md": "validation.md",
    "docs/troubleshooting.md": "troubleshooting.md",
    "docs/decisions.md": "decisions.md",
    "docs/CONTRIBUTING.md": "contributing.md",
    "docs/development/licences.md": "development/licences.md",
    "docs/development/lint_exceptions.md": "development/lint_exceptions.md",
}
IMAGES = {"docs/images/metro_map.svg": "images/metro_map.svg"}

LINK = re.compile(r"(\]\()([^)\s]+)(\))")
NOTE = re.compile(r"^> \[!(NOTE|TIP|IMPORTANT|WARNING|CAUTION)\]\n((?:>.*(?:\n|$))+)", re.MULTILINE)
PICTURE = re.compile(r"^!\[[^\]]*\]\(([^)\s]+)\)$", re.MULTILINE)
KINDS = {"NOTE": "note", "TIP": "tip", "IMPORTANT": "info", "WARNING": "warning", "CAUTION": "danger"}


def links(source, text):
    """Change the relative links of the file `source`."""
    folder = Path(PAGES[source]).parent

    def change(match):
        target = match[2]
        if re.match(r"(https?:|mailto:|#)", target):
            return match[0]
        path, _, anchor = target.partition("#")
        file = os.path.normpath(Path(source).parent / path)
        page = PAGES.get(file) or IMAGES.get(file)
        place = os.path.relpath(page, folder) if page else GITHUB + file
        return f"{match[1]}{place}{'#' + anchor if anchor else ''}{match[3]}"

    return LINK.sub(change, text)


def notes(text):
    """GitHub and MkDocs write highlighted notes in different ways."""

    def change(match):
        lines = [re.sub(r"^> ?", "", line) for line in match[2].splitlines()]
        return f"!!! {KINDS[match[1]]}\n\n" + "".join(f"    {line}".rstrip() + "\n" for line in lines)

    return NOTE.sub(change, text)


def large_pictures(text):
    """A click on a picture opens it in full size."""
    return PICTURE.sub(lambda match: f"[{match[0]}]({match[1]})", text)


def main(out):
    missing = sorted({str(path.relative_to(REPO)) for path in (REPO / "docs").rglob("*.md")} - set(PAGES) - {"docs/README.md"})
    if missing:
        sys.exit(f"ERROR: these pages are not in the website: {', '.join(missing)}. Add them to PAGES here and to nav in mkdocs.yml")
    if out.exists():
        shutil.rmtree(out)
    for source, page in PAGES.items():
        (out / page).parent.mkdir(parents=True, exist_ok=True)
        (out / page).write_text(large_pictures(notes(links(source, (REPO / source).read_text(encoding="utf-8")))), encoding="utf-8")
    for source, image in IMAGES.items():
        (out / image).parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(REPO / source, out / image)
    print(f"{len(PAGES)} pages and {len(IMAGES)} image in {out}")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / ".site" / "src")
