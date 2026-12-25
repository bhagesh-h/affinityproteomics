#!/usr/bin/env bash
# Blocks commits of protein data files outside the test folders. Study data must
# stay outside the repository; small public or made-up files belong in tests/data.
# A file counts as protein data by its extension or by its first line, because
# exports are often plain .csv or .txt files.

set -euo pipefail

status=0
while IFS= read -r -d '' file; do
    case "${file}" in
        tests/data/*|modules/local/*/tests/*|subworkflows/local/*/tests/*) continue ;;
    esac
    reason=""
    case "${file,,}" in
        *.parquet|*.xlsx|*.xls|*.adat|*.npx.csv|*.npx.csv.gz) reason="file type" ;;
        *.csv|*.tsv|*.txt)
            header="$(git show ":${file}" | head -c 4096 | tr '\r' '\n' | head -n 1 || true)"
            if [[ "${header}" == *OlinkID* && "${header}" == *NPX* ]]; then reason="Olink header"; fi
            ;;
    esac
    if [[ -n "${reason}" ]]; then
        echo "Commit blocked, protein data outside tests/data (${reason}): ${file}"
        status=1
    fi
done < <(git diff --cached --name-only --diff-filter=ACMR -z)

exit "${status}"
