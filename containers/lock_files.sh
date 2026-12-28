#!/usr/bin/env bash
# Lists every package of the images that are made with conda, also the ones that environment.yml does not name.
# Each list has the address and the checksum of each package. containers/lock.Dockerfile makes the same image again.
#
#   containers/lock_files.sh          writes containers/locks/, needs Docker
#   containers/lock_files.sh --check  only looks if each image has its list, and no list is left over
#
# affinityproteomics-olinkanalyze is not here, because its Dockerfile has the date of the CRAN packages.
# affinityproteomics-agingclocks and -signatures have the packages of the image that their Dockerfiles start from.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

images=$(grep -rhoE "'community\.wave\.seqera\.io/[^']+'" --include=main.nf modules/local | tr -d "'" | sort -u)
name_of() { basename "$1" | sed 's/:/--/'; }

if [[ "${1:-}" == "--check" ]]; then
    wanted=$(for image in $images; do echo "$(name_of "$image").txt"; done | sort)
    diff <(echo "$wanted") <(find containers/locks -name '*.txt' -printf '%f\n' | sort) || { echo "Run containers/lock_files.sh" >&2; exit 1; }
    exit 0
fi

rm -f containers/locks/*.txt
for image in $images; do
    file="containers/locks/$(name_of "$image").txt"
    {
        echo "# Image: $image"
        echo "# platform: linux-64"
        echo "@EXPLICIT"
        # shellcheck disable=SC2016
        docker run --rm --network none --entrypoint sh "$image" -c 'for file in /opt/conda/conda-meta/*.json; do sed -n '"'"'s/^ *"\(url\|md5\)": "\([^"]*\)".*/\1 \2/p'"'"' "$file" | sort -r | cut -d" " -f2 | paste -s -d"#"; done' | sort
    } > "$file"
    echo "$file: $(grep -c '^https' "$file") packages"
done
