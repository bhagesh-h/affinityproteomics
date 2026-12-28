#!/usr/bin/env bash
# Starts every image of the pipeline as a normal user and without a network, and runs its main program.
# Usage: containers/start_images.sh docker|apptainer
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
engine="${1:-}"

# Each image has at least one of these programs
# shellcheck disable=SC2016
program='test "$(id -u)" != 0 || { echo "runs as root"; exit 1; }
found=0
# A container does not run the activation scripts of conda, and Quarto needs their settings
for file in /opt/conda/etc/conda/activate.d/{deno,quarto}.sh; do if [ -f "$file" ]; then . "$file"; fi; done
for name in python3 Rscript quarto plink2 regenie multiqc; do
    command -v $name > /dev/null || continue
    text=$($name --version 2>&1) || { echo "$text"; exit 1; }
    echo "    $name: $(echo "$text" | grep -m 1 "[0-9]")"
    found=1
done
test $found = 1'

case "$engine" in
    docker) images=$(grep -rhoE "'(community\.wave\.seqera\.io|docker\.io)/[^']+'|\"docker\.io/[^\"]+\"" --include=main.nf modules) ;;
    # Images without a Singularity file are converted by Apptainer, as Nextflow does it
    apptainer) images=$(grep -rhoE "'(oras|https)://[^']+'|\"docker\.io/[^\"]+\"" --include=main.nf modules | sed 's#docker\.io/#docker://docker.io/#') ;;
    *) echo "Usage: $0 docker|apptainer" >&2; exit 1 ;;
esac

failed=0
for image in $(echo "$images" | tr -d "'\"" | sort -u); do
    echo "$image"
    if [[ "$engine" == docker ]]; then
        docker run --rm --network none -u 1234:1234 -e HOME=/tmp "$image" bash -c "$program" || failed=1
    else
        folder=$(mktemp -d)
        if [[ "$image" == https://* ]]; then curl -sSfL -o "$folder/image.sif" "$image"; else apptainer pull --disable-cache "$folder/image.sif" "$image" > "$folder/log" 2>&1 || cat "$folder/log"; fi
        apptainer exec --cleanenv --containall --net --network none "$folder/image.sif" bash -c "$program" || failed=1
        rm -rf "$folder"
    fi
done
exit "$failed"
