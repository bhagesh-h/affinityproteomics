#!/usr/bin/env bash
# Before each release: the complete test study with Docker, then without a network for the tasks, then with -resume.
# The last run must not repeat any task. Results go to $NFDEV_OUT_ROOT/results/release_check.
# Usage: dev/release_check.sh [profile]     (default: test)
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
profile="${1:-test}"
# shellcheck disable=SC1090
source "${NFDEV_ENV:-.nfdev.env}"
folder="${NFDEV_OUT_ROOT}/results/release_check"
mkdir -p "${folder}"
# Nextflow itself downloads the input files. Only the tasks lose the network
echo "docker.runOptions = '-u \$(id -u):\$(id -g) --network none'" > "${folder}/no_network.config"

run() {
    local name="$1"
    shift
    dev/nfdev nextflow run "${PWD}" -profile "${profile},docker" --outdir "${folder}/${name%_again}" -work-dir "${folder}/work_${name%_again}" -ansi-log false "$@" > "${folder}/${name}.log" 2>&1 < /dev/null ||
        { tail -n 30 "${folder}/${name}.log"; echo "FAILED: ${name}"; exit 1; }
    echo "ok: ${name}, $(grep -c 'Submitted process' "${folder}/${name}.log" || true) tasks started, $(grep -c 'Cached process' "${folder}/${name}.log" || true) from the cache"
}

run docker
run no_network -c "${folder}/no_network.config"
run no_network_again -c "${folder}/no_network.config" -resume
if grep 'Submitted process' "${folder}/no_network_again.log"; then
    echo "FAILED: -resume repeated these tasks"
    exit 1
fi
# Optional analyses that stop with an error do not stop the run, but a release must not have any
if grep -l 'not_finished' "${folder}"/*/multiqc/multiqc_report.html; then
    echo "FAILED: these reports name analyses that did not finish"
    exit 1
fi
echo "The release check passed"
