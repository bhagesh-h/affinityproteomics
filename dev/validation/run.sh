#!/usr/bin/env bash
# Checks the statistics with made-up studies whose answer is known. The results are in docs/validation.md
# Usage: dev/validation/run.sh <empty output folder> [check...]
# The studies are analysed with the scripts and the containers of the pipeline. VALIDATION_CPUS: number of CPUs (default 4)
set -euo pipefail

repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
mkdir -p "$1"
out=$(cd "$1" && pwd)
shift
cpus=${VALIDATION_CPUS:-4}
[[ $# -gt 0 ]] || set -- no_effect known_effects uneven_plates kinds_of_models two_kinds_of_data mediation bridging

image() { grep -oh "'community.wave[^']*'" "$repo/modules/local/npx/$1/main.nf" | tr -d "'"; }
inside() {
    docker run --rm --network none --cpus "$cpus" --memory 8g -u "$(id -u):$(id -g)" -e PYTHONDONTWRITEBYTECODE=1 -e CPUS="$cpus" \
        -e OMP_NUM_THREADS=1 -e OPENBLAS_NUM_THREADS=1 -v "$repo:/repo:ro" -v "$out:/out" -w "/out/$check" "$(image "$1")" bash -euo pipefail -c "$2"
}

failed=0
for check in "$@"; do
    [[ ! -e $out/$check ]] || { echo "$out/$check exists. Choose an empty folder" >&2; exit 1; }
    mkdir "$out/$check"
    if [[ $check == bridging ]]; then
        printf '\n### %s\n\n' "$check"
        inside omics "python3 /repo/dev/validation/bridging.py /out/$check" | tee "$out/$check.md" || failed=1
        continue
    fi
    inside context "python3 /repo/dev/validation/studies.py $check /out/$check"
    if [[ $check == two_kinds_of_data ]]; then
        # shellcheck disable=SC2016
        inside context 'for truth in $(find . -name truth.tsv); do cd "/out/two_kinds_of_data/$(dirname "$truth")"
            npx_joint=/repo/bin/npx_joint.py
            python3 $npx_joint --protein_results protein_results.tsv --rna_results rna_results.tsv --protein_sets protein_sets.tsv --rna_sets rna_sets.tsv --analysis study --model known --data rna --prefix out 2> joint.log; done'
    elif [[ $check == mediation ]]; then
        # shellcheck disable=SC2016
        inside association 'find . -name "*.model.json" | sort | xargs -P "$CPUS" -I{} bash -c '"'"'cd "$(dirname {})"
            Rscript /repo/bin/npx_mediation.R --npx npx.parquet --samples samples.tsv --model path.model.json --analysis study --cpus 1 --prefix path > path.log 2>&1 || { cat path.log; exit 1; }'"'"
    else
        robustness=yes
        [[ $check != known_effects ]] || robustness=no
        # shellcheck disable=SC2016
        inside association 'find . -name "*.model.json" | sort | xargs -P "$CPUS" -I{} bash -c '"'"'cd "$(dirname {})"; name=$(basename {} .model.json)
            Rscript /repo/bin/npx_association.R --npx npx.parquet --samples samples.tsv --model $name.model.json --analysis study --cpus 1 --prefix $name --fdr 0.05 --skip_robustness '$robustness' > $name.log 2>&1 || { cat $name.log; exit 1; }'"'"
        if [[ $check == known_effects ]]; then
            # shellcheck disable=SC2016
            inside context 'for study in */; do cd "/out/known_effects/$study"
                python3 /repo/bin/npx_interpret.py --results groups_results.tsv --model groups_model.json --design groups_design.tsv --context groups_context.tsv --robustness groups_robustness.tsv --rules /repo/assets/evidence_rules.yml --prefix groups > interpret.log 2>&1 || { cat interpret.log; exit 1; }; done'
        fi
    fi
    printf '\n### %s\n\n' "$check"
    inside context "python3 /repo/dev/validation/score.py $check /out/$check" | tee "$out/$check.md" || failed=1
done
exit "$failed"
