#!/usr/bin/env bash
#
# Runs nf-test, and starts it again if GitHub did not deliver the list of nf-test plugins.
# This happens before any test starts. Every other error ends the script at once, so that a failed test is never repeated.
#
set -uo pipefail

log=$(mktemp)
for attempt in 1 2 3 4 5; do
    nf-test "$@" 2>&1 | tee "$log"
    code=${PIPESTATUS[0]}
    if [[ $code -eq 0 ]] || ! grep -q "Syntax errors in nf-test config file: .*Server returned HTTP response code: 5" "$log"; then
        exit "$code"
    fi
    echo "The list of nf-test plugins could not be downloaded (attempt $attempt of 5)" >&2
    sleep "${NFT_RETRY_SECONDS:-$((attempt * 20))}"
done
exit "$code"
