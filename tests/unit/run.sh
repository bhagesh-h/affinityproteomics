#!/usr/bin/env bash
# Runs all unit tests side by side. Fails if one of them fails.
cd "$(dirname "$0")" || exit 1
# shellcheck disable=SC2016
printf '%s\n' test_*.py | xargs -P 4 -I{} bash -c 'out="$(python3 "$1" 2>&1)"; code=$?; echo "== $1"; echo "$out"; exit $code' _ {}
