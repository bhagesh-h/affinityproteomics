#!/usr/bin/env bash
# Runs the unit tests, four classes at a time. Fails if one of them fails.
cd "$(dirname "$0")" || exit 1
# shellcheck disable=SC2016
grep -oE '^class \w+' test_*.py | sed 's/:class / /' | xargs -P 4 -L 1 bash -c '
    out="$(python3 "$1" "$2" 2>&1)"
    code=$?
    # 5 means that the class has no tests of its own
    [[ $code == 5 ]] && exit 0
    printf "== %s %s\n%s\n" "$1" "$2" "$out"
    exit $code' _
