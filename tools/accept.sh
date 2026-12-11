#!/bin/sh
set -eu
root=$(CDPATH='' cd "$(dirname "$0")/.." && pwd)
build="${1:-$root/build}"
app="$build/thermal-handoff"
test_suite="$build/thermal-tests"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
scene="$root/fixtures/handoff.therm"
"$test_suite" numerics
"$app" run "$scene" "$work/full"
"$app" pause "$scene" 2 "$work/checkpoint"
"$app" resume "$scene" "$work/checkpoint" "$work/resumed"
cmp "$work/full" "$work/resumed"
"$app" verify "$scene" "$work/resumed"
"$app" inspect "$work/resumed" west-rim > "$work/west"
grep '^reading west-rim transfer ' "$work/west"
grep '^outcome review$' "$work/west"
"$app" section "$scene" "$work/checkpoint" 0 9 2 12 6
"$app" measure "$root/fixtures/memory.therm" 98304
sh "$root/tools/batch-flow.sh" "$app" "$root" "$work/batch-flow"
