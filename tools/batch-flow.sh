#!/bin/sh
# End-to-end batch-closure flow for the two representative batch layouts:
#   settle (continuous) -> independent artifact audit -> pause at the first
#   pickup boundary (pre-removal field) -> settle-resume with the actual
#   pickup record -> byte comparability -> deterministic verification ->
#   prefix risk-record report -> batch-scoped inspection.
# Usage: batch-flow.sh <thermal-handoff> <source-root> <work-dir>
set -eu

app=${1:?missing thermal-handoff path}
root=${2:?missing source root}
work=${3:?missing work directory}
rm -rf "$work"
mkdir -p "$work"

check_python() {
    if command -v python3 >/dev/null 2>&1; then
        python3 -I "$root/tools/batch-check.py" "$1"
    else
        echo "batch-flow: python3 unavailable; skipped external artifact audit"
    fi
}

run_case() {
    name=$1
    removed_batch=$2
    removed_probe=$3
    surviving_probe=$4
    prefix_stage=$5
    post_stage=$6
    scene="$root/fixtures/$name.therm"
    pickups="$root/fixtures/$name.pickup"
    full="$work/$name.full.batch"
    resumed="$work/$name.resumed.batch"
    checkpoint="$work/$name.pre-pickup.checkpoint"
    prefix_report="$work/$name.prefix.report"
    hot_view="$work/$name.batch-view.txt"
    probe_view="$work/$name.probe-view.txt"

    echo "== batch flow: $name (adjacent/separated layout) =="
    "$app" settle "$scene" "$pickups" "$full"
    check_python "$full"

    # The next shift receives the field exactly at the intermediate station,
    # before the pickup transition, plus the actual pickup record.
    "$app" pause "$scene" 1 "$checkpoint"
    "$app" settle-resume "$scene" "$pickups" "$checkpoint" "$resumed"
    cmp "$full" "$resumed"
    echo "batch-flow: continuous and recovered reports byte-identical"

    "$app" settle-verify "$scene" "$pickups" "$full"
    "$app" checkpoint-report "$scene" "$checkpoint" "$prefix_report"
    "$app" verify "$scene" "$prefix_report"
    grep -q "^reading $removed_probe $prefix_stage " "$prefix_report"
    echo "batch-flow: pre-removal risk record still independently verifiable"

    "$app" batch-inspect "$full" "$removed_batch" > "$hot_view"
    grep -q "carry-check $removed_batch" "$hot_view"
    grep -q "rack-check $removed_batch" "$hot_view"
    grep -q "^reading $removed_probe $prefix_stage " "$hot_view"
    if grep -q "^reading $removed_probe $post_stage " "$hot_view"; then
        echo "batch-flow: removed batch must not accumulate post-pickup readings" >&2
        exit 1
    fi

    "$app" batch-inspect "$full" "$surviving_probe" > "$probe_view"
    grep -q "^reading $surviving_probe $prefix_stage " "$probe_view"
    grep -q "^reading $surviving_probe $post_stage " "$probe_view"
    echo "batch-flow: $name evidence complete and comparable"
}

run_case batch-adjacent hot-piece hot-core cool-core carry shock
run_case batch-separated hot-piece hot-core cool-near transport shock

echo "batch-flow passed"
