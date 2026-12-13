#!/bin/bash
# Run all classification cases from the JPP 2023 paper
# (Albert, Buchholz, Kasilov, Kernbichler, Rath, J. Plasma Phys. 89, 955890301).
# The three VMEC equilibria are read from the directory WOUT_DIR.
set -euo pipefail

SIMPLE_X="$(cd "$(dirname "$0")/../.." && pwd)/build/simple.x"
EXAMPLE_DIR="$(cd "$(dirname "$0")" && pwd)"
BASE_DIR="${1:-/tmp/simple_classification}"

if [ ! -x "$SIMPLE_X" ]; then
    echo "ERROR: simple.x not found. Build with: make"
    exit 1
fi

mkdir -p "$BASE_DIR"

WOUT_FILES=(wout_23_1900_fix_bdry.nc wout_qh_8_7.nc wout_henneberg_qa.nc)
missing=()
for name in "${WOUT_FILES[@]}"; do
    [ -f "${WOUT_DIR:-}/$name" ] || missing+=("$name")
done
if [ ${#missing[@]} -gt 0 ]; then
    echo "ERROR: set WOUT_DIR to a directory containing ${WOUT_FILES[*]}"
    echo "Missing in '${WOUT_DIR:-}': ${missing[*]}"
    exit 1
fi
WOUT_DIR="$(cd "$WOUT_DIR" && pwd)"

run_case() {
    local case_name="$1"
    local dir="$BASE_DIR/$case_name"

    mkdir -p "$dir"
    cp "$EXAMPLE_DIR/configs/${case_name}.in" "$dir/simple.in"

    for name in "${WOUT_FILES[@]}"; do
        ln -sf "$WOUT_DIR/$name" "$dir/"
    done

    echo "=== Running $case_name ==="
    local t0; t0=$(date +%s)
    (cd "$dir" && "$SIMPLE_X")
    echo "=== $case_name done in $(($(date +%s) - t0))s ==="
}

if [ $# -gt 1 ]; then
    shift  # skip base_dir
    for case_name in "$@"; do run_case "$case_name"; done
else
    for case_name in \
        qi_s03 qi_s06 qh_s03 qh_s06 qa_s03 qa_s06 \
        qi_fig8 qh_fig8 qa_fig8 \
        qi_volume qh_volume qa_volume; do
        run_case "$case_name"
    done
fi

echo "All runs complete. Results in $BASE_DIR"
