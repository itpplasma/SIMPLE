#!/bin/bash

# Run golden record tests for a SIMPLE build
# Usage: run_golden_tests.sh <project_root> <run_dir> <test_data_dir> [single_case] [build_dir]

set -e

# Use every core available to this process (nproc honours Slurm/cgroup CPU
# sets); GOLDEN_RECORD_OMP_THREADS overrides it when several golden cases
# share one allocation. Reference and current always run with the same count.
export OMP_NUM_THREADS="${GOLDEN_RECORD_OMP_THREADS:-$(nproc)}"
export OMP_DYNAMIC=FALSE

PROJECT_ROOT="$1"
RUN_DIR="$2"
TEST_DATA_DIR="$3"
SINGLE_CASE="$4"  # Optional: specific test case to run

if [ -z "$PROJECT_ROOT" ] || [ -z "$RUN_DIR" ] || [ -z "$TEST_DATA_DIR" ]; then
    echo "Usage: $0 <project_root> <run_dir> <test_data_dir> [single_case] [build_dir]"
    exit 1
fi

BUILD_DIR="${5:-$PROJECT_ROOT/build}"
SIMPLE_EXE="$BUILD_DIR/simple.x"
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# Test case directory in the project being tested
PROJECT_TEST_DIR="$PROJECT_ROOT/test/golden_record"

if [ ! -f "$SIMPLE_EXE" ]; then
    echo "Error: SIMPLE executable not found at $SIMPLE_EXE"
    exit 1
fi

# Create run directory
mkdir -p "$RUN_DIR"

# Find test cases from the project being tested (not from caller's source tree)
if [ -n "$SINGLE_CASE" ]; then
    # Check if requested test case exists in this project version
    if [ ! -f "$PROJECT_TEST_DIR/$SINGLE_CASE/simple.in" ]; then
        echo "Test case $SINGLE_CASE not present in this version, skipping."
        echo "All tests completed successfully"
        exit 0
    fi
    TEST_CASES="$SINGLE_CASE"
    echo "Running single test case: $SINGLE_CASE"
else
    TEST_CASES=$(cd "$PROJECT_TEST_DIR" && find . -name simple.in -exec dirname {} \; | sed 's|^\./||' | grep -v "^\.$" | sort)
    echo "Running all test cases"
fi

echo "Running tests for: $PROJECT_ROOT"
echo "Output directory: $RUN_DIR"
echo "Test cases: $TEST_CASES"
echo "Checking for optional symplectic tokamak regression..."

# Cases share downloaded equilibria and converted coils. Finish preparation
# before another case reads them, then allow their numerical runs to overlap.
exec 9>"$TEST_DATA_DIR/.prepare.lock"
flock 9

# Test data pinned by URL and SHA-256 (as test/tests/CMakeLists.txt and
# ci/bundle.sh, whose offline wget serves these URLs); transient server errors
# are retried.
fetch_test_data() {
    local url=$1 out=$2 sha=$3
    wget -q --tries=5 --waitretry=10 --retry-on-http-error=429,500,502,503,504 \
        "$url" -O "$out.tmp.$$"
    echo "$sha  $out.tmp.$$" | sha256sum -c --quiet
    mv -f "$out.tmp.$$" "$out"
}

# Download wout.nc if not present in test data directory
WOUT_FILE="$TEST_DATA_DIR/wout.nc"
if [ ! -f "$WOUT_FILE" ]; then
    echo "Downloading wout.nc..."
    fetch_test_data https://raw.githubusercontent.com/hiddenSymmetries/simsopt/912bdcc729d95433518c71df82b8cc45287908b3/tests/test_files/wout_LandremanPaul2021_QA_reactorScale_lowres_reference.nc \
        "$WOUT_FILE" 333ab8cef64c4b4f406e76209266fc3bf4d7976e9c28c162983c2120e112e771
fi

# Download NCSX wout.nc for coils tests
WOUT_NCSX_FILE="$TEST_DATA_DIR/wout_ncsx.nc"
if [ ! -f "$WOUT_NCSX_FILE" ]; then
    echo "Downloading NCSX wout.nc..."
    fetch_test_data https://raw.githubusercontent.com/hiddenSymmetries/simsopt/912bdcc729d95433518c71df82b8cc45287908b3/tests/test_files/wout_c09r00_fixedBoundary_0.5T_vacuum_ns201.nc \
        "$WOUT_NCSX_FILE" 36926d748099bc7abc138d82bdd4b447d2579f08f50189f27d441cf96c1b51e0
fi

# Download and convert NCSX coils file
COILS_STELLOPT="$TEST_DATA_DIR/coils.c09r00"
COILS_SIMPLE="$TEST_DATA_DIR/coils.c09r00.simple"
if [ ! -f "$COILS_SIMPLE" ]; then
    echo "Downloading NCSX coils file..."
    fetch_test_data https://princetonuniversity.github.io/STELLOPT/examples/coils.c09r00 \
        "$COILS_STELLOPT" 3c429da06f4c062887a497a16e2d2bd10f0ecb0b8858c252698631f3853da428

    # Always use this raw in-tree conversion, never an importable libneo
    # converter: the golden coil field must not depend on the Python
    # environment (itpplasma/SIMPLE#573). It keeps every STELLOPT point,
    # including each coil's I=0 closing point, as neo_biotsavart expects
    # (segment i joins points i and i+1 and carries current(i)).
    echo "Converting coils to simple format (raw in-tree converter)..."
    python3 - "$COILS_STELLOPT" "$COILS_SIMPLE.tmp.$$" <<'EOF'
import sys
with open(sys.argv[1], "r") as f:
    coords = []
    currents = []
    in_filament = False
    for line in f:
        line = line.strip()
        if "begin filament" in line.lower():
            in_filament = True
        elif not in_filament or not line or line.startswith("#"):
            continue
        else:
            parts = line.split()
            if len(parts) >= 4:
                try:
                    x, y, z, I = float(parts[0]), float(parts[1]), float(parts[2]), float(parts[3])
                    coords.append([x, y, z])
                    currents.append(I)
                except ValueError:
                    pass
with open(sys.argv[2], "w") as f:
    f.write(f"{len(coords)}\n")
    for (x, y, z), I in zip(coords, currents):
        f.write(f"{x:.14E}   {y:.14E}   {z:.14E}   {I:.14E}\n")
EOF
    mv -f "$COILS_SIMPLE.tmp.$$" "$COILS_SIMPLE"
fi

# Downloads above go to per-process temporaries and are renamed into place,
# so concurrent golden tests never read a partially written data file.
# The golden_record_prepare fixture stops here after fetching the data.
if [ "${GOLDEN_RECORD_DATA_ONLY:-0}" = "1" ]; then
    exit 0
fi
flock -u 9
exec 9>&-

# Run each test case
for test_case in $TEST_CASES; do
    echo "Running test case: $test_case"

    # Check if test case exists in project being tested
    if [ ! -f "$PROJECT_TEST_DIR/$test_case/simple.in" ]; then
        echo "Skipping test case $test_case (not present in this version)"
        continue
    fi

    # Create test case directory
    test_dir="$RUN_DIR/$test_case"
    mkdir -p "$test_dir"

    # Copy input file from project being tested
    cp "$PROJECT_TEST_DIR/$test_case/simple.in" "$test_dir/"
    if [ -f "$PROJECT_TEST_DIR/$test_case/start.dat" ]; then
        cp "$PROJECT_TEST_DIR/$test_case/start.dat" "$test_dir/"
    fi

    # Determine which wout and coils files to use based on test case
    if [[ "$test_case" == *"_coils"* ]]; then
        # Coils test cases use NCSX wout and coils files
        ln -sf "$WOUT_NCSX_FILE" "$test_dir/wout.nc"
        ln -sf "$COILS_SIMPLE" "$test_dir/coils.simple"
    elif [[ "$test_case" == "spectre" ]]; then
        # Multi-volume SPECTRE field from the libneo checkout of this build
        ln -sf "$BUILD_DIR/_deps/libneo-src/test/spectre/data/spectre_test.h5" \
            "$test_dir/spectre.h5"
    elif [[ "$test_case" == *"_ncsx"* ]]; then
        # NCSX test cases use NCSX wout without coils
        ln -sf "$WOUT_NCSX_FILE" "$test_dir/wout.nc"
    else
        # Regular test cases use standard wout
        ln -sf "$WOUT_FILE" "$test_dir/wout.nc"
    fi

    # Run SIMPLE
    cd "$test_dir"
    start_ns=$(date +%s%N)
    "$SIMPLE_EXE" > simple.log 2>&1
    run_rc=$?
    end_ns=$(date +%s%N)

    runtime_s=$(python -c "print((${end_ns} - ${start_ns})/1.0e9)")
    echo "$runtime_s" > runtime_seconds.txt
    printf "%s\t%s\n" "$test_case" "$runtime_s" >> "$RUN_DIR/runtime_seconds.tsv"

    if [ $run_rc -ne 0 ]; then
        echo "Error: SIMPLE failed for test case $test_case"
        cat simple.log
        exit 1
    fi

    # Check for expected output files
    if [ ! -f "confined_fraction.dat" ]; then
        echo "Error: confined_fraction.dat not found for test case $test_case"
        exit 1
    fi

    if [ ! -f "times_lost.dat" ]; then
        echo "Error: times_lost.dat not found for test case $test_case"
        exit 1
    fi

    # Run albert diagnostic for albert_coils test cases
    if [[ "$test_case" == "albert_coils" ]]; then
        # The diagnostic programs initialize SIMPLE and write the normal orbit
        # output files as a side effect.  Keep those files away from the orbit
        # run above so the golden comparison sees the actual 32-particle result.
        diag_dir="$test_dir/diagnostics"
        mkdir -p "$diag_dir"
        rm -f "$diag_dir/albert_coils_diagnostic.dat" \
            "$diag_dir/albert_intermediate.dat" \
            "$test_dir/albert_coils_diagnostic.dat" \
            "$test_dir/albert_intermediate.dat"
        ln -sfn ../simple.in "$diag_dir/simple.in"
        ln -sfn ../wout.nc "$diag_dir/wout.nc"
        ln -sfn ../coils.simple "$diag_dir/coils.simple"

        ALBERT_DIAG_BIN="$BUILD_DIR/test/tests/field_can/test_field_can_albert_coils_diagnostic.x"
        if [ -x "$ALBERT_DIAG_BIN" ]; then
            echo "Running Albert coordinate diagnostic..."
            if (cd "$diag_dir" && "$ALBERT_DIAG_BIN") >> simple.log 2>&1; then
                cp "$diag_dir/albert_coils_diagnostic.dat" "$test_dir/"
            else
                echo "Warning: Albert diagnostic failed (non-fatal)"
            fi
        fi
        # Also run intermediate values test for detailed regression tracking
        ALBERT_INTER_BIN="$BUILD_DIR/test/tests/field_can/test_albert_intermediate.x"
        if [ -x "$ALBERT_INTER_BIN" ]; then
            echo "Running Albert intermediate values diagnostic..."
            if (cd "$diag_dir" && "$ALBERT_INTER_BIN") >> simple.log 2>&1; then
                cp "$diag_dir/albert_intermediate.dat" "$test_dir/"
            else
                echo "Warning: Albert intermediate diagnostic failed (non-fatal)"
            fi
        fi
    fi

    echo "Test case $test_case completed successfully"
done

#
# Optional symplectic tokamak regression (test_sympl_tok.x)
#
SYMP_TOK_BIN="$BUILD_DIR/test/tests/test_sympl_tok.x"
SYMP_TOK_DIR="$RUN_DIR/sympl_tokamak"
if [ -x "$SYMP_TOK_BIN" ]; then
    echo "Running symplectic tokamak regression via test_sympl_tok.x"
    mkdir -p "$SYMP_TOK_DIR"
    cd "$SYMP_TOK_DIR"
    "$SYMP_TOK_BIN" > sympl_tokamak.log 2>&1
    if [ $? -ne 0 ]; then
        echo "Error: test_sympl_tok.x failed; see $SYMP_TOK_DIR/sympl_tokamak.log"
        exit 1
    fi
    echo "Symplectic tokamak regression completed."
else
    echo "Skipping symplectic tokamak regression (binary not found at $SYMP_TOK_BIN)"
fi

echo "All tests completed successfully"
