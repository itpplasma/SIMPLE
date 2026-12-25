#!/bin/bash
CLONE_URL="https://github.com/itpplasma/SIMPLE.git"

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
CUR_VER=$(git -C "$SCRIPT_DIR" describe --tags --always --dirty)
REF_VER=${1:-"main"}
SINGLE_CASE=${2:-""}  # Optional: specific test case to run

# Allow override of directories via environment variables
GOLDEN_RECORD_BASE_DIR=${GOLDEN_RECORD_BASE_DIR:-"$(pwd)/golden_record"}
GOLDEN_RECORD_REF_DIR=${GOLDEN_RECORD_REF_DIR:-""}
GOLDEN_RECORD_CUR_DIR=${GOLDEN_RECORD_CUR_DIR:-""}

# Set up deterministic directories
if [ -z "$GOLDEN_RECORD_REF_DIR" ]; then
    PROJECT_ROOT_REF="$GOLDEN_RECORD_BASE_DIR/simple_$REF_VER"
else
    PROJECT_ROOT_REF="$GOLDEN_RECORD_REF_DIR"
fi

if [ -z "$GOLDEN_RECORD_CUR_DIR" ]; then
    PROJECT_ROOT_CUR=$(cd "$SCRIPT_DIR/../.." && pwd)
else
    PROJECT_ROOT_CUR="$GOLDEN_RECORD_CUR_DIR"
fi

CURRENT_BUILD_DIR=${GOLDEN_RECORD_CUR_BUILD_DIR:-"$PROJECT_ROOT_CUR/build"}

RUN_DIR_REF="$GOLDEN_RECORD_BASE_DIR/runs/run_$REF_VER"
RUN_DIR_CUR="$GOLDEN_RECORD_BASE_DIR/runs/run_$CUR_VER"
TEST_DATA_DIR="$GOLDEN_RECORD_BASE_DIR/test_data"
GOLDEN_LIBNEO_REF=${GOLDEN_LIBNEO_REF:-15dd88956ae295274ae44b47a50a16d216036a21}

# Find test cases - they should be copied by CMake to the golden_record directory
if [ -n "$SINGLE_CASE" ]; then
    # Single test case specified
    TEST_CASES="$SINGLE_CASE"
elif [ -d "$GOLDEN_RECORD_BASE_DIR/test_cases" ]; then
    TEST_CASES="$(cd "$GOLDEN_RECORD_BASE_DIR/test_cases" && find . -name simple.in -exec dirname {} \; | sed 's|^\./||' | sort)"
else
    # Fallback to original location if CMake hasn't copied them yet
    TEST_CASES="$(cd "$SCRIPT_DIR" && find . -name simple.in -exec dirname {} \; | sed 's|^\./||' | sort)"
fi

echo "Golden record base directory: $GOLDEN_RECORD_BASE_DIR"
echo "Reference version: $REF_VER"
echo "Current version: $CUR_VER"
echo "Project root (reference): $PROJECT_ROOT_REF"
echo "Project root (current): $PROJECT_ROOT_CUR"
echo "Test run directories:"
echo "  Current: $RUN_DIR_CUR"
echo "  Reference: $RUN_DIR_REF"

handle_success() {
    echo "Tests completed successfully."
    echo "Results preserved in: $GOLDEN_RECORD_BASE_DIR"
}

handle_failure() {
    local exit_code=$1
    echo "Tests failed with exit code: $exit_code"
    echo "Results preserved for debugging in: $GOLDEN_RECORD_BASE_DIR"
    exit $exit_code
}

# Determine and check out appropriate libneo version for historical builds
setup_libneo() {
    local PROJECT_ROOT="$1"
    local BASE_DIR="$(dirname "$PROJECT_ROOT")"
    local LIBNEO_URL="https://github.com/itpplasma/libneo.git"

    # Timestamp of SIMPLE commit
    local SIMPLE_TS
    SIMPLE_TS=$(git -C "$PROJECT_ROOT" log -1 --format=%ct)

    # Cache repository with all tags for lookup
    local LIBNEO_TAGS_DIR="$BASE_DIR/libneo_tags"
    if [ ! -d "$LIBNEO_TAGS_DIR/.git" ]; then
        git clone --quiet --no-checkout "$LIBNEO_URL" "$LIBNEO_TAGS_DIR"
    else
        git -C "$LIBNEO_TAGS_DIR" fetch --tags --quiet
    fi

    # Find newest tag not newer than SIMPLE commit
    # Use creatordate which works for both annotated and lightweight tags
    local LIBNEO_TAG
    LIBNEO_TAG=$(git -C "$LIBNEO_TAGS_DIR" for-each-ref --sort=-creatordate \
        --format '%(refname:short) %(creatordate:unix)' refs/tags | while read tag ts; do
            # Check that timestamp is not empty and is valid
            if [ -n "$ts" ] && [ "$ts" -le "$SIMPLE_TS" ] 2>/dev/null; then
                echo "$tag"
                break
            fi
        done)

    if [ -z "$LIBNEO_TAG" ]; then
        echo "No suitable libneo tag found; using oldest available for compatibility"
        # Use oldest tag for better compatibility with historical commits
        LIBNEO_TAG=$(git -C "$LIBNEO_TAGS_DIR" for-each-ref --sort=creatordate \
            --format '%(refname:short)' refs/tags | head -n 1)
    fi

    echo "Using libneo tag: $LIBNEO_TAG"
    local LIBNEO_TAG_DIR="$BASE_DIR/libneo_$LIBNEO_TAG"
    if [ ! -d "$LIBNEO_TAG_DIR/.git" ]; then
        git clone --quiet --branch "$LIBNEO_TAG" --depth 1 "$LIBNEO_URL" "$LIBNEO_TAG_DIR"
    fi

    ln -sfn "$LIBNEO_TAG_DIR" "$BASE_DIR/libneo"
}

main() {
    set -e  # Exit on any error

    # Create base directories
    mkdir -p "$GOLDEN_RECORD_BASE_DIR"
    mkdir -p "$TEST_DATA_DIR"

    # Resource groups allow cases to overlap. Protect only shared reference
    # preparation; the numerical runs below use separate case directories.
    mkdir -p "$(dirname "$PROJECT_ROOT_REF")"
    exec 9>"$PROJECT_ROOT_REF.build.lock"
    flock 9

    local REF_CONTRACT_STAMP="$PROJECT_ROOT_REF/build/.golden-libneo-ref"
    if [ -f "$PROJECT_ROOT_REF/build/simple.x" ] && \
       [ "$(cat "$REF_CONTRACT_STAMP" 2>/dev/null)" != "$GOLDEN_LIBNEO_REF" ]; then
        rm -rf "$PROJECT_ROOT_REF/build"
    fi

    # Check if we need to build reference version
    if [ ! -f "$PROJECT_ROOT_REF/build/simple.x" ]; then
        echo "Reference build not found, cloning and building..."
        clone "$REF_VER" "$PROJECT_ROOT_REF" || handle_failure $?
        build "$PROJECT_ROOT_REF" || handle_failure $?
    else
        echo "Using existing reference build at: $PROJECT_ROOT_REF/build/simple.x"
    fi
    flock -u 9
    exec 9>&-

    # The CTest fixture golden_record_prepare builds the reference and fetches
    # the shared test data once, so the per-case tests can run in parallel.
    if [ "${GOLDEN_RECORD_PREPARE_ONLY:-0}" = "1" ]; then
        GOLDEN_RECORD_DATA_ONLY=1 "$SCRIPT_DIR/run_golden_tests.sh" \
            "$PROJECT_ROOT_REF" "$RUN_DIR_REF" "$TEST_DATA_DIR" || handle_failure $?
        echo "Reference build and test data are ready."
        exit 0
    fi

    # Check if current version needs building (it should already be built)
    if [ ! -f "$CURRENT_BUILD_DIR/simple.x" ]; then
        echo "Current build not found at: $CURRENT_BUILD_DIR/simple.x"
        handle_failure 1
    else
        echo "Using current build at: $CURRENT_BUILD_DIR/simple.x"
    fi

    # Use the new scripts to run tests and compare
    "$SCRIPT_DIR/run_golden_tests.sh" "$PROJECT_ROOT_REF" "$RUN_DIR_REF" "$TEST_DATA_DIR" "$SINGLE_CASE" || handle_failure $?
    "$SCRIPT_DIR/run_golden_tests.sh" "$PROJECT_ROOT_CUR" "$RUN_DIR_CUR" "$TEST_DATA_DIR" "$SINGLE_CASE" \
        "$CURRENT_BUILD_DIR" || handle_failure $?

    # These historical references predate physical endpoint momentum validation.
    # Preserve their raw runs; compare coil orbits with the qualified #560
    # records instead. Other cases, diagnostics and tolerances are unchanged.
    local comparison_ref="$RUN_DIR_REF" reference_revision baseline_set=""
    reference_revision=$(git -C "$PROJECT_ROOT_REF" rev-parse HEAD)
    case "$reference_revision" in
        9ec87fda7d42864b85121eb901375183aa2ba34c|9a6697e192f37c73a4acd2eda2b6a6a8b6e31092)
            baseline_set=physical_momentum
            ;;
    esac
    # A reference that predates the physical-direction coil field (#622) is
    # compared through the records of that corrected field, only for a
    # candidate that contains it.
    local direction_marker=src/field/field_splined.f90
    if [ -z "$baseline_set" ] && \
       grep -q regular_cartesian_direction "$PROJECT_ROOT_CUR/$direction_marker" && \
       ! grep -q regular_cartesian_direction "$PROJECT_ROOT_REF/$direction_marker" \
           2>/dev/null; then
        baseline_set=physical_direction
    fi
    # A reference that still rejects symplectic Euler steps at 0.5 % momentum
    # (#560) is compared through the records without that gate (#697), only
    # for a candidate that contains the fix.
    local jump_marker=src/simple_main.f90
    if [ -z "$baseline_set" ] && \
       grep -q SYMPLECTIC_JUMP_FRACTION "$PROJECT_ROOT_CUR/$jump_marker" && \
       ! grep -q SYMPLECTIC_JUMP_FRACTION "$PROJECT_ROOT_REF/$jump_marker" \
           2>/dev/null; then
        baseline_set=symplectic_jump
    fi
    # A reference whose Albert psi grid stops at the smallest edge value of
    # A_theta, inside the plasma, is compared through the records of the grid
    # that contains the whole plasma, only for a candidate that has it.
    local albert_marker=src/field/field_can_albert.f90
    if [ -z "$baseline_set" ] && \
       grep -q psi_edge_any "$PROJECT_ROOT_CUR/$albert_marker" && \
       ! grep -q psi_edge_any "$PROJECT_ROOT_REF/$albert_marker" \
           2>/dev/null; then
        baseline_set=albert_plasma_grid
    fi
    # A reference that extrapolates the Albert tables beyond the outer surface
    # with a polynomial of degree five is compared through the records of the
    # linear continuation, only for a candidate that has it.
    local continuation_marker=src/field/psi_transform.f90
    if [ -z "$baseline_set" ] && \
       grep -q psi_known "$PROJECT_ROOT_CUR/$continuation_marker" && \
       ! grep -q psi_known "$PROJECT_ROOT_REF/$continuation_marker" \
           2>/dev/null; then
        baseline_set=albert_edge_continuation
    fi
    # A reference that solves the midpoint step together with its end radius
    # leaves the end point less converged, so its SPECTRE losses depend on the
    # Newton tolerance. Compare them through the records of the 4-equation
    # solve, only for a candidate that has it.
    local midpoint_marker=src/orbit_newton.f90
    if [ -z "$baseline_set" ] && \
       grep -q end_radius_update "$PROJECT_ROOT_CUR/$midpoint_marker" && \
       ! grep -q end_radius_update "$PROJECT_ROOT_REF/$midpoint_marker" \
           2>/dev/null; then
        baseline_set=midpoint_end_radius
    fi
    if [ -n "$baseline_set" ]; then
        comparison_ref="$RUN_DIR_CUR.reference"
        local case_name baseline
        for case_name in $TEST_CASES; do
            mkdir -p "$comparison_ref/$case_name"
            cp -asf "$RUN_DIR_REF/$case_name/." "$comparison_ref/$case_name/"
            baseline="$SCRIPT_DIR/baselines/$baseline_set/$case_name"
            if [ -d "$baseline" ]; then
                cp --remove-destination "$baseline/"*.dat "$comparison_ref/$case_name/"
                echo "Using qualified $baseline_set orbit records for $case_name"
            fi
        done
    fi

    # Compare results
    "$SCRIPT_DIR/compare_golden_results.sh" "$comparison_ref" "$RUN_DIR_CUR" "$TEST_CASES"
    comparison_result=$?

    if [ $comparison_result -eq 0 ]; then
        handle_success
    else
        handle_failure $comparison_result
    fi
}


clone() {
    local VERSION="$1"
    local PROJECT_ROOT="$2"
    if [ ! -d "$PROJECT_ROOT" ]; then
        echo "Cloning SIMPLE version $VERSION"
        git clone --filter=blob:none --no-checkout "$CLONE_URL" "$PROJECT_ROOT"
    fi

    cd "$PROJECT_ROOT"
    git fetch --all --quiet
    git checkout "$VERSION" --quiet
}

build() {
    local PROJECT_ROOT="$1"
    echo "Building SIMPLE in $PROJECT_ROOT"
    cd $PROJECT_ROOT

    # Keep historical plotting sources buildable without changing numerical flags.
    if grep -Eq \
        '^[[:space:]]*add_library[[:space:]]*\([[:space:]]*pyplot([[:space:]]|\))' \
        CMakeLists.txt; then
        local PYPLOT_PATCH="$SCRIPT_DIR/reference_patches/pyplot_line_length.patch"
        if git apply --check "$PYPLOT_PATCH" 2>/dev/null; then
            git apply "$PYPLOT_PATCH" || return $?
        elif ! git apply --reverse --check "$PYPLOT_PATCH" 2>/dev/null; then
            echo "Reference build patch does not apply cleanly: $PYPLOT_PATCH"
            return 1
        fi
    fi

    if ! git merge-base --is-ancestor cc5872a855820e6fa2065a5f9aa7e17604e45d77 HEAD; then
        local REFERENCE_PATCH
        for REFERENCE_PATCH in \
            "$SCRIPT_DIR/reference_patches/rejected_step_state.patch" \
            "$SCRIPT_DIR/reference_patches/physical_exit_reporting.patch" \
            "$SCRIPT_DIR/reference_patches/canonical_map_resolution.patch"; do
            if git apply --check "$REFERENCE_PATCH"; then
                git apply "$REFERENCE_PATCH"
            elif ! git apply --reverse --check "$REFERENCE_PATCH"; then
                echo "Reference patch does not apply cleanly: $REFERENCE_PATCH"
                return 1
            fi
        done
    fi

    # Compare against the reference with the same physical constants.
    if grep -q 'c=2.9979d10' src/util.F90 2>/dev/null; then
        sed -i -e 's/pi=3.14159265358979d0/pi=3.141592653589793d0/' \
            -e 's/twopi=6.28318530717958d0/twopi=6.283185307179586d0/' \
            -e 's/c=2.9979d10/c=2.99792458d10/' \
            -e 's/e_charge=4.8032d-10/e_charge=4.803204712570263d-10/' \
            -e 's/e_mass=9.1094d-28/e_mass=9.1093837015d-28/' \
            -e 's/p_mass=1.6726d-24/p_mass=1.67262192369d-24/' \
            -e 's/ev=1.6022d-12/ev=1.602176634d-12/' src/util.F90
    fi
    if grep -q 'pmass = 1.6726d-24' src/collis_alphas.f90 2>/dev/null; then
        sed -i -e 's/pi = 3.14159265358979d0/pi = 3.141592653589793d0/' \
            -e 's/pmass = 1.6726d-24/pmass = 1.67262192369d-24/' \
            -e 's/emass = 9.1094d-28/emass = 9.1093837015d-28/' \
            -e 's/e_cgs = 4.8032d-10/e_cgs = 4.803204712570263d-10/' \
            -e 's/ev_cgs = 1.6022d-12/ev_cgs = 1.602176634d-12/' src/collis_alphas.f90
    fi

    # For older versions, check if libneo is needed as a sibling directory
    if [ -f "SRC/CMakeLists.txt" ] && grep -q "../libneo" "SRC/CMakeLists.txt" 2>/dev/null; then
        echo "Old project structure detected, setting up libneo..."
        setup_libneo "$PROJECT_ROOT"
    fi

    # Check if CMakeLists.txt has fortplot dependency and adjust accordingly
    local CMAKE_OPTS="-DCMAKE_BUILD_TYPE=Release -DENABLE_PYTHON_INTERFACE=OFF -DSIMPLE_TESTING=OFF"

    if grep -q "fortplot" CMakeLists.txt 2>/dev/null; then
        echo "Detected fortplot dependency in CMakeLists.txt"
    fi

    # Enable deterministic floating-point for reproducible golden record tests
    CMAKE_OPTS="$CMAKE_OPTS -DSIMPLE_DETERMINISTIC_FP=ON -DLIBNEO_DETERMINISTIC_FP=ON"
    # Older SIMPLE versions read LIBNEO_REF, current ones ITP_LIBNEO_REF.
    CMAKE_OPTS="$CMAKE_OPTS -DLIBNEO_REF=$GOLDEN_LIBNEO_REF -DITP_LIBNEO_REF=$GOLDEN_LIBNEO_REF"
    CMAKE_OPTS="$CMAKE_OPTS -DCMAKE_EXPORT_COMPILE_COMMANDS=ON"

    cmake -S . -Bbuild -GNinja $CMAKE_OPTS > $PROJECT_ROOT/configure.log 2>&1
    if [ $? -ne 0 ]; then
        echo "CMake configuration failed. Check $PROJECT_ROOT/configure.log"
        tail -n 200 "$PROJECT_ROOT/configure.log" 2>/dev/null || true
        return 1
    fi

    local BUILD_PARALLEL="${CMAKE_BUILD_PARALLEL_LEVEL:-$(nproc)}"
    cmake --build build --config Release --parallel "$BUILD_PARALLEL" > $PROJECT_ROOT/build.log 2>&1
    if [ $? -ne 0 ]; then
        echo "Build failed. Check $PROJECT_ROOT/build.log"
        tail -n 200 "$PROJECT_ROOT/build.log" 2>/dev/null || true
        return 1
    fi

    python3 "$SCRIPT_DIR/../python/test_deterministic_dependency_flags.py" \
        "$PROJECT_ROOT/build/compile_commands.json" \
        "$PROJECT_ROOT/build/_deps/libneo-src"
    printf '%s\n' "$GOLDEN_LIBNEO_REF" > "$PROJECT_ROOT/build/.golden-libneo-ref"
}


main "$@"
