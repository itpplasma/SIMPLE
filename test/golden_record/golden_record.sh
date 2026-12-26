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
GOLDEN_LIBNEO_REF=${GOLDEN_LIBNEO_REF:-$(cd "$SCRIPT_DIR/../.." && cmake -DDEPENDENCY=libneo_golden -P cmake/read_dependency_version.cmake 2>&1)}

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

    # Versions before ion_mass took n_d in proton masses. The reference then runs with
    # the mass that n_d = 4 stands for now, so the outputs still have to be the same.
    if ! grep -q "function ion_mass" "$PROJECT_ROOT_REF/src/util.F90"; then
        find "$PROJECT_ROOT_REF/test/golden_record" -name simple.in -exec sed -i \
            -e '/^ *n_d *=/d' -e 's/^ *&config.*/&\nn_d = 3.97259969009d0/' {} +
    fi

    # Use the new scripts to run tests and compare
    "$SCRIPT_DIR/run_golden_tests.sh" "$PROJECT_ROOT_REF" "$RUN_DIR_REF" "$TEST_DATA_DIR" "$SINGLE_CASE" || handle_failure $?
    "$SCRIPT_DIR/run_golden_tests.sh" "$PROJECT_ROOT_CUR" "$RUN_DIR_CUR" "$TEST_DATA_DIR" "$SINGLE_CASE" \
        "$CURRENT_BUILD_DIR" || handle_failure $?

    # Kernels from another FortSym revision round differently, which moves the orbits.
    # Against such a reference only the lost markers and their loss times are compared.
    local moved=0 revision='1,/Generator revision/ s/.*Generator revision: //p'
    local kernels=src/generated/orbit_systems_kernels.inc
    if [ "$(sed -n "$revision" "$PROJECT_ROOT_CUR/$kernels")" != \
         "$(sed -n "$revision" "$PROJECT_ROOT_REF/$kernels")" ]; then
        moved=1
    fi

    # Compare results
    GOLDEN_RECORD_ORBITS_MOVED=$moved \
        "$SCRIPT_DIR/compare_golden_results.sh" "$RUN_DIR_REF" "$RUN_DIR_CUR" "$TEST_CASES"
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

    local CMAKE_OPTS="-DCMAKE_BUILD_TYPE=Release -DENABLE_PYTHON_INTERFACE=OFF -DSIMPLE_TESTING=OFF"

    # Enable deterministic floating-point for reproducible golden record tests
    CMAKE_OPTS="$CMAKE_OPTS -DSIMPLE_DETERMINISTIC_FP=ON -DLIBNEO_DETERMINISTIC_FP=ON"
    CMAKE_OPTS="$CMAKE_OPTS -DITP_LIBNEO_REF=$GOLDEN_LIBNEO_REF"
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
