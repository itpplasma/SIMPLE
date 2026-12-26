# Enforce no procedure-pointer trampolines in test executables. A pointer to an
# internal procedure builds a stack trampoline that faults on a non-executable
# stack; keep procedure-pointer targets (e.g. test magfie backends) as module
# procedures. Inherited by the field_can/magfie/orbit subdirectories below.
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    add_compile_options(
        $<$<COMPILE_LANGUAGE:Fortran>:-Wtrampolines>
        $<$<COMPILE_LANGUAGE:Fortran>:-Werror=trampolines>
    )
endif()

# Quasi-Newton implicit steppers, kept only as an independent root solver for
# the tests that compare against the Newton steppers of simple.x.
add_library(simple_quasi_implicit STATIC orbit_quasi_implicit.f90)
target_link_libraries(simple_quasi_implicit PUBLIC simple)

##################################################
# DOWNLOAD TEST DATA
##################################################
if(SIMPLE_ENABLE_CGAL AND ENABLE_OPENMP)
    add_executable(test_cgal_openmp_link.x test_cgal_openmp_link.f90)
    target_link_libraries(test_cgal_openmp_link.x simple)
    add_test(NAME test_cgal_openmp_link COMMAND test_cgal_openmp_link.x)
    set_tests_properties(test_cgal_openmp_link PROPERTIES
        ENVIRONMENT "OMP_TARGET_OFFLOAD=DISABLED")
endif()

# Download VMEC test file to unified test_data directory (shared with Python tests)
set(TEST_DATA_DIR "${CMAKE_SOURCE_DIR}/test/test_data")
set(WOUT_FILE "${TEST_DATA_DIR}/wout.nc")
include(TestData)
set(WOUT_URL "${SIMPLE_SIMSOPT_TEST_FILES}/wout_LandremanPaul2021_QA_reactorScale_lowres_reference.nc")
set(WOUT_QH_FILE "${TEST_DATA_DIR}/wout_qh.nc")
set(WOUT_QH_URL "${SIMPLE_SIMSOPT_TEST_FILES}/wout_LandremanPaul2021_QH_reactorScale_lowres_reference.nc")

if(SIMPLE_ENABLE_VMECPP AND VMECPP_TEST_DATA_DIR)
    add_executable(test_vmecpp_field_parity.x test_vmecpp_field_parity.f90)
    target_link_libraries(test_vmecpp_field_parity.x simple)
    add_test(NAME test_vmecpp_field_parity
        COMMAND test_vmecpp_field_parity.x
            ${VMECPP_TEST_DATA_DIR}/cth_like_fixed_bdy.json)
    set_tests_properties(test_vmecpp_field_parity PROPERTIES
        LABELS "integration;vmecpp")
endif()

simple_fetch_test_data("${WOUT_URL}" "${WOUT_FILE}"
    333ab8cef64c4b4f406e76209266fc3bf4d7976e9c28c162983c2120e112e771)
simple_fetch_test_data("${WOUT_QH_URL}" "${WOUT_QH_FILE}"
    249c397d67357949b2ab4690145224736d8388f5332f23c67c9cb0bf2aa9931e)
set(WOUT_ITER_FILE "${TEST_DATA_DIR}/wout_iter_model.nc")
simple_fetch_test_data("${SIMPLE_SIMSOPT_TEST_FILES}/wout_ITERModel_reference.nc"
    "${WOUT_ITER_FILE}" e6695c3da8fa823838d6b2bb493b2e2a048fc918169a74e2fa092463235f1ddb)

# Create symlink in test binary directory for backward compatibility
file(CREATE_LINK "${WOUT_FILE}" "${CMAKE_CURRENT_BINARY_DIR}/wout.nc" SYMBOLIC)
file(CREATE_LINK "${WOUT_QH_FILE}" "${CMAKE_CURRENT_BINARY_DIR}/wout_qh.nc" SYMBOLIC)

# Keep all Python-backed tests on the same environment.  A worktree venv is
# populated by uv and may contain dependencies unavailable to the system
# interpreter selected by FindPython3.
if(EXISTS "${CMAKE_SOURCE_DIR}/.venv/bin/python")
    set(Python3_EXECUTABLE "${CMAKE_SOURCE_DIR}/.venv/bin/python" CACHE FILEPATH
        "Python interpreter used by SIMPLE tests" FORCE)
endif()
find_package(Python3 REQUIRED COMPONENTS Interpreter)

if(SIMPLE_ENABLE_VMECPP AND VMECPP_TEST_DATA_DIR)
    add_test(NAME test_vmecpp_orbit_parity
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_SOURCE_DIR}/test/python/test_vmecpp_direct_parity.py
            $<TARGET_FILE:simple.x>
            ${VMECPP_TEST_DATA_DIR}/wout_cth_like_fixed_bdy.nc
            ${VMECPP_TEST_DATA_DIR}/cth_like_fixed_bdy.json)
    set_tests_properties(test_vmecpp_orbit_parity PROPERTIES
        LABELS "integration;vmecpp" ENVIRONMENT "OMP_NUM_THREADS=1")
endif()

if(TARGET fortplot::fortplot)
    add_executable(test_diag_albert.x test_diag_albert.f90)
    target_link_libraries(test_diag_albert.x PRIVATE simple)
    add_test(NAME test_diag_albert
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/../python/test_diag_albert.py
            $<TARGET_FILE:test_diag_albert.x>)
    set_tests_properties(test_diag_albert PROPERTIES
        LABELS "unit;integration" TIMEOUT 120)
endif()

# Reporting helpers have no dependency on the optional pysimple backend.
if(SIMPLE_ENABLE_PYTHON_TOOLS)
    add_test(NAME test_verification_report
        COMMAND ${Python3_EXECUTABLE} -m pytest
            ${CMAKE_SOURCE_DIR}/test/python/test_verification_report.py -q)
    set_tests_properties(test_verification_report PROPERTIES
        LABELS "unit;python" TIMEOUT 30)

    add_test(NAME test_marker_weight_input
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_marker_weight_input.py
            $<TARGET_FILE:simple.x> ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_marker_weight_input PROPERTIES
        LABELS "integration;python" TIMEOUT 300)
endif()

if(SIMPLE_ENABLE_PYTHON_TOOLS)
    add_test(NAME test_rk4_coordinates
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_rk4_coordinates.py
            $<TARGET_FILE:simple.x> ${WOUT_FILE})
    set_tests_properties(test_rk4_coordinates PROPERTIES
        LABELS "integration;python" TIMEOUT 300)
endif()

# netCDF-4 wout as written by netCDF4-python (e.g. VMEC++ HDF5 converters).
if(SIMPLE_ENABLE_PYTHON_TOOLS)
    add_executable(test_vmec_netcdf4.x test_vmec_netcdf4.f90)
    target_link_libraries(test_vmec_netcdf4.x simple)
    add_test(NAME write_wout_netcdf4
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/write_wout_netcdf4.py
            ${WOUT_FILE} ${CMAKE_CURRENT_BINARY_DIR}/wout_netcdf4.nc)
    set_tests_properties(write_wout_netcdf4 PROPERTIES
        FIXTURES_SETUP wout_netcdf4 LABELS "unit;python" TIMEOUT 60)
    add_test(NAME test_vmec_netcdf4
        COMMAND test_vmec_netcdf4.x ${WOUT_FILE} ${CMAKE_CURRENT_BINARY_DIR}/wout_netcdf4.nc)
    set_tests_properties(test_vmec_netcdf4 PROPERTIES
        FIXTURES_REQUIRED wout_netcdf4 LABELS "unit" TIMEOUT 60)
endif()

add_test(
    NAME test_openmp_optional
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/../python/test_openmp_optional.py
        ${CMAKE_SOURCE_DIR}
)
set_tests_properties(test_openmp_optional PROPERTIES LABELS "unit;regression")

set(BOOZER_CHARTMAP_PYTHON "${Python3_EXECUTABLE}")
if(EXISTS "${CMAKE_SOURCE_DIR}/.venv/bin/python")
    set(BOOZER_CHARTMAP_PYTHON "${CMAKE_SOURCE_DIR}/.venv/bin/python")
endif()

set(SIMPLE_HAVE_GVEC OFF)
execute_process(
    COMMAND ${BOOZER_CHARTMAP_PYTHON} -c "import importlib.util, sys; sys.exit(0 if importlib.util.find_spec('gvec') else 1)"
    RESULT_VARIABLE GVEC_IMPORT_RESULT
)
if(GVEC_IMPORT_RESULT EQUAL 0)
    set(SIMPLE_HAVE_GVEC ON)
else()
    message(STATUS "gvec Python package not found; skipping GVEC chartmap QA test")
endif()

# Fixture of test_qa_paired_losses, fetched by `make qa-paired-losses-fetch`.
if(DEFINED ENV{SIMPLE_QA_PAIRED_LOSSES_DATA})
    set(SIMPLE_QA_PAIRED_LOSSES_DATA "$ENV{SIMPLE_QA_PAIRED_LOSSES_DATA}")
else()
    set(SIMPLE_QA_PAIRED_LOSSES_DATA "$ENV{HOME}/data/SIMPLE/qa_paired_losses")
endif()

set(SIMPLE_HAVE_BOOZ_XFORM OFF)
execute_process(
    COMMAND ${BOOZER_CHARTMAP_PYTHON} -c "import importlib.util, sys; sys.exit(0 if importlib.util.find_spec('booz_xform') else 1)"
    RESULT_VARIABLE BOOZ_XFORM_IMPORT_RESULT
)
if(BOOZ_XFORM_IMPORT_RESULT EQUAL 0)
    set(SIMPLE_HAVE_BOOZ_XFORM ON)
else()
    message(STATUS "booz_xform Python package not found; skipping booz_xform chartmap test")
endif()

# Generate chartmap file from VMEC for testing chartmap coordinate detection
# Uses libneo's vmec_to_chartmap tool built as part of dependencies
set(CHARTMAP_FILE "${CMAKE_CURRENT_BINARY_DIR}/wout.chartmap.nc")

add_custom_command(
    OUTPUT ${CHARTMAP_FILE}
    COMMAND $<TARGET_FILE:vmec_to_chartmap.x> ${WOUT_FILE} ${CHARTMAP_FILE} 17 33 33
    DEPENDS ${WOUT_FILE} vmec_to_chartmap.x
    COMMENT "Generating chartmap test file from VMEC"
    VERBATIM
)
add_custom_target(chartmap_test_data DEPENDS ${CHARTMAP_FILE})

# map2disc-based chartmap generation (via libneo Python API)
set(SIMPLE_HAVE_MAP2DISC OFF)
if(SIMPLE_ENABLE_PYTHON_TOOLS)
    execute_process(
        COMMAND ${Python3_EXECUTABLE} -c "import importlib.util, sys; sys.exit(0 if importlib.util.find_spec('map2disc') else 1)"
        RESULT_VARIABLE MAP2DISC_IMPORT_RESULT
    )
    if(MAP2DISC_IMPORT_RESULT EQUAL 0)
        set(SIMPLE_HAVE_MAP2DISC ON)
    else()
        message(STATUS "map2disc Python package not found; skipping map2disc-based chartmap tests")
    endif()
endif()

if(SIMPLE_ENABLE_PYTHON_TOOLS AND SIMPLE_HAVE_MAP2DISC)
    set(CHARTMAP_MAP2DISC_FILE "${CMAKE_CURRENT_BINARY_DIR}/wout.chartmap.map2disc.nc")
    set(CHARTMAP_NCSX_MAP2DISC_FILE "${CMAKE_CURRENT_BINARY_DIR}/wout_ncsx.chartmap.map2disc.nc")
    set(CHARTMAP_NCSX_MAP2DISC_WALL_FILE "${CMAKE_CURRENT_BINARY_DIR}/wout_ncsx.chartmap.map2disc.wall0p1m.nc")

    set(LIBNEO_PYTHON_DIR "" CACHE PATH "Path to libneo/python directory containing the libneo Python package")
    if(LIBNEO_PYTHON_DIR STREQUAL "")
        if(DEFINED libneo_SOURCE_DIR AND EXISTS "${libneo_SOURCE_DIR}/python/libneo/chartmap.py")
            set(LIBNEO_PYTHON_DIR "${libneo_SOURCE_DIR}/python")
        elseif(DEFINED LIBNEO_SOURCE_DIR AND EXISTS "${LIBNEO_SOURCE_DIR}/python/libneo/chartmap.py")
            set(LIBNEO_PYTHON_DIR "${LIBNEO_SOURCE_DIR}/python")
        endif()

        if(NOT LIBNEO_PYTHON_DIR STREQUAL "")
            set(LIBNEO_PYTHON_DIR "${LIBNEO_PYTHON_DIR}" CACHE PATH
                "Path to libneo/python directory containing the libneo Python package" FORCE)
        endif()
    endif()

    if(LIBNEO_PYTHON_DIR STREQUAL "")
        message(FATAL_ERROR
            "LIBNEO_PYTHON_DIR is empty but map2disc-based chartmap tests are enabled. "
            "Set -DLIBNEO_PYTHON_DIR=/path/to/libneo/python or disable via -DSIMPLE_ENABLE_PYTHON_TOOLS=OFF.")
    endif()

    if(NOT EXISTS "${LIBNEO_PYTHON_DIR}/libneo/chartmap.py")
        message(FATAL_ERROR
            "libneo Python chartmap API not found at '${LIBNEO_PYTHON_DIR}/libneo/chartmap.py'. "
            "Set -DLIBNEO_PYTHON_DIR=/path/to/libneo/python or disable via -DSIMPLE_ENABLE_PYTHON_TOOLS=OFF.")
    endif()

    # libneo's Python package imports compiled extensions (e.g. _efit_to_boozer).
    # When building libneo as a subproject, those extensions are written to the
    # libneo binary directory.
    if(DEFINED libneo_BINARY_DIR)
        set(LIBNEO_PYTHON_BINARY_DIR "${libneo_BINARY_DIR}")
    else()
        set(LIBNEO_PYTHON_BINARY_DIR "${CMAKE_BINARY_DIR}/libneo")
    endif()

    add_test(NAME generate_chartmap_map2disc
        COMMAND ${CMAKE_COMMAND} -E env
            PYTHONPATH=${LIBNEO_PYTHON_DIR}:${LIBNEO_PYTHON_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/generate_chartmap_map2disc.py
            --libneo-python ${LIBNEO_PYTHON_DIR}
            --wout ${CMAKE_CURRENT_BINARY_DIR}/wout.nc
            --out ${CHARTMAP_MAP2DISC_FILE}
            --nrho 17 --ntheta 33 --nzeta 33
            --s-boundary 1.0
            --boundary-offset 0.0
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(generate_chartmap_map2disc PROPERTIES
        LABELS "integration;python"
        TIMEOUT 600
        FIXTURES_SETUP chartmap_map2disc)

    add_test(NAME generate_chartmap_ncsx_map2disc
        COMMAND ${CMAKE_COMMAND} -E env
            PYTHONPATH=${LIBNEO_PYTHON_DIR}:${LIBNEO_PYTHON_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/generate_chartmap_map2disc.py
            --libneo-python ${LIBNEO_PYTHON_DIR}
            --wout ${CMAKE_CURRENT_BINARY_DIR}/wout_ncsx.nc
            --out ${CHARTMAP_NCSX_MAP2DISC_FILE}
            --nrho 17 --ntheta 33 --nzeta 33
            --s-boundary 1.0
            --boundary-offset 0.0
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(generate_chartmap_ncsx_map2disc PROPERTIES
        LABELS "integration;python"
        RESOURCE_GROUPS "mem_gb:1"
        TIMEOUT 600
        FIXTURES_SETUP chartmap_ncsx_map2disc)

    add_test(NAME generate_chartmap_ncsx_map2disc_wall
        COMMAND ${CMAKE_COMMAND} -E env
            PYTHONPATH=${LIBNEO_PYTHON_DIR}:${LIBNEO_PYTHON_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/generate_chartmap_map2disc.py
            --libneo-python ${LIBNEO_PYTHON_DIR}
            --wout ${CMAKE_CURRENT_BINARY_DIR}/wout_ncsx.nc
            --out ${CHARTMAP_NCSX_MAP2DISC_WALL_FILE}
            --nrho 17 --ntheta 33 --nzeta 33
            --s-boundary 1.0
            --boundary-offset 0.1
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(generate_chartmap_ncsx_map2disc_wall PROPERTIES
        LABELS "integration;python"
        RESOURCE_GROUPS "mem_gb:1"
        TIMEOUT 600
        FIXTURES_SETUP chartmap_ncsx_map2disc_wall)

    if(SIMPLE_ENABLE_CGAL)
        add_test(NAME test_collisional_stl_wall
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/test_collisional_stl_wall.py
                $<TARGET_FILE:simple.x>
                ${CHARTMAP_NCSX_MAP2DISC_WALL_FILE}
                ${CMAKE_CURRENT_BINARY_DIR}/coils.simple
                ${CMAKE_CURRENT_BINARY_DIR}/wout_ncsx.nc
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(test_collisional_stl_wall PROPERTIES
            LABELS "integration;python;wall;slow"
            RESOURCE_GROUPS "mem_gb:1"
            TIMEOUT 1200
            PROCESSORS 4
            FIXTURES_REQUIRED chartmap_ncsx_map2disc_wall)
        if(UNIX)
            add_executable(test_collisional_stl_wall_fast.x
                test_collisional_stl_wall_fast.f90)
            target_link_libraries(test_collisional_stl_wall_fast.x PRIVATE simple)
            add_test(NAME test_collisional_stl_wall_fast
                COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/test_collisional_stl_wall_fast.py
                    $<TARGET_FILE:test_collisional_stl_wall_fast.x>
                    ${CHARTMAP_NCSX_MAP2DISC_WALL_FILE}
                    ${CMAKE_CURRENT_BINARY_DIR}/coils.simple
                    ${CMAKE_CURRENT_BINARY_DIR}/wout_ncsx.nc
                WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
            set_tests_properties(test_collisional_stl_wall_fast PROPERTIES
                LABELS "integration;python;wall"
                RESOURCE_GROUPS "mem_gb:2"
                TIMEOUT 90
                PROCESSORS 4
                FIXTURES_REQUIRED chartmap_ncsx_map2disc_wall)
        endif()
    endif()

    add_test(NAME test_chartmap_ncsx_map2disc_wall_offset
        COMMAND ${CMAKE_COMMAND} -E env
            PYTHONPATH=${LIBNEO_PYTHON_DIR}:${LIBNEO_PYTHON_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/plot_chartmap_wall_offset_check.py
            --wout ${CMAKE_CURRENT_BINARY_DIR}/wout_ncsx.nc
            --chartmap ${CHARTMAP_NCSX_MAP2DISC_WALL_FILE}
            --out ${CMAKE_CURRENT_BINARY_DIR}/chartmap_wall_offset_check.png
            --offset 0.1
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_chartmap_ncsx_map2disc_wall_offset PROPERTIES
        LABELS "integration;plot;python"
        RESOURCE_GROUPS "mem_gb:1"
        TIMEOUT 180
        FIXTURES_REQUIRED chartmap_ncsx_map2disc_wall)
endif()

# Download NCSX test data for field equivalence tests (coils + wout)
set(WOUT_NCSX_FILE "${TEST_DATA_DIR}/wout_ncsx.nc")
set(WOUT_NCSX_URL "${SIMPLE_SIMSOPT_TEST_FILES}/wout_c09r00_fixedBoundary_0.5T_vacuum_ns201.nc")
set(COILS_STELLOPT_FILE "${TEST_DATA_DIR}/coils.c09r00")
set(COILS_STELLOPT_URL "https://princetonuniversity.github.io/STELLOPT/examples/coils.c09r00")

simple_fetch_test_data("${WOUT_NCSX_URL}" "${WOUT_NCSX_FILE}"
    36926d748099bc7abc138d82bdd4b447d2579f08f50189f27d441cf96c1b51e0)
simple_fetch_test_data("${COILS_STELLOPT_URL}" "${COILS_STELLOPT_FILE}"
    3c429da06f4c062887a497a16e2d2bd10f0ecb0b8858c252698631f3853da428)

# Generate chartmap from NCSX VMEC and convert coils for field equivalence test
set(CHARTMAP_NCSX_FILE "${CMAKE_CURRENT_BINARY_DIR}/wout_ncsx.chartmap.nc")
set(COILS_SIMPLE_FILE "${CMAKE_CURRENT_BINARY_DIR}/coils.simple")

add_custom_command(
    OUTPUT ${CHARTMAP_NCSX_FILE}
    COMMAND $<TARGET_FILE:vmec_to_chartmap.x> ${WOUT_NCSX_FILE} ${CHARTMAP_NCSX_FILE} 17 33 33
    DEPENDS ${WOUT_NCSX_FILE} vmec_to_chartmap.x
    COMMENT "Generating NCSX chartmap test file from VMEC"
    VERBATIM
)

# Convert STELLOPT coils format to SIMPLE format using Python
if(SIMPLE_ENABLE_PYTHON_TOOLS)
    add_custom_command(
        OUTPUT ${COILS_SIMPLE_FILE}
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/convert_coils_stellopt_to_simple.py
            ${COILS_STELLOPT_FILE} ${COILS_SIMPLE_FILE}
        DEPENDS ${COILS_STELLOPT_FILE}
            ${CMAKE_CURRENT_SOURCE_DIR}/convert_coils_stellopt_to_simple.py
        COMMENT "Converting STELLOPT coils to SIMPLE format"
        VERBATIM
    )
else()
    add_executable(convert_coils_stellopt_to_simple.x
        ${CMAKE_CURRENT_SOURCE_DIR}/convert_coils_stellopt_to_simple.f90)
    add_custom_command(
        OUTPUT ${COILS_SIMPLE_FILE}
        COMMAND $<TARGET_FILE:convert_coils_stellopt_to_simple.x>
            ${COILS_STELLOPT_FILE} ${COILS_SIMPLE_FILE}
        DEPENDS convert_coils_stellopt_to_simple.x ${COILS_STELLOPT_FILE}
        COMMENT "Converting STELLOPT coils to SIMPLE format (Fortran)"
        VERBATIM
    )
endif()

add_custom_target(ncsx_test_data DEPENDS ${CHARTMAP_NCSX_FILE} ${COILS_SIMPLE_FILE})

# Symlinks for NCSX test data
file(CREATE_LINK "${WOUT_NCSX_FILE}" "${CMAKE_CURRENT_BINARY_DIR}/wout_ncsx.nc" SYMBOLIC)

##################################################
# INTERNAL UNIT TEST STUFF
##################################################
add_library(testing_utils ${CMAKE_CURRENT_SOURCE_DIR}/utility.f90 ${CMAKE_CURRENT_SOURCE_DIR}/results.f90)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    target_compile_options(testing_utils PRIVATE $<$<COMPILE_LANGUAGE:Fortran>:-Mpreprocess>)
else()
    target_compile_options(testing_utils PRIVATE $<$<COMPILE_LANGUAGE:Fortran>:-cpp>)
endif()

# Link coverage flags to testing utilities when coverage is enabled
if (ENABLE_COVERAGE AND CMAKE_BUILD_TYPE MATCHES "Debug|Profile")
    target_link_libraries(testing_utils PUBLIC coverage_flags)
endif()

##################################################
# TEST EXECUTABLES
##################################################
if (ENABLE_OPENMP)
    add_executable(test_canflux_threads.x test_canflux_threads.f90)
    target_link_libraries(test_canflux_threads.x simple)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/canflux_threads)
    file(CREATE_LINK ${WOUT_FILE}
        ${CMAKE_CURRENT_BINARY_DIR}/canflux_threads/wout.nc SYMBOLIC)
    add_test(NAME test_canflux_threads COMMAND test_canflux_threads.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/canflux_threads)
    set_tests_properties(test_canflux_threads PROPERTIES
        LABELS "integration;canflux_threads" PROCESSORS 4 TIMEOUT 120
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1")

    add_executable(test_canflux_axis_continuation.x
        test_canflux_axis_continuation.f90)
    target_link_libraries(test_canflux_axis_continuation.x simple)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/canflux_axis)
    file(CREATE_LINK ${WOUT_FILE}
        ${CMAKE_CURRENT_BINARY_DIR}/canflux_axis/wout.nc SYMBOLIC)
    add_test(NAME test_canflux_axis_continuation
        COMMAND test_canflux_axis_continuation.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/canflux_axis)
    set_tests_properties(test_canflux_axis_continuation PROPERTIES
        LABELS "unit" TIMEOUT 120)

    add_executable (test_sympl_tok.x test_sympl.f90)
    target_link_libraries(test_sympl_tok.x simple)
    add_test(NAME test_sympl_tokamak
        COMMAND test_sympl_tok.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_sympl_tokamak PROPERTIES
        LABELS "integration")

    add_executable (test_sympl.x test_sympl_stell.f90)
    target_link_libraries(test_sympl.x simple_quasi_implicit)
    # Stellarator symplectic + quasi-symplectic integrator driver. The quasi
    # branch is the only code path that exercises the root solver behind the
    # quasi steps (fortnum multiroot_hybrids on this branch, MINPACK hybrd1 on
    # main); registering it gives that path real golden coverage.
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/sympl_stell)
    file(CREATE_LINK ${WOUT_FILE}
        ${CMAKE_CURRENT_BINARY_DIR}/sympl_stell/wout.nc SYMBOLIC)
    add_test(NAME test_sympl_stell
        COMMAND test_sympl.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/sympl_stell)
    set_tests_properties(test_sympl_stell PROPERTIES
        LABELS "integration"
        TIMEOUT 120)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/sympl_stell_full)
    file(CREATE_LINK ${WOUT_FILE}
        ${CMAKE_CURRENT_BINARY_DIR}/sympl_stell_full/wout.nc SYMBOLIC)
    add_test(NAME test_sympl_stell_full COMMAND test_sympl.x --full
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/sympl_stell_full)
    set_tests_properties(test_sympl_stell_full PROPERTIES
        LABELS "integration;slow" TIMEOUT 120
        PROCESSORS 1 ENVIRONMENT "OMP_NUM_THREADS=1")
    add_executable (test_quasi_gauss_threads.x test_quasi_gauss_threads.f90)
    target_link_libraries(test_quasi_gauss_threads.x simple_quasi_implicit)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/quasi_gauss_threads)
    file(CREATE_LINK ${WOUT_FILE}
        ${CMAKE_CURRENT_BINARY_DIR}/quasi_gauss_threads/wout.nc SYMBOLIC)
    add_test(NAME test_quasi_gauss_threads COMMAND test_quasi_gauss_threads.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/quasi_gauss_threads)
    set_tests_properties(test_quasi_gauss_threads PROPERTIES
        LABELS "integration" TIMEOUT 120 PROCESSORS 4
        ENVIRONMENT "OMP_DYNAMIC=FALSE")
    add_executable (test_orbit_simd.x test_orbit_simd.f90)
    target_link_libraries(test_orbit_simd.x simple)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/orbit_simd)
    file(CREATE_LINK ${WOUT_FILE}
        ${CMAKE_CURRENT_BINARY_DIR}/orbit_simd/wout.nc SYMBOLIC)
    foreach(COORDINATES IN ITEMS flux Boozer Meiss Albert)
        add_test(NAME test_orbit_simd_${COORDINATES}
            COMMAND test_orbit_simd.x ${COORDINATES}
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/orbit_simd)
        set_tests_properties(test_orbit_simd_${COORDINATES} PROPERTIES
            LABELS "integration" TIMEOUT 120 PROCESSORS 3
            ENVIRONMENT "OMP_DYNAMIC=FALSE")
    endforeach()
    add_executable (test_separation_step_limit.x test_separation_step_limit.f90)
    target_link_libraries(test_separation_step_limit.x simple)
    add_test(NAME test_separation_step_limit COMMAND test_separation_step_limit.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/orbit_simd)
    set_tests_properties(test_separation_step_limit PROPERTIES
        LABELS "integration" TIMEOUT 120)
    # Field-evaluation cost ratio between mode_secders=0 and mode_secders=2.
    # Built but deliberately not registered with ctest: it is a timing
    # measurement, so its result is hardware-dependent and must not gate CI.
    # Run manually from the project root: ./build/test/tests/bench_secders_cost.x
    add_executable (bench_secders_cost.x bench_secders_cost.f90)
    target_link_libraries(bench_secders_cost.x simple)

    add_executable (test_field_eval_counters.x test_field_eval_counters.f90)
    target_link_libraries(test_field_eval_counters.x simple)
    add_test(NAME test_field_eval_counters
        COMMAND test_field_eval_counters.x
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})
    set_tests_properties(test_field_eval_counters PROPERTIES
        LABELS "unit"
        RUN_SERIAL TRUE
        TIMEOUT 300)

    add_executable (test_newton_iterations.x test_newton_iterations.f90)
    target_link_libraries(test_newton_iterations.x simple)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/newton_iterations)
    file(CREATE_LINK ${WOUT_FILE}
        ${CMAKE_CURRENT_BINARY_DIR}/newton_iterations/wout.nc SYMBOLIC)
    add_test(NAME test_newton_iterations COMMAND test_newton_iterations.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/newton_iterations)
    set_tests_properties(test_newton_iterations PROPERTIES
        LABELS "integration"
        TIMEOUT 120)

    add_executable (test_sympl_testfield.x test_sympl_testfield.f90)
    target_link_libraries(test_sympl_testfield.x simple)
    add_test(NAME test_sympl_testfield
        COMMAND test_sympl_testfield.x "${WOUT_FILE}"
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

    add_executable(test_orbit_frequencies.x test_orbit_frequencies.f90)
    target_link_libraries(test_orbit_frequencies.x simple)
    add_test(NAME test_orbit_frequencies
        COMMAND test_orbit_frequencies.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_orbit_frequencies PROPERTIES TIMEOUT 120 LABELS "physics")

    # Axis-crossing regression (issue #370): near-axis trapped orbits must
    # never be lost at the axis and must conserve energy across crossings.
    add_executable(test_axis_crossing.x test_axis_crossing.f90)
    target_link_libraries(test_axis_crossing.x simple)
    add_test(NAME test_axis_crossing
        COMMAND test_axis_crossing.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_axis_crossing PROPERTIES
        LABELS "integration"
        TIMEOUT 120)

    add_executable(test_axis_crossing_midpoint.x test_axis_crossing_midpoint.f90)
    target_link_libraries(test_axis_crossing_midpoint.x simple)
    add_test(NAME test_axis_crossing_midpoint
        COMMAND test_axis_crossing_midpoint.x single
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    add_test(NAME test_axis_crossing_midpoint_multivolume
        COMMAND test_axis_crossing_midpoint.x multivolume
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_axis_crossing_midpoint
        test_axis_crossing_midpoint_multivolume PROPERTIES
        LABELS "integration"
        TIMEOUT 120)

    add_executable(test_axis_crossing_gauss.x test_axis_crossing_gauss.f90)
    target_link_libraries(test_axis_crossing_gauss.x simple)
    foreach(scheme gauss1 gauss2 gauss3 gauss4 lobatto3)
        add_test(NAME test_axis_crossing_${scheme}
            COMMAND test_axis_crossing_gauss.x ${scheme}
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(test_axis_crossing_${scheme} PROPERTIES
            LABELS "integration"
            TIMEOUT 120)
    endforeach()

    add_executable(test_axis_regular_rhs.x test_axis_regular_rhs.f90)
    target_link_libraries(test_axis_regular_rhs.x simple)
    add_test(NAME test_axis_regular_rhs
        COMMAND test_axis_regular_rhs.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_axis_regular_rhs PROPERTIES
        LABELS "integration"
        TIMEOUT 120)

    # Full-orbit (FO) Boris pusher: energy bound, near-axis crossing, no spurious
    # loss, on the reactor-scale Boozer field (wout.nc symlinked above).
    add_executable(test_fo_boris.x test_fo_boris.f90)
    target_link_libraries(test_fo_boris.x simple)
    add_test(NAME test_fo_boris
        COMMAND test_fo_boris.x
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_fo_boris PROPERTIES
        LABELS "integration"
        TIMEOUT 120)
endif()

# Explicit high-order integmodes on the 4D canonical chart: energy drift must
# respond to the tolerance, and the four adaptive methods must agree. Uses the
# analytic test field, so it needs no VMEC file.
add_executable(test_explicit_integmodes.x test_explicit_integmodes.f90)
target_link_libraries(test_explicit_integmodes.x simple)
add_test(NAME test_explicit_integmodes COMMAND test_explicit_integmodes.x)
set_tests_properties(test_explicit_integmodes PROPERTIES
    LABELS "unit"
    TIMEOUT 300)

add_executable(test_config_reference.x test_config_reference.f90)
target_link_libraries(test_config_reference.x simple)
add_test(NAME test_config_reference
    COMMAND test_config_reference.x ${CMAKE_SOURCE_DIR}/examples/simple_full.in
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_config_reference PROPERTIES LABELS "unit")

add_test(NAME test_input_reference
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tools/generate_input_reference.py
        --root ${CMAKE_SOURCE_DIR} --libneo-source ${libneo_SOURCE_DIR} --check)
set_tests_properties(test_input_reference PROPERTIES LABELS "unit;python"
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

add_test(NAME test_fpm_pins
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_fpm_pins.py
        ${CMAKE_SOURCE_DIR})
set_tests_properties(test_fpm_pins PROPERTIES LABELS "unit;python" TIMEOUT 30)

add_test(NAME test_input_validation
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tools/test_input_validation.py)
set_tests_properties(test_input_validation PROPERTIES LABELS "unit;python"
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

add_test(NAME test_cluster_dispatch_result
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_cluster_dispatch_result.py)
set_tests_properties(test_cluster_dispatch_result PROPERTIES LABELS "unit;python"
    TIMEOUT 30)

add_executable(test_finite_check.x test_finite_check.f90)
target_link_libraries(test_finite_check.x simple)
add_test(NAME test_finite_check COMMAND test_finite_check.x)
set_tests_properties(test_finite_check PROPERTIES LABELS "unit")

add_executable(test_particle_rng.x test_particle_rng.f90)
target_link_libraries(test_particle_rng.x simple)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/particle_rng)
add_test(NAME test_particle_rng COMMAND test_particle_rng.x)
set_tests_properties(test_particle_rng PROPERTIES
    LABELS "unit;collisions" TIMEOUT 30
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/particle_rng
    ENVIRONMENT "OMP_DYNAMIC=FALSE")

add_test(NAME test_thermal_stop
    COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/test_thermal_stop.py
        $<TARGET_FILE:simple.x> ${WOUT_FILE}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_thermal_stop PROPERTIES
    LABELS "integration;python;collisions" TIMEOUT 900)
add_executable(test_collision_species.x test_collision_species.f90)
target_link_libraries(test_collision_species.x simple)
add_test(NAME test_collision_species COMMAND test_collision_species.x)
set_tests_properties(test_collision_species PROPERTIES
    LABELS "unit;collisions;physics" TIMEOUT 30)
add_executable(test_collision_rates.x test_collision_rates.f90)
target_link_libraries(test_collision_rates.x simple)
add_test(NAME test_collision_rates COMMAND test_collision_rates.x)
set_tests_properties(test_collision_rates PROPERTIES
    LABELS "unit;collisions;physics" TIMEOUT 30)
add_executable(test_collision_coulomb_log.x test_collision_coulomb_log.f90)
target_link_libraries(test_collision_coulomb_log.x simple)
add_test(NAME test_collision_coulomb_log COMMAND test_collision_coulomb_log.x)
set_tests_properties(test_collision_coulomb_log PROPERTIES
    LABELS "unit;collisions;physics" TIMEOUT 30)

add_executable(test_collision_substeps.x test_collision_substeps.f90)
target_link_libraries(test_collision_substeps.x simple)
add_test(NAME test_collision_substeps COMMAND test_collision_substeps.x)
set_tests_properties(test_collision_substeps PROPERTIES
    LABELS "unit;collisions;physics" TIMEOUT 180)

add_executable(test_collision_slowing_down.x test_collision_slowing_down.f90)
target_link_libraries(test_collision_slowing_down.x simple)
add_test(NAME test_collision_slowing_down COMMAND test_collision_slowing_down.x)
set_tests_properties(test_collision_slowing_down PROPERTIES
    LABELS "unit;collisions;physics" TIMEOUT 60)

add_executable(test_collision_euler.x test_collision_euler.f90)
target_link_libraries(test_collision_euler.x simple)
add_test(NAME test_collision_euler COMMAND test_collision_euler.x)
set_tests_properties(test_collision_euler PROPERTIES
    LABELS "unit;collisions;physics" TIMEOUT 60)

add_executable(test_collision_low_speed.x test_collision_low_speed.f90)
target_link_libraries(test_collision_low_speed.x simple)
add_test(NAME test_collision_low_speed COMMAND test_collision_low_speed.x)
set_tests_properties(test_collision_low_speed PROPERTIES
    LABELS "unit;collisions;physics" TIMEOUT 180)

add_executable (test_profiles.x test_profiles.f90)
target_link_libraries(test_profiles.x simple)
add_test(NAME test_profiles COMMAND test_profiles.x)
set_tests_properties(test_profiles PROPERTIES LABELS "unit")

add_executable(test_beam_stopping.x test_beam_stopping.f90)
target_link_libraries(test_beam_stopping.x simple)
add_test(NAME test_beam_stopping COMMAND test_beam_stopping.x)
set_tests_properties(test_beam_stopping PROPERTIES LABELS "unit")

add_executable(test_nbi_source.x test_nbi_source.f90)
target_link_libraries(test_nbi_source.x simple)
add_test(NAME test_nbi_source COMMAND test_nbi_source.x)
set_tests_properties(test_nbi_source PROPERTIES LABELS "unit")
add_test(NAME test_nbi_source_truncated COMMAND test_nbi_source.x truncated)
set_tests_properties(test_nbi_source_truncated PROPERTIES LABELS "unit"
    PASS_REGULAR_EXPRESSION "beam path ends inside the plasma")

add_executable(test_dd_beam_rate.x test_dd_beam_rate.f90)
target_link_libraries(test_dd_beam_rate.x simple)
add_test(NAME test_dd_beam_rate COMMAND test_dd_beam_rate.x)
set_tests_properties(test_dd_beam_rate PROPERTIES LABELS "unit")

add_executable(test_fusion_source.x test_fusion_source.f90)
target_link_libraries(test_fusion_source.x simple)
foreach(case IN ITEMS flat peaked power negative_density zero_source invalid_bounds
        invalid_grid hot_profile nonfinite)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/fusion_${case})
    add_test(NAME test_fusion_${case} COMMAND test_fusion_source.x ${case})
    set_tests_properties(test_fusion_${case} PROPERTIES LABELS "unit"
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/fusion_${case})
endforeach()
set_tests_properties(test_fusion_negative_density PROPERTIES
    PASS_REGULAR_EXPRESSION "fusion source: negative profiles")
set_tests_properties(test_fusion_zero_source PROPERTIES
    PASS_REGULAR_EXPRESSION "fusion source: total birth rate must be finite and positive")
set_tests_properties(test_fusion_invalid_bounds PROPERTIES
    PASS_REGULAR_EXPRESSION "fusion source: require 0 <= s_inner < s_outer <= 1")
set_tests_properties(test_fusion_invalid_grid PROPERTIES
    PASS_REGULAR_EXPRESSION "fusion source: grid dimensions must be in")
set_tests_properties(test_fusion_hot_profile PROPERTIES
    PASS_REGULAR_EXPRESSION "fusion source: ion temperature outside")
set_tests_properties(test_fusion_nonfinite PROPERTIES
    PASS_REGULAR_EXPRESSION "fusion source: nonfinite profiles")

add_executable(test_api_repeated_sampling.x test_api_repeated_sampling.f90)
target_link_libraries(test_api_repeated_sampling.x simple)
add_test(NAME test_api_repeated_sampling
    COMMAND test_api_repeated_sampling.x ${WOUT_FILE})
set_tests_properties(test_api_repeated_sampling PROPERTIES LABELS "integration"
    TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_executable(test_nbi_field_direction_axis.x test_nbi_field_direction_axis.f90)
target_link_libraries(test_nbi_field_direction_axis.x simple)
add_test(NAME test_nbi_field_direction_axis
    COMMAND test_nbi_field_direction_axis.x ${WOUT_FILE})
set_tests_properties(test_nbi_field_direction_axis PROPERTIES LABELS "integration"
    TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})

add_executable(test_nbi_birth_equilibrium.x test_nbi_birth_equilibrium.f90)
target_link_libraries(test_nbi_birth_equilibrium.x simple)
foreach(case IN ITEMS radial tangential)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/nbi_${case})
    add_test(NAME test_nbi_birth_${case}
        COMMAND test_nbi_birth_equilibrium.x ${WOUT_FILE} ${case})
    set_tests_properties(test_nbi_birth_${case} PROPERTIES LABELS "integration"
        TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1"
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/nbi_${case})
endforeach()

# Beam deposition on a rho chartmap equals the deposition in VMEC coordinates
add_executable(test_nbi_birth_chartmap.x test_nbi_birth_chartmap.f90)
target_link_libraries(test_nbi_birth_chartmap.x simple)
add_dependencies(test_nbi_birth_chartmap.x chartmap_test_data)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/nbi_chartmap)
add_test(NAME test_nbi_birth_chartmap
    COMMAND test_nbi_birth_chartmap.x ${WOUT_FILE} ${CHARTMAP_FILE})
set_tests_properties(test_nbi_birth_chartmap PROPERTIES LABELS "integration"
    TIMEOUT 300 ENVIRONMENT "OMP_NUM_THREADS=1"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/nbi_chartmap)

add_executable(test_nbi_torque.x test_nbi_torque.f90)
target_link_libraries(test_nbi_torque.x simple)
foreach(case IN ITEMS collisional collisionless fractional_loss)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/nbi_torque_${case})
    add_test(NAME test_nbi_torque_${case}
        COMMAND test_nbi_torque.x ${WOUT_ITER_FILE} ${case})
    set_tests_properties(test_nbi_torque_${case} PROPERTIES
        LABELS "integration;collisions" TIMEOUT 600
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/nbi_torque_${case})
endforeach()

add_executable(test_thermal_ntv.x test_thermal_ntv.f90)
target_link_libraries(test_thermal_ntv.x simple)
foreach(case IN ITEMS collisional collisionless flux_drive)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/thermal_ntv_${case})
    add_test(NAME test_thermal_ntv_${case}
        COMMAND test_thermal_ntv.x ${WOUT_ITER_FILE} ${case})
    set_tests_properties(test_thermal_ntv_${case} PROPERTIES
        LABELS "integration;collisions" TIMEOUT 600
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/thermal_ntv_${case})
endforeach()

add_executable(test_fusion_birth_equilibrium.x test_fusion_birth_equilibrium.f90)
target_link_libraries(test_fusion_birth_equilibrium.x simple)
add_dependencies(test_fusion_birth_equilibrium.x generate_test_boozer_chartmap)
set(fusion_equilibrium_cases vmec vmec_peaked chartmap annulus interior trace bad_energy
    explicit_energy)
if(ENABLE_OPENMP)
    list(APPEND fusion_equilibrium_cases vmec_parallel chartmap_parallel)
endif()
foreach(case IN LISTS fusion_equilibrium_cases)
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/fusion_${case})
    set(fusion_input ${WOUT_FILE})
    if(case MATCHES "^chartmap")
        set(fusion_input ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc)
    endif()
    add_test(NAME test_fusion_${case}
        COMMAND test_fusion_birth_equilibrium.x ${fusion_input} ${case})
    set_tests_properties(test_fusion_${case} PROPERTIES LABELS "integration"
        TIMEOUT 120 ENVIRONMENT "OMP_NUM_THREADS=1"
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/fusion_${case})
endforeach()
set_tests_properties(test_fusion_bad_energy test_fusion_explicit_energy PROPERTIES
    PASS_REGULAR_EXPRESSION "fusion births require 3.5 MeV alphas")

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/start_integration_coordinates)
add_executable(test_start_integration_coordinates.x
    test_start_integration_coordinates.f90)
target_link_libraries(test_start_integration_coordinates.x simple)
add_test(NAME test_start_integration_coordinates
    COMMAND test_start_integration_coordinates.x)
set_tests_properties(test_start_integration_coordinates PROPERTIES
    LABELS "unit"
    WORKING_DIRECTORY
        ${CMAKE_CURRENT_BINARY_DIR}/start_integration_coordinates)

add_executable(test_deterministic_seed.x test_deterministic_seed.f90)
target_link_libraries(test_deterministic_seed.x simple)
add_test(NAME test_deterministic_seed COMMAND test_deterministic_seed.x)
set_tests_properties(test_deterministic_seed PROPERTIES LABELS "unit")

add_executable(test_allow_poor_equilibrium.x test_allow_poor_equilibrium.f90)
target_link_libraries(test_allow_poor_equilibrium.x simple)
add_test(NAME test_allow_poor_equilibrium COMMAND test_allow_poor_equilibrium.x)
set_tests_properties(test_allow_poor_equilibrium PROPERTIES LABELS "unit")

add_executable(test_equilibrium_input.x test_equilibrium_input.f90)
target_link_libraries(test_equilibrium_input.x simple)
add_test(NAME test_equilibrium_input
    COMMAND test_equilibrium_input.x ${libneo_SOURCE_DIR}/test/equilibrium)
set_tests_properties(test_equilibrium_input PROPERTIES LABELS "unit")

add_executable(test_boozer_radial_bound.x test_boozer_radial_bound.f90)
target_link_libraries(test_boozer_radial_bound.x simple)
add_test(NAME test_boozer_radial_bound
    COMMAND test_boozer_radial_bound.x
        ${libneo_SOURCE_DIR}/test/equilibrium/desc_boozer.h5)
set_tests_properties(test_boozer_radial_bound PROPERTIES LABELS "unit")

add_executable(test_spectre_freeboundary.x test_spectre_freeboundary.f90)
target_link_libraries(test_spectre_freeboundary.x simple)
add_test(NAME test_spectre_freeboundary
    COMMAND test_spectre_freeboundary.x
        ${CMAKE_CURRENT_SOURCE_DIR}/data/ncsx_freeboundary.h5)
set_tests_properties(test_spectre_freeboundary PROPERTIES
    LABELS "integration"
    TIMEOUT 120)

add_executable(test_bminmax_lifecycle.x test_bminmax_lifecycle.f90)
target_link_libraries(test_bminmax_lifecycle.x simple testing_utils)
add_test(NAME test_bminmax_lifecycle
    COMMAND test_bminmax_lifecycle.x
        ${CMAKE_CURRENT_SOURCE_DIR}/bminmax_cache_cases.tsv)
set_tests_properties(test_bminmax_lifecycle PROPERTIES
    LABELS "unit"
    TIMEOUT 15)

add_executable(test_classifier_boundary.x test_classifier_boundary.f90)
target_link_libraries(test_classifier_boundary.x simple)
foreach(SURFACES 1 2)
    set(BOUNDARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/classifier_boundary_${SURFACES})
    file(MAKE_DIRECTORY ${BOUNDARY_DIR})
    add_test(NAME test_classifier_boundary_${SURFACES}
        COMMAND test_classifier_boundary.x ${WOUT_FILE} ${SURFACES})
    set_tests_properties(test_classifier_boundary_${SURFACES} PROPERTIES
        WORKING_DIRECTORY ${BOUNDARY_DIR}
        ENVIRONMENT "OMP_NUM_THREADS=1"
        LABELS "integration;physics"
        TIMEOUT 120)
endforeach()

add_test(NAME test_classifier_boundary_offgrid
    COMMAND test_classifier_boundary.x ${WOUT_FILE} 2 0.2357)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/classifier_boundary_offgrid)
set_tests_properties(test_classifier_boundary_offgrid PROPERTIES
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/classifier_boundary_offgrid
    ENVIRONMENT "OMP_NUM_THREADS=1"
    LABELS "integration;physics"
    TIMEOUT 120)

add_executable(test_orbit_invariants.x test_orbit_invariants.f90)
target_link_libraries(test_orbit_invariants.x simple)
add_test(NAME test_orbit_invariants COMMAND test_orbit_invariants.x)
set_tests_properties(test_orbit_invariants PROPERTIES LABELS "unit")

if(SIMPLE_ENABLE_PYTHON_TOOLS)
    add_test(NAME test_bminmax_driver
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_bminmax_driver.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_bminmax_driver PROPERTIES
        LABELS "integration;system"
        TIMEOUT 120)

    add_test(NAME test_fast_class_driver
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_fast_class_driver.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_fast_class_driver PROPERTIES
        LABELS "integration;system"
        TIMEOUT 300)

    add_test(NAME test_classifier_start_coordinates
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_classifier_start_coordinates.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_classifier_start_coordinates PROPERTIES
        LABELS "integration;system"
        TIMEOUT 300)

    add_test(NAME test_ants_start_rows
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_ants_start_rows.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_ants_start_rows PROPERTIES
        LABELS "integration;system"
        TIMEOUT 120)

    add_test(NAME test_skipped_physics_rejection
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_skipped_physics_rejection.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
            ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_skipped_physics_rejection PROPERTIES
        LABELS "integration"
        TIMEOUT 300)

    add_test(NAME test_volume_start_flux
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_volume_start_flux.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_volume_start_flux PROPERTIES
        LABELS "integration;system"
        TIMEOUT 300)

    add_test(NAME test_classifier_thread_counts
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_classifier_thread_counts.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_classifier_thread_counts PROPERTIES
        LABELS "integration;system"
        TIMEOUT 300)

    add_test(NAME test_class_plot_records
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_class_plot_records.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_class_plot_records PROPERTIES
        LABELS "integration;system"
        TIMEOUT 300)

    add_test(NAME test_classifier_log_macrosteps
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_classifier_log_macrosteps.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_classifier_log_macrosteps PROPERTIES
        LABELS "integration;system"
        TIMEOUT 300)

    add_test(NAME test_test_field_rk45
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_test_field_rk45.py
            $<TARGET_FILE:simple.x>
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_test_field_rk45 PROPERTIES
        LABELS "integration"
        TIMEOUT 300)

    add_test(NAME test_recovery_storm_guard
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_recovery_storm_guard.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_recovery_storm_guard PROPERTIES
        LABELS "integration;system"
        TIMEOUT 300)

    add_test(NAME test_classifier_albert_boundary
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_classifier_albert_boundary.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_classifier_albert_boundary PROPERTIES
        LABELS "integration;system"
        TIMEOUT 300)

    set(class_scores_timeout 90)
    if(ENABLE_COVERAGE)
        # Instrumented traces exceed the normal deadline without changing results.
        set(class_scores_timeout 240)
    endif()
    math(EXPR class_scores_ctest_timeout "${class_scores_timeout} + 30")
    add_test(NAME test_class_scores_driver
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_class_scores_driver.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
            $<TARGET_FILE:test_continuous_classifier_scores.x>
            ${class_scores_timeout}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_class_scores_driver PROPERTIES
        LABELS "integration;system"
        TIMEOUT ${class_scores_ctest_timeout})

    # The script runs simple.x with OMP_NUM_THREADS=1 and 4 and compares.
    add_test(NAME test_class_plot_threads
        COMMAND ${CMAKE_COMMAND} -E env
            CTEST_BINARY_DIRECTORY=${CMAKE_CURRENT_BINARY_DIR}
            OMP_NUM_THREADS=4
            OMP_DYNAMIC=FALSE
            ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_class_plot_threads.py
            $<TARGET_FILE:simple.x>
            ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_class_plot_threads PROPERTIES
        LABELS "integration;system"
        PROCESSORS 4
        TIMEOUT 120)
endif()

add_executable (test_coordinates.x test_coordinates.f90)
target_link_libraries(test_coordinates.x simple)
add_test(NAME test_coordinates COMMAND test_coordinates.x vmec cyl)

add_executable(test_radial_electric_potential.x test_radial_electric_potential.f90)
target_link_libraries(test_radial_electric_potential.x simple)
add_test(NAME test_radial_electric_potential COMMAND test_radial_electric_potential.x)
set_tests_properties(test_radial_electric_potential PROPERTIES LABELS "unit;physics")

add_executable(test_radial_potential_config.x test_radial_potential_config.f90)
target_link_libraries(test_radial_potential_config.x simple)
foreach(case valid zero_slope_rk field rk full_orbit gpu)
    add_test(NAME test_radial_potential_config_${case}
        COMMAND test_radial_potential_config.x ${case})
    set_tests_properties(test_radial_potential_config_${case} PROPERTIES LABELS "unit")
endforeach()
foreach(case field rk full_orbit gpu)
    set_tests_properties(test_radial_potential_config_${case} PROPERTIES
        PASS_REGULAR_EXPRESSION "radial_electric_potential_slope (requires|is not)")
endforeach()

add_executable(test_collision_config.x test_collision_config.f90)
target_link_libraries(test_collision_config.x simple)
foreach(case defaults no_collisions density temperature)
    add_test(NAME test_collision_config_${case}
        COMMAND test_collision_config.x ${case})
    set_tests_properties(test_collision_config_${case} PROPERTIES LABELS "unit")
endforeach()
foreach(case density temperature)
    set_tests_properties(test_collision_config_${case} PROPERTIES
        PASS_REGULAR_EXPRESSION "tempe have no effect")
endforeach()

# Unit tests for refactored modules
add_executable(test_stencil_utils.x test_stencil_utils.f90)
target_link_libraries(test_stencil_utils.x simple)
add_test(NAME test_stencil_utils COMMAND test_stencil_utils.x)

add_executable(test_continuous_classifier_scores.x
    test_continuous_classifier_scores.f90)
target_link_libraries(test_continuous_classifier_scores.x simple)
add_test(NAME test_continuous_classifier_scores
    COMMAND test_continuous_classifier_scores.x)
set_tests_properties(test_continuous_classifier_scores PROPERTIES LABELS "unit")

    add_executable(test_chartmap_metadata.x test_chartmap_metadata.f90)
    target_link_libraries(test_chartmap_metadata.x simple testing_utils)
    add_test(NAME test_chartmap_metadata COMMAND test_chartmap_metadata.x)
    set_tests_properties(test_chartmap_metadata PROPERTIES LABELS "unit")

    # Chartmap reader metadata and A_phi radial-abscissa contract.
    add_executable(test_chartmap_aphi_abscissa.x test_chartmap_aphi_abscissa.f90)
    target_link_libraries(test_chartmap_aphi_abscissa.x simple)
    add_test(NAME test_chartmap_aphi_abscissa COMMAND test_chartmap_aphi_abscissa.x)
    set_tests_properties(test_chartmap_aphi_abscissa PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "unit")

    # Boozer chartmap test: generate the test file with fortio, then run the Fortran test
    add_executable(generate_test_boozer_chartmap.x generate_test_boozer_chartmap.f90)
    target_link_libraries(generate_test_boozer_chartmap.x simple)
    add_custom_command(
        OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc
        COMMAND $<TARGET_FILE:generate_test_boozer_chartmap.x> ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        DEPENDS generate_test_boozer_chartmap.x
        COMMENT "Generating test Boozer chartmap NetCDF"
    )
    add_custom_target(generate_test_boozer_chartmap
        DEPENDS ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc)
    add_test(NAME generate_test_boozer_chartmap_data
        COMMAND $<TARGET_FILE:generate_test_boozer_chartmap.x> ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc)
    set_tests_properties(generate_test_boozer_chartmap_data PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        FIXTURES_SETUP boozer_chartmap_test_data
        LABELS "unit")
    add_executable(test_boozer_chartmap.x test_boozer_chartmap.f90)
    target_link_libraries(test_boozer_chartmap.x simple)
    add_dependencies(test_boozer_chartmap.x generate_test_boozer_chartmap)
    add_test(NAME test_boozer_chartmap COMMAND test_boozer_chartmap.x)
    set_tests_properties(test_boozer_chartmap PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        FIXTURES_REQUIRED boozer_chartmap_test_data
        LABELS "unit")
    # Regular near-axis Boozer field (libneo#437) built on request for the
    # internal VMEC -> Boozer conversion and for Boozer chartmaps.
    add_executable(test_boozer_regular_axis_field.x
        field_can/test_boozer_regular_axis_field.f90)
    target_link_libraries(test_boozer_regular_axis_field.x simple)
    foreach(_regular_source IN ITEMS vmec chartmap)
        add_test(NAME test_boozer_regular_axis_field_${_regular_source}
            COMMAND test_boozer_regular_axis_field.x ${_regular_source})
        set_tests_properties(test_boozer_regular_axis_field_${_regular_source}
            PROPERTIES WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
            LABELS "unit" TIMEOUT 300)
    endforeach()
    add_test(NAME test_chartmap_startmode1
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_chartmap_startmode1.py
            $<TARGET_FILE:simple.x>
            ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc)
    set_tests_properties(test_chartmap_startmode1 PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "integration;python"
        FIXTURES_REQUIRED boozer_chartmap_test_data)
    add_test(NAME test_full_orbit_edge_loss
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_full_orbit_edge_loss.py
            $<TARGET_FILE:simple.x>
            ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc)
    set_tests_properties(test_full_orbit_edge_loss PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "integration;python"
        TIMEOUT 300
        FIXTURES_REQUIRED boozer_chartmap_test_data)
    add_test(NAME test_guiding_centre_step_limit
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_guiding_centre_step_limit.py
            $<TARGET_FILE:simple.x>
            ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc)
    set_tests_properties(test_guiding_centre_step_limit PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "integration;python"
        TIMEOUT 120
        FIXTURES_REQUIRED boozer_chartmap_test_data)
    add_test(NAME test_loss_fraction
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_loss_fraction.py
            $<TARGET_FILE:simple.x>
            ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc)
    set_tests_properties(test_loss_fraction PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "integration;python"
        TIMEOUT 300
        FIXTURES_REQUIRED boozer_chartmap_test_data)
    add_test(NAME test_cpp_step_limit
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_cpp_step_limit.py
            $<TARGET_FILE:simple.x>
            $<TARGET_FILE:export_boozer_chartmap.x>
            ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc
            ${WOUT_ITER_FILE})
    set_tests_properties(test_cpp_step_limit PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "integration;python"
        TIMEOUT 300
        FIXTURES_REQUIRED boozer_chartmap_test_data)
    add_test(NAME test_full_orbit_simd
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_full_orbit_simd.py
            $<TARGET_FILE:simple.x>
            $<TARGET_FILE:export_boozer_chartmap.x>
            ${WOUT_FILE})
    set_tests_properties(test_full_orbit_simd PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "integration;python"
        PROCESSORS 3
        TIMEOUT 300)
    set(COLLISION_PATHS vector)
    if(SIMPLE_ENABLE_CUDA OR SIMPLE_ENABLE_METAL)
        list(APPEND COLLISION_PATHS gpu)
    endif()
    foreach(PATH_NAME IN LISTS COLLISION_PATHS)
        add_test(NAME test_collision_paths_${PATH_NAME}
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/test_collision_paths.py
                $<TARGET_FILE:simple.x>
                $<TARGET_FILE:export_boozer_chartmap.x>
                ${WOUT_FILE}
                ${PATH_NAME})
        set_tests_properties(test_collision_paths_${PATH_NAME} PROPERTIES
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
            LABELS "integration;python;collisions"
            PROCESSORS 4
            TIMEOUT 600)
    endforeach()
    if(SIMPLE_ENABLE_CUDA OR SIMPLE_ENABLE_METAL)
        set_tests_properties(test_collision_paths_gpu PROPERTIES
            LABELS "gpu;python;collisions"
            RESOURCE_LOCK gpu)
    endif()
    add_test(NAME test_collision_euler_heating
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_collision_euler_heating.py
            $<TARGET_FILE:simple.x>
            ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc ${WOUT_FILE})
    set_tests_properties(test_collision_euler_heating PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "slow;python"
        TIMEOUT 900
        FIXTURES_REQUIRED boozer_chartmap_test_data)

    add_executable(test_chartmap_scaling.x test_chartmap_scaling.f90)
    target_link_libraries(test_chartmap_scaling.x simple)
    add_dependencies(test_chartmap_scaling.x generate_test_boozer_chartmap)
    add_test(NAME test_chartmap_scaling COMMAND test_chartmap_scaling.x)
    set_tests_properties(test_chartmap_scaling PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        FIXTURES_REQUIRED boozer_chartmap_test_data
        LABELS "unit")

    # Boozer chartmap roundtrip test: requires wout.nc
    add_executable(test_boozer_chartmap_roundtrip.x test_boozer_chartmap_roundtrip.f90)
    target_link_libraries(test_boozer_chartmap_roundtrip.x simple)
    add_test(NAME test_boozer_chartmap_roundtrip
        COMMAND test_boozer_chartmap_roundtrip.x
            ${WOUT_FILE}
            ${CMAKE_CURRENT_BINARY_DIR}/roundtrip_test.nc
            export
            ${CMAKE_CURRENT_BINARY_DIR}/boozer_chartmap_roundtrip
            8.0e-5
            2.0e-9)
    set_tests_properties(test_boozer_chartmap_roundtrip PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "slow")

    if(SIMPLE_HAVE_GVEC)
        add_test(NAME test_boozer_chartmap_gvec_qa
            COMMAND ${BOOZER_CHARTMAP_PYTHON}
                ${CMAKE_CURRENT_SOURCE_DIR}/run_gvec_qa_roundtrip.py)
        set_tests_properties(test_boozer_chartmap_gvec_qa PROPERTIES
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
            LABELS "slow;python"
            TIMEOUT 7200)
    endif()

    # Export tool for e2e test
    add_executable(export_boozer_chartmap_tool.x export_boozer_chartmap_tool.f90)
    target_link_libraries(export_boozer_chartmap_tool.x simple)

    # Axis-loss regression (issue #370): zero symplectic-only losses on
    # identical near-axis starts, symplectic Euler vs RK Boozer reference.
    add_test(NAME test_axis_loss_consistency
        COMMAND ${BOOZER_CHARTMAP_PYTHON}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_axis_loss_consistency.py
            $<TARGET_FILE:simple.x> ${WOUT_FILE})
    set_tests_properties(test_axis_loss_consistency PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "system;python"
        PROCESSORS 2
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1"
        TIMEOUT 1800)

    # The explicit integmodes must notice a marker leaving the plasma. They
    # hand a whole substep to an adaptive integrator and see nothing between
    # its endpoints, so without an explicit radius check a marker that crossed
    # s = 1 was integrated onwards and reported as confined.
    add_test(NAME test_explicit_loss_detection
        COMMAND ${BOOZER_CHARTMAP_PYTHON}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_explicit_loss_detection.py
            $<TARGET_FILE:simple.x> ${WOUT_FILE})
    set_tests_properties(test_explicit_loss_detection PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "system;python"
        PROCESSORS 2
        ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1"
        TIMEOUT 600)

    # E2E test: VMEC-Boozer vs chartmap confined fractions
    add_test(NAME test_e2e_boozer_chartmap
        COMMAND ${BOOZER_CHARTMAP_PYTHON}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_e2e_boozer_chartmap.py)
    set_tests_properties(test_e2e_boozer_chartmap PROPERTIES
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
        LABELS "slow;plot;python"
        ENVIRONMENT "SIMPLE_BOOZER_CASES=QA"
        TIMEOUT 7200)

    # booz_xform -> Boozer chartmap converter: spectral reference, golden
    # cross-check against export_boozer_chartmap, end-to-end orbit comparison.
    if(SIMPLE_HAVE_BOOZ_XFORM)
        add_test(NAME test_booz_xform_chartmap
            COMMAND ${BOOZER_CHARTMAP_PYTHON}
                ${CMAKE_CURRENT_SOURCE_DIR}/test_booz_xform_chartmap.py)
        set_tests_properties(test_booz_xform_chartmap PROPERTIES
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
            LABELS "slow;python"
            TIMEOUT 7200)
    endif()


    if(SIMPLE_ENABLE_CGAL)
        configure_file(${CMAKE_SOURCE_DIR}/test/fixtures/wall_facet_order.stl
            wall_facet_order.stl COPYONLY)
        configure_file(${CMAKE_SOURCE_DIR}/test/fixtures/wall_facet_order_binary.stl
            wall_facet_order_binary.stl COPYONLY)
        add_executable(test_stl_wall_intersection.x test_stl_wall_intersection.f90)
        target_link_libraries(test_stl_wall_intersection.x simple testing_utils)
        add_test(NAME test_stl_wall_intersection COMMAND test_stl_wall_intersection.x)
        set_tests_properties(test_stl_wall_intersection PROPERTIES
            LABELS "unit;wall" FIXTURES_SETUP stl_wall_hits)
    endif()

add_executable(test_sorting.x test_sorting.f90)
target_link_libraries(test_sorting.x simple)
add_test(NAME test_sorting COMMAND test_sorting.x)

add_executable(test_orbit_symplectic_base.x test_orbit_symplectic_base.f90)
target_link_libraries(test_orbit_symplectic_base.x simple)
add_test(NAME test_orbit_symplectic_base COMMAND test_orbit_symplectic_base.x)

add_executable(test_newton_solver_status.x test_newton_solver_status.f90)
target_link_libraries(test_newton_solver_status.x simple)
add_test(NAME test_newton_solver_status COMMAND test_newton_solver_status.x)

add_executable(test_composition_order.x test_composition_order.f90)
target_link_libraries(test_composition_order.x simple_quasi_implicit)
add_test(NAME test_composition_order COMMAND test_composition_order.x)

add_executable(test_boundary_event_config.x test_boundary_event_config.f90)
target_link_libraries(test_boundary_event_config.x simple)
add_test(NAME test_boundary_event_config_valid
    COMMAND test_boundary_event_config.x valid)
add_test(NAME test_boundary_event_config_fraction_nan
    COMMAND test_boundary_event_config.x fraction_nan)
add_test(NAME test_boundary_event_config_fraction_inf
    COMMAND test_boundary_event_config.x fraction_inf)
add_test(NAME test_boundary_event_config_radial_nan
    COMMAND test_boundary_event_config.x radial_nan)
add_test(NAME test_chart_boundary_config_valid
    COMMAND test_boundary_event_config.x chart_valid)
add_test(NAME test_chart_boundary_config_invalid
    COMMAND test_boundary_event_config.x chart_invalid)
set_tests_properties(
    test_boundary_event_config_valid
    test_boundary_event_config_fraction_nan
    test_boundary_event_config_fraction_inf
    test_boundary_event_config_radial_nan
    test_chart_boundary_config_valid
    test_chart_boundary_config_invalid
    PROPERTIES LABELS "unit")
set_tests_properties(
    test_boundary_event_config_fraction_nan
    test_boundary_event_config_fraction_inf
    test_boundary_event_config_radial_nan
    test_chart_boundary_config_invalid
    PROPERTIES WILL_FAIL TRUE)

add_executable(test_ntcut_overflow.x test_ntcut_overflow.f90)
target_link_libraries(test_ntcut_overflow.x simple)
add_test(NAME test_ntcut_overflow COMMAND test_ntcut_overflow.x)

# Sub-second base-interface tests for the libneo reverse-dependency gate
# (ctest -L smoke).
set_property(TEST
    test_orbit_symplectic_base
    test_ntcut_overflow
    APPEND PROPERTY LABELS smoke)

add_executable(test_coordinate_scaling.x test_coordinate_scaling.f90)
target_link_libraries(test_coordinate_scaling.x simple)
add_test(NAME test_coordinate_scaling COMMAND test_coordinate_scaling.x)
set_tests_properties(test_coordinate_scaling PROPERTIES LABELS "unit")

add_executable(test_coordinate_refactoring.x test_coordinate_refactoring.f90)
target_link_libraries(test_coordinate_refactoring.x simple)
add_test(NAME test_coordinate_refactoring
    COMMAND test_coordinate_refactoring.x
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_coordinate_refactoring PROPERTIES
    LABELS "integration")

add_executable(test_splined_field_derivatives.x test_splined_field_derivatives.f90)
target_link_libraries(test_splined_field_derivatives.x simple)
add_dependencies(test_splined_field_derivatives.x ncsx_test_data)
add_test(NAME test_splined_field_derivatives
    COMMAND test_splined_field_derivatives.x
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_splined_field_derivatives PROPERTIES
    LABELS "integration"
    RESOURCE_GROUPS "mem_gb:1")

add_executable(test_bder_from_splines.x test_bder_from_splines.f90)
target_link_libraries(test_bder_from_splines.x simple)
add_dependencies(test_bder_from_splines.x ncsx_test_data)
add_test(NAME test_bder_from_splines
    COMMAND test_bder_from_splines.x
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_bder_from_splines PROPERTIES
    LABELS "integration"
    RESOURCE_GROUPS "mem_gb:1")

# Cartesian coil-field path of orbit_model 7 and 8 (orbit_coord = 2)
add_executable(test_fo_coils.x test_fo_coils.f90)
target_link_libraries(test_fo_coils.x test_coarse_coils)
add_dependencies(test_fo_coils.x ncsx_test_data)
add_test(NAME test_fo_coils
    COMMAND test_fo_coils.x
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_fo_coils PROPERTIES
    LABELS "integration"
    RESOURCE_GROUPS "mem_gb:1"
    PROCESSORS 8
    TIMEOUT 180)

add_executable(test_splined_kernel_bench.x test_splined_kernel_bench.f90)
target_link_libraries(test_splined_kernel_bench.x simple)
add_dependencies(test_splined_kernel_bench.x ncsx_test_data)
add_test(NAME test_splined_kernel_bench
    COMMAND test_splined_kernel_bench.x
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_splined_kernel_bench PROPERTIES
    LABELS "unit;performance"
    RESOURCE_GROUPS "mem_gb:7"
    TIMEOUT 120)

add_executable(test_refcoords_file_detection.x test_refcoords_file_detection.f90)
target_link_libraries(test_refcoords_file_detection.x simple)
add_dependencies(test_refcoords_file_detection.x chartmap_test_data)
add_test(NAME test_refcoords_file_detection
    COMMAND test_refcoords_file_detection.x
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_refcoords_file_detection PROPERTIES
    LABELS "unit")

# Field files are classified by content, and an unknown HDF5 file stops with
# its root members named.
add_executable(test_field_file_kind.x test_field_file_kind.f90)
target_link_libraries(test_field_file_kind.x simple)
add_test(NAME test_field_file_kind
    COMMAND test_field_file_kind.x
        ${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5 ${WOUT_FILE}
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_field_file_kind PROPERTIES
    LABELS "unit"
    PASS_REGULAR_EXPRESSION "classification ok.*other.h5 is HDF5 but neither.*root members: .*temperature")

# Collision profile radius for every integ_coords (issue #571)
add_executable(test_profile_radius.x test_profile_radius.f90)
target_link_libraries(test_profile_radius.x simple)
add_dependencies(test_profile_radius.x chartmap_test_data)
foreach(case IN ITEMS rho_lcfs vmec canflux boozer meiss albert refcoords
        meiss_chartmap spectre label label_meiss label_albert label_outside)
    if(case STREQUAL "spectre")
        set(case_file ${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5)
    else()
        set(case_file ${CHARTMAP_FILE})
    endif()
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/profile_radius_${case})
    file(CREATE_LINK ${WOUT_FILE}
        ${CMAKE_CURRENT_BINARY_DIR}/profile_radius_${case}/wout.nc SYMBOLIC)
    add_test(NAME test_profile_radius_${case}
        COMMAND test_profile_radius.x ${case} ${case_file}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/profile_radius_${case})
    set_tests_properties(test_profile_radius_${case} PROPERTIES
        LABELS "unit;collisions" TIMEOUT 300)
endforeach()
set_tests_properties(test_profile_radius_label_outside PROPERTIES
    PASS_REGULAR_EXPRESSION "position outside the profile label table")

# Chartmap pipeline unit tests (issue #227)
add_executable(test_chartmap_pipeline.x test_chartmap_pipeline.f90)
target_link_libraries(test_chartmap_pipeline.x simple)
add_dependencies(test_chartmap_pipeline.x ncsx_test_data)

if(SIMPLE_ENABLE_PYTHON_TOOLS)
    configure_file(
        ${CMAKE_CURRENT_SOURCE_DIR}/plot_chartmap_pipeline.py
        ${CMAKE_CURRENT_BINARY_DIR}/plot_chartmap_pipeline.py
        COPYONLY)
endif()

add_test(NAME test_chartmap_pipeline
    COMMAND test_chartmap_pipeline.x
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_chartmap_pipeline PROPERTIES
    LABELS "unit"
    RESOURCE_GROUPS "mem_gb:2"
    TIMEOUT 120)

# Chartmap R,Z consistency tests
add_executable(test_chartmap_rz_consistency.x test_chartmap_rz_consistency.f90)
target_link_libraries(test_chartmap_rz_consistency.x simple)
add_dependencies(test_chartmap_rz_consistency.x ncsx_test_data)

add_test(NAME test_chartmap_rz_consistency
    COMMAND test_chartmap_rz_consistency.x
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_chartmap_rz_consistency PROPERTIES
    LABELS "unit"
    RESOURCE_GROUPS "mem_gb:8"
    TIMEOUT 120)

# Batch spline optimization test
add_executable(test_batch_splines.x ../test_batch_splines.f90)
target_link_libraries(test_batch_splines.x simple testing_utils)
add_test(NAME test_batch_splines COMMAND test_batch_splines.x)
set_tests_properties(test_batch_splines PROPERTIES
    LABELS "unit;performance"
    TIMEOUT 60
)

# GPU device-evaluation test: batch spline eval inside an OpenACC kernel must
# match the host result. Only meaningful when OpenACC offload is enabled.
if(SIMPLE_ENABLE_OPENACC)
    add_executable(test_batch_splines_device.x test_batch_splines_device.f90)
    target_link_libraries(test_batch_splines_device.x simple testing_utils)
    add_test(NAME test_batch_splines_device COMMAND test_batch_splines_device.x)
    set_tests_properties(test_batch_splines_device PROPERTIES
        LABELS "unit;gpu"
        TIMEOUT 120
    )
endif()

if(SIMPLE_ENABLE_CUDA)
    add_executable(test_cuda_firm_rk54.x test_cuda_firm_rk54.cu)
    # Replace directory-wide Fortran I/O links: this C++/CUDA oracle only
    # exercises the standalone CUDA C ABI.
    set_property(TARGET test_cuda_firm_rk54.x PROPERTY
        LINK_LIBRARIES simple_cuda_firm_rk54)
    set_property(TARGET test_cuda_firm_rk54.x PROPERTY LINK_OPTIONS "")
    add_test(NAME test_cuda_firm_rk54 COMMAND test_cuda_firm_rk54.x)
    set_tests_properties(test_cuda_firm_rk54 PROPERTIES
        LABELS "unit;gpu;cuda"
        TIMEOUT 120)

    add_executable(test_cuda_native_rk54.x test_cuda_native_rk54.cu)
    set_property(TARGET test_cuda_native_rk54.x PROPERTY
        LINK_LIBRARIES simple_cuda_native_rk54)
    set_property(TARGET test_cuda_native_rk54.x PROPERTY LINK_OPTIONS "")
    add_test(NAME test_cuda_native_rk54 COMMAND test_cuda_native_rk54.x)
    set_tests_properties(test_cuda_native_rk54 PROPERTIES
        LABELS "unit;gpu;cuda"
        TIMEOUT 120)

    add_executable(test_cuda_native_bridge.x test_cuda_native_bridge.f90)
    target_link_libraries(test_cuda_native_bridge.x simple)
    add_test(NAME test_cuda_native_bridge COMMAND test_cuda_native_bridge.x)
    set_tests_properties(test_cuda_native_bridge PROPERTIES
        LABELS "unit;gpu;cuda"
        TIMEOUT 120)

    add_executable(test_cuda_fixed_step.x test_cuda_fixed_step.f90)
    target_link_libraries(test_cuda_fixed_step.x simple)
    foreach(field boozer flux meiss albert)
        add_test(NAME test_cuda_rk4_${field}
            COMMAND test_cuda_fixed_step.x ${field}
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(test_cuda_rk4_${field} PROPERTIES
            LABELS "unit;gpu;cuda"
            TIMEOUT 120)
    endforeach()
    add_test(NAME test_cuda_rk4_reference
        COMMAND test_cuda_fixed_step.x reference
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_cuda_rk4_reference PROPERTIES
        LABELS "unit;gpu;cuda"
        TIMEOUT 120)

    # #569: a VMEC field on the native CUDA path matches the CPU marker by marker.
    add_test(NAME test_cuda_native_vmec
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_cuda_native_vmec.py
            $<TARGET_FILE:simple.x> ${WOUT_FILE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_cuda_native_vmec PROPERTIES
        LABELS "integration;gpu;cuda"
        TIMEOUT 600)

    if(TARGET generate_test_boozer_chartmap.x)
        add_test(NAME test_cuda_chartmap
            COMMAND ${Python3_EXECUTABLE}
                ${CMAKE_CURRENT_SOURCE_DIR}/test_cuda_chartmap.py
                $<TARGET_FILE:simple.x>
                ${CMAKE_CURRENT_BINARY_DIR}/test_boozer_chartmap.nc
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(test_cuda_chartmap PROPERTIES
            LABELS "integration;gpu;cuda"
            TIMEOUT 200
            FIXTURES_REQUIRED boozer_chartmap_test_data)
    endif()

    # One OpenMP thread for two devices must still trace both particle
    # shares; a host with one visible device skips the test.
    add_test(NAME test_cuda_native_bridge_thread_limit
        COMMAND test_cuda_native_bridge.x)
    set_tests_properties(test_cuda_native_bridge_thread_limit PROPERTIES
        LABELS "unit;gpu;cuda"
        ENVIRONMENT "OMP_THREAD_LIMIT=1"
        SKIP_REGULAR_EXPRESSION "native CUDA devices = 1[^0-9]"
        TIMEOUT 120)
endif()

if(SIMPLE_ENABLE_CUDA OR SIMPLE_ENABLE_METAL)
    foreach(COORDINATES IN ITEMS flux Boozer Meiss Albert)
        add_test(NAME test_gpu_midpoint_${COORDINATES}
            COMMAND test_orbit_simd.x ${COORDINATES} gpu
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
        set_tests_properties(test_gpu_midpoint_${COORDINATES} PROPERTIES
            LABELS "unit;gpu"
            TIMEOUT 120)
    endforeach()
endif()

file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu_orbit_bench)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu_midpoint_bench)
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu_midpoint_axis)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/test_gpu_midpoint_axis.in
    ${CMAKE_CURRENT_BINARY_DIR}/gpu_midpoint_axis/test_gpu_midpoint_axis.in
    COPYONLY)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/test_gpu_midpoint_axis.start.txt
    ${CMAKE_CURRENT_BINARY_DIR}/gpu_midpoint_axis/start.dat
    COPYONLY)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/test_gpu_orbit_bench.in
    ${CMAKE_CURRENT_BINARY_DIR}/gpu_orbit_bench/test_gpu_orbit_bench.in
    COPYONLY)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/test_gpu_midpoint_bench.in
    ${CMAKE_CURRENT_BINARY_DIR}/gpu_midpoint_bench/test_gpu_midpoint_bench.in
    COPYONLY)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/test_gpu_orbit_bench.start.txt
    ${CMAKE_CURRENT_BINARY_DIR}/gpu_midpoint_bench/start.dat
    COPYONLY)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/test_gpu_orbit_bench.start.txt
    ${CMAKE_CURRENT_BINARY_DIR}/gpu_orbit_bench/start.dat
    COPYONLY)

add_test(NAME test_gpu_orbit_bench
    COMMAND $<TARGET_FILE:simple.x>
        test_gpu_orbit_bench.in
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
# Start 9 crosses the magnetic axis inside the Newton iteration.
set_tests_properties(test_gpu_orbit_bench PROPERTIES
    LABELS "unit"
    PASS_REGULAR_EXPRESSION "loss-step mismatches = *0"
    FAIL_REGULAR_EXPRESSION "final state\\) = +[1-9][0-9.]*E([+]|-0[0-8])"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu_orbit_bench
    TIMEOUT 120)

if(SIMPLE_ENABLE_CUDA)
    # The same run checks the generated direct-CUDA Euler path: its Newton
    # system against the host field and Euler kernels (start states and their
    # images across the axis), and its traces against the CPU and OpenACC ones.
    add_test(NAME test_cuda_euler_bench
        COMMAND $<TARGET_FILE:simple.x> test_gpu_orbit_bench.in
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu_orbit_bench)
    set_tests_properties(test_cuda_euler_bench PROPERTIES
        LABELS "unit;gpu;cuda"
        PASS_REGULAR_EXPRESSION "CUDA loss-step mismatches = *0"
        FAIL_REGULAR_EXPRESSION "Euler system relative error = +[1-9][0-9.]*E([+]|-0[0-9]|-1[01]);z_cuda\\| \\(final state\\) = +[1-9][0-9.]*E([+]|-0[0-9]|-10)"
        TIMEOUT 120)
endif()

# Two devices must trace their shares against the same CPU reference; a host
# with one visible device skips the test.
file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu_two_devices)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/test_gpu_two_devices.in
    ${CMAKE_CURRENT_BINARY_DIR}/gpu_two_devices/test_gpu_two_devices.in
    COPYONLY)
configure_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/test_gpu_orbit_bench.start.txt
    ${CMAKE_CURRENT_BINARY_DIR}/gpu_two_devices/start.dat
    COPYONLY)
add_test(NAME test_gpu_two_devices
    COMMAND $<TARGET_FILE:simple.x> test_gpu_two_devices.in
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu_two_devices)
set_tests_properties(test_gpu_two_devices PROPERTIES
    LABELS "unit;gpu"
    RESOURCE_LOCK gpu_two_devices
    PASS_REGULAR_EXPRESSION "GPU devices = 2"
    SKIP_REGULAR_EXPRESSION "GPU devices = 1"
    FAIL_REGULAR_EXPRESSION "loss-step mismatches = *[1-9];final state\\) = +[1-9][0-9.]*E([+]|-0[0-8])"
    TIMEOUT 120)
# The same with one OpenMP thread for both devices. Only OpenACC builds use
# several devices; elsewhere the single-threaded CPU reference only costs time.
if(SIMPLE_ENABLE_OPENACC)
    add_test(NAME test_gpu_two_devices_thread_limit
        COMMAND $<TARGET_FILE:simple.x> test_gpu_two_devices.in
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu_two_devices)
    set_tests_properties(test_gpu_two_devices_thread_limit PROPERTIES
        LABELS "unit;gpu"
        ENVIRONMENT "OMP_THREAD_LIMIT=1"
        RESOURCE_LOCK gpu_two_devices
        PASS_REGULAR_EXPRESSION "GPU devices = 2"
        SKIP_REGULAR_EXPRESSION "GPU devices = 1"
        FAIL_REGULAR_EXPRESSION "loss-step mismatches = *[1-9];final state\\) = +[1-9][0-9.]*E([+]|-0[0-8])"
        TIMEOUT 120)
endif()

if(SIMPLE_ENABLE_MPI)
    add_test(NAME test_mpi_two_ranks
        COMMAND ${CMAKE_COMMAND}
            -DMPIEXEC=${MPIEXEC_EXECUTABLE}
            -DNPFLAG=${MPIEXEC_NUMPROC_FLAG}
            -DSIMPLE=$<TARGET_FILE:simple.x>
            -DINPUT=${CMAKE_CURRENT_SOURCE_DIR}/test_mpi_ranks.in
            -DWOUT=${WOUT_FILE}
            -DWORK=${CMAKE_CURRENT_BINARY_DIR}/mpi_two_ranks
            -P ${CMAKE_CURRENT_SOURCE_DIR}/test_mpi_ranks.cmake)
    set_tests_properties(test_mpi_two_ranks PROPERTIES
        LABELS "unit;mpi"
        TIMEOUT 300)
    add_test(NAME test_mpi_nbi
        COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_mpi_nbi.py
            ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} $<TARGET_FILE:simple.x>
            ${WOUT_ITER_FILE} ${CMAKE_CURRENT_BINARY_DIR}/mpi_nbi)
    set_tests_properties(test_mpi_nbi PROPERTIES
        LABELS "integration;mpi"
        TIMEOUT 300)
endif()

add_test(NAME test_gpu_midpoint_bench
    COMMAND $<TARGET_FILE:simple.x>
        test_gpu_midpoint_bench.in
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
# Start 9 passes the magnetic axis within one step; the full-step Newton
# solve fails there and only the step-halving retry gets through.
set_tests_properties(test_gpu_midpoint_bench PROPERTIES
    LABELS "unit;gpu"
    PASS_REGULAR_EXPRESSION "loss-step mismatches = *0"
    FAIL_REGULAR_EXPRESSION "final state\\) = +[1-9][0-9.]*E([+]|-0[0-8])"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu_midpoint_bench
    TIMEOUT 120)

# A marker circling the axis over 1 ms: the OpenACC midpoint step must carry
# p_theta like the CPU step, or the orbits separate by O(1) (#741).
add_test(NAME test_gpu_midpoint_axis
    COMMAND $<TARGET_FILE:simple.x>
        test_gpu_midpoint_axis.in
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_gpu_midpoint_axis PROPERTIES
    LABELS "unit;gpu"
    PASS_REGULAR_EXPRESSION "loss-step mismatches = *0"
    FAIL_REGULAR_EXPRESSION "final state\\) = +[1-9][0-9.]*E([+]|-0[0-8])"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/gpu_midpoint_axis
    TIMEOUT 120)

# The former segmented Landreman test exercised the loss-threshold protocol
# described at https://arxiv.org/abs/2606.19523 and the legacy OpenACC production
# path with an ordinary VMEC file. Native CUDA production requires a compact
# Boozer RK chartmap, so segmented CUDA accounting is covered by
# test_cuda_native_bridge instead.

# gpu_mode='production' without a CUDA build must stop at input validation,
# before the field setup.
set(GPU_VMEC_DIR ${CMAKE_CURRENT_BINARY_DIR}/gpu_production_vmec)
file(MAKE_DIRECTORY ${GPU_VMEC_DIR})
file(CREATE_LINK ${WOUT_FILE} ${GPU_VMEC_DIR}/wout.nc SYMBOLIC)
file(WRITE ${GPU_VMEC_DIR}/simple.in "&config
trace_time = 1d-3
sbeg = 0.3d0
ntestpart = 64
netcdffile = 'wout.nc'
isw_field_type = 2
deterministic = .true.
gpu_mode = 'production'
gpu_backend = 'cuda-native'
/
")
if(NOT SIMPLE_ENABLE_CUDA AND NOT SIMPLE_ENABLE_METAL)
add_test(NAME test_gpu_production_needs_cuda
    COMMAND $<TARGET_FILE:simple.x> simple.in
    WORKING_DIRECTORY ${GPU_VMEC_DIR})
set_tests_properties(test_gpu_production_needs_cuda PROPERTIES
    LABELS "unit"
    PASS_REGULAR_EXPRESSION "requires SIMPLE_ENABLE_CUDA"
    FAIL_REGULAR_EXPRESSION "Configuration reading completed"
    TIMEOUT 60)
endif()

# Macrostep log grid tests (issue: performance regression with log grid)
add_executable(test_macrostep_log_grid.x test_macrostep_log_grid.f90)
target_link_libraries(test_macrostep_log_grid.x simple)
add_test(NAME test_macrostep_log_grid COMMAND test_macrostep_log_grid.x)
set_tests_properties(test_macrostep_log_grid PROPERTIES
    LABELS "unit;performance"
    TIMEOUT 60
)

# Restart I/O unit test
add_executable(test_restart_io.x test_restart_io.f90)
target_link_libraries(test_restart_io.x simple)
add_test(NAME test_restart_io
    COMMAND test_restart_io.x
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_restart_io PROPERTIES
    LABELS "unit"
    RESOURCE_LOCK simple_result_files
    TIMEOUT 15)

add_executable(test_result_accounting.x test_result_accounting.f90)
target_link_libraries(test_result_accounting.x simple)
add_test(NAME test_result_accounting
    COMMAND test_result_accounting.x
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_result_accounting PROPERTIES
    LABELS "unit"
    RESOURCE_LOCK simple_result_files
    TIMEOUT 15)

add_executable(test_spectre_warning_history.x test_spectre_warning_history.f90)
target_link_libraries(test_spectre_warning_history.x simple)
add_test(NAME test_spectre_warning_history
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_spectre_warning_history.py
        $<TARGET_FILE:test_spectre_warning_history.x>)
set_tests_properties(test_spectre_warning_history PROPERTIES
    LABELS "unit;python"
    ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1"
    TIMEOUT 45)

# Restart integration test (TEST field, deterministic)
add_test(NAME test_restart_integration
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_restart.py
        $<TARGET_FILE:simple.x>
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_restart_integration PROPERTIES
    LABELS "integration;python"
    TIMEOUT 60)

# SPECTRE symplectic field-line Poincare app vs SPECTRE reference sections (#437).
# The fixture is the committed libneo G3V3L3Fi HDF5; do not copy it into SIMPLE.
add_test(NAME test_spectre_poincare
    COMMAND ${BOOZER_CHARTMAP_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_spectre_poincare.py
        $<TARGET_FILE:spectre_poincare.x>
        ${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5
        ${CMAKE_CURRENT_SOURCE_DIR}/data/poincare.npz
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_spectre_poincare PROPERTIES
    LABELS "integration;python"
    TIMEOUT 120)

add_executable(test_field_line_midpoint.x test_field_line_midpoint.f90)
target_link_libraries(test_field_line_midpoint.x simple)
add_test(NAME test_field_line_midpoint
    COMMAND test_field_line_midpoint.x
        ${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_field_line_midpoint PROPERTIES
    LABELS "unit;spectre"
    TIMEOUT 15)

# tools/spectre_rescale.py: field and geometry scale with the requested factors.
add_executable(test_spectre_rescale.x test_spectre_rescale.f90)
target_link_libraries(test_spectre_rescale.x simple)
add_test(NAME test_spectre_rescale
    COMMAND ${BOOZER_CHARTMAP_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_spectre_rescale.py
        $<TARGET_FILE:test_spectre_rescale.x>
        ${PROJECT_SOURCE_DIR}/tools/spectre_rescale.py
        ${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_spectre_rescale PROPERTIES
    LABELS "unit;spectre;python"
    TIMEOUT 60)

# SPECTRE guiding-center RK45 tracing per volume with boundary-stop (#438).
# Uses simple.x with the committed libneo SPECTRE HDF5 fixture; VMEC-free.
add_test(NAME test_spectre_gc_rk45
    COMMAND ${BOOZER_CHARTMAP_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_spectre_gc_rk45.py
        $<TARGET_FILE:simple.x>
        ${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_spectre_gc_rk45 PROPERTIES
    LABELS "integration;python"
    TIMEOUT 120)

add_test(NAME test_spectre_startmode2
    COMMAND ${BOOZER_CHARTMAP_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_spectre_startmode2.py
        $<TARGET_FILE:simple.x>
        ${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_spectre_startmode2 PROPERTIES
    LABELS "integration;python"
    TIMEOUT 120)

# SPECTRE per-volume symplectic guiding-center tracing (#439): bounded non-secular
# energy, cross-scheme consistency, and RK45 cross-check on the committed fixture.
add_test(NAME test_spectre_sympl_volume
    COMMAND ${BOOZER_CHARTMAP_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_spectre_sympl_volume.py
        $<TARGET_FILE:simple.x>
        ${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_spectre_sympl_volume PROPERTIES
    LABELS "integration;python"
    PROCESSORS 2
    ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1"
    TIMEOUT 300)

# Prompt alpha losses agree between VMEC, GVEC and SPECTRE on the same QA field.
if(EXISTS "${SIMPLE_QA_PAIRED_LOSSES_DATA}/qa_samefield.h5")
    add_test(NAME test_qa_paired_losses
        COMMAND ${BOOZER_CHARTMAP_PYTHON}
            ${CMAKE_CURRENT_SOURCE_DIR}/test_qa_paired_losses.py
            $<TARGET_FILE:simple.x>
            ${SIMPLE_QA_PAIRED_LOSSES_DATA}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    set_tests_properties(test_qa_paired_losses PROPERTIES
        LABELS "slow;python"
        PROCESSORS 4
        ENVIRONMENT "OMP_NUM_THREADS=4;OPENBLAS_NUM_THREADS=1"
        TIMEOUT 900)
else()
    message(STATUS "QA paired-loss fixture not found in ${SIMPLE_QA_PAIRED_LOSSES_DATA}; skipping test_qa_paired_losses")
endif()

# SPECTRE construction-grid memory knob and axisymmetric phi auto-clamp (#442):
# the clamp triggers on axisymmetric tok2vol, peak RSS falls below the unclamped
# phi=32 build, and a coarse grid still reproduces the per-volume canonical chart.
add_test(NAME test_spectre_construction_grid
    COMMAND ${BOOZER_CHARTMAP_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_spectre_construction_grid.py
        $<TARGET_FILE:simple.x>
        ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_spectre_construction_grid PROPERTIES
    LABELS "integration;python"
    TIMEOUT 120)

# SPECTRE configuration rejection for multiple volumes; single-volume
# trapped/passing mirror classification and fixed-seed determinism.
add_test(NAME test_spectre_validation
    COMMAND ${BOOZER_CHARTMAP_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_spectre_validation.py
        $<TARGET_FILE:simple.x>
        ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
        $<TARGET_FILE:test_spectre_sympl_volume.x>
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_spectre_validation PROPERTIES
    LABELS "integration;python"
    TIMEOUT 300)

# Analytic chartmap of a knotted stellarator (axis winding 2, as in GVEC
# G-frame equilibria): orbits on the knot geometry over many field periods,
# continuous across period seams, reproducible with a fixed seed.
add_test(NAME test_knotted_chartmap
    COMMAND ${BOOZER_CHARTMAP_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_knotted_chartmap.py
        $<TARGET_FILE:simple.x>
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_knotted_chartmap PROPERTIES
    LABELS "integration;chartmap;python"
    TIMEOUT 120)

# Multi-volume SPECTRE alpha losses: accounting, interface crossings, mirror
# classification, fixed-seed reproducibility, RK45 against symplectic.
add_test(NAME test_spectre_losses
    COMMAND ${BOOZER_CHARTMAP_PYTHON}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_spectre_losses.py
        $<TARGET_FILE:simple.x>
        ${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_spectre_losses PROPERTIES
    LABELS "integration;spectre;python"
    TIMEOUT 300)

add_subdirectory(field_can)
add_subdirectory(magfie)

##################################################
# ORBIT NETCDF OUTPUT SYSTEM TEST
##################################################

# Build test executable
add_executable(test_orbit_netcdf_output.x test_orbit_netcdf_output.f90)
target_link_libraries(test_orbit_netcdf_output.x simple)

# Create symlink to wout.nc in example directory
set(orbit_netcdf_dir "${CMAKE_SOURCE_DIR}/examples/orbit_output_test")
include(${CMAKE_CURRENT_SOURCE_DIR}/ensure_orbit_wout_link.cmake)
simple_ensure_orbit_wout_link("${WOUT_FILE}" "${orbit_netcdf_dir}/wout.nc")

add_test(NAME test_orbit_wout_link_configuration
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_orbit_wout_link_configuration.py
        --cmake ${CMAKE_COMMAND}
        --helper ${CMAKE_CURRENT_SOURCE_DIR}/ensure_orbit_wout_link.cmake)
set_tests_properties(test_orbit_wout_link_configuration PROPERTIES
    LABELS "unit;cmake" TIMEOUT 60)

# System test: Run SIMPLE to generate orbits.nc, then verify
add_test(
    NAME orbit_netcdf_output
    COMMAND $<TARGET_FILE:simple.x>
    WORKING_DIRECTORY "${orbit_netcdf_dir}"
)
set_tests_properties(orbit_netcdf_output PROPERTIES
    FIXTURES_SETUP orbit_netcdf_data
    TIMEOUT 120
    LABELS "system;integration"
)

# Verification test: Check that orbits.nc is valid
add_test(
    NAME orbit_netcdf_verify
    COMMAND test_orbit_netcdf_output.x
    WORKING_DIRECTORY "${orbit_netcdf_dir}"
)
set_tests_properties(orbit_netcdf_verify PROPERTIES
    FIXTURES_REQUIRED orbit_netcdf_data
    TIMEOUT 30
    LABELS "system;integration"
)

##################################################
# NCSX GC Cash-Karp COMPARISON TEST (VMEC vs MEISS)
##################################################

add_test(
    NAME gc_ck_ncsx_vmec_vs_meiss
    COMMAND ${CMAKE_COMMAND} -E env python3
        ${CMAKE_SOURCE_DIR}/examples/compare_ncsx_meiss_vmec_ck.py
        ${CMAKE_BINARY_DIR}/test/ncsx_meiss_vmec_ck
)
set_tests_properties(gc_ck_ncsx_vmec_vs_meiss PROPERTIES
    TIMEOUT 600
    RESOURCE_GROUPS "mem_gb:7"
    LABELS "system;integration;plot;slow"
)

##################################################
# GOLDEN RECORD TESTS
##################################################

# Copy test cases to build directory for golden record tests
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/../golden_record/boozer
     DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/golden_record/test_cases/)
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/../golden_record/canonical
     DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/golden_record/test_cases/)

# Find all golden record test cases dynamically by scanning for simple.in files
file(GLOB GOLDEN_RECORD_CASES
    RELATIVE ${CMAKE_CURRENT_SOURCE_DIR}/../golden_record
    ${CMAKE_CURRENT_SOURCE_DIR}/../golden_record/*/simple.in
)

# Extract test case names (directory names)
set(GOLDEN_RECORD_TEST_CASES)
foreach(CASE_PATH ${GOLDEN_RECORD_CASES})
    get_filename_component(CASE_NAME ${CASE_PATH} DIRECTORY)
    list(APPEND GOLDEN_RECORD_TEST_CASES ${CASE_NAME})
endforeach()

if(GOLDEN_RECORD_TEST_CASES)
    message(STATUS "Golden record test cases found: ${GOLDEN_RECORD_TEST_CASES}")
else()
    message(WARNING "No golden record test cases found in test/golden_record/")
endif()

# Create golden record regression tests comparing against main branch
# These tests enforce strict numerical reproducibility - any change in output
# must be manually reviewed before merging to main.
#
# The GOLDEN_RECORD_SKIP_CASES env var is still honored by
# compare_golden_results.sh for future intentional-divergence bug fixes;
# pass it through ENVIRONMENT when needed.
# One fixture builds the main reference and downloads the shared test data,
# so the per-case tests below never race on the shared clone, build or files.
add_test(
    NAME golden_record_prepare
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/../golden_record/golden_record.sh main
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
)
set_tests_properties(golden_record_prepare PROPERTIES
    TIMEOUT 1200  # Initial main clone/build on CI
    LABELS "golden_record;regression"
    FIXTURES_SETUP golden_record_reference
    ENVIRONMENT "GOLDEN_RECORD_BASE_DIR=${CMAKE_CURRENT_BINARY_DIR}/golden_record;GOLDEN_RECORD_PREPARE_ONLY=1"
)

foreach(CASE ${GOLDEN_RECORD_TEST_CASES})
    add_test(
        NAME golden_record_${CASE}
        COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/../golden_record/golden_record.sh
            main ${CASE}
        WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
    )
    set_tests_properties(golden_record_${CASE} PROPERTIES
        TIMEOUT 1200
        LABELS "golden_record;regression"
        FIXTURES_REQUIRED golden_record_reference
        ENVIRONMENT "GOLDEN_RECORD_BASE_DIR=${CMAKE_CURRENT_BINARY_DIR}/golden_record;GOLDEN_RECORD_CUR_BUILD_DIR=${CMAKE_BINARY_DIR};GOLDEN_RECORD_RTOL=1.5e-7"
    )
    # Peak RSS rounded up in GiB; see docs/development/testing.rst.
    if(CASE STREQUAL "albert_coils")
        set_tests_properties(golden_record_${CASE} PROPERTIES
            RESOURCE_GROUPS "mem_gb:9")
    elseif(CASE STREQUAL "boozer_ncsx")
        set_tests_properties(golden_record_${CASE} PROPERTIES
            RESOURCE_GROUPS "mem_gb:8")
    elseif(CASE STREQUAL "meiss_coils")
        set_tests_properties(golden_record_${CASE} PROPERTIES
            RESOURCE_GROUPS "mem_gb:8")
    endif()
    if(CASE STREQUAL "collision")
        # Intentional stream/operator correction: preserve the run and timing;
        # analytic collision tests supply the physical distribution oracles.
        set_property(TEST golden_record_${CASE} APPEND PROPERTY ENVIRONMENT
            "GOLDEN_RECORD_STOCHASTIC_COLLISION=1")
    endif()
endforeach()

# Golden record sanity test: tests the comparison system itself
# This ensures the golden record comparison scripts are working correctly
add_test(
    NAME golden_record_sanity
    COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/../golden_record_sanity/test_golden_record_sanity_simple.sh
    WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../..
)
set_tests_properties(golden_record_sanity PROPERTIES
    TIMEOUT 60  # 1 minute for sanity checks
    LABELS "golden_record;regression"
)

add_test(NAME test_golden_build_directory
    COMMAND ${Python3_EXECUTABLE}
        ${CMAKE_CURRENT_SOURCE_DIR}/../golden_record_sanity/test_build_directory.py)
set_tests_properties(test_golden_build_directory PROPERTIES
    LABELS "unit;regression" TIMEOUT 30)

# Chartmap Meiss debug test (rho_convention, scaling)
add_executable(test_chartmap_meiss_debug.x test_chartmap_meiss_debug.f90)
target_link_libraries(test_chartmap_meiss_debug.x simple)

add_test(NAME test_chartmap_meiss_debug
    COMMAND test_chartmap_meiss_debug.x ${CMAKE_CURRENT_BINARY_DIR}/wout.chartmap.nc
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
set_tests_properties(test_chartmap_meiss_debug PROPERTIES
    LABELS "unit;chartmap"
    TIMEOUT 30
    FIXTURES_REQUIRED vmec_test_data)

add_executable(test_gc_field_extrapolation.x test_gc_field_extrapolation.f90)
target_link_libraries(test_gc_field_extrapolation.x simple)
add_test(NAME test_gc_field_extrapolation COMMAND test_gc_field_extrapolation.x)
set_tests_properties(test_gc_field_extrapolation PROPERTIES
    LABELS "unit;integrator" TIMEOUT 30 ENVIRONMENT "OMP_NUM_THREADS=1")

add_executable(test_orbit_systems_generated.x test_orbit_systems_generated.f90)
target_link_libraries(test_orbit_systems_generated.x simple)
add_test(NAME test_orbit_systems_generated COMMAND test_orbit_systems_generated.x)
set_tests_properties(test_orbit_systems_generated PROPERTIES
    LABELS "unit;integrator" TIMEOUT 30 ENVIRONMENT "OMP_NUM_THREADS=1")

add_executable(test_gc_gauss_endpoint.x test_gc_gauss_endpoint.f90)
target_link_libraries(test_gc_gauss_endpoint.x simple)
add_test(NAME test_gc_gauss_endpoint COMMAND test_gc_gauss_endpoint.x)
set_tests_properties(test_gc_gauss_endpoint PROPERTIES
    LABELS "unit;integrator;regression" TIMEOUT 30 ENVIRONMENT "OMP_NUM_THREADS=1")

# Concept-only Gauss2 full orbit: not part of libsimple and not selectable
# from simple.in. Built here so the generated-kernel proof chain stays executable.
set(FO_PROOF_DIR "${CMAKE_SOURCE_DIR}/concept/fo_symplectic_proof")
add_library(fo_gauss2_concept STATIC
    ${FO_PROOF_DIR}/generated/fo_kernel.f90
    ${FO_PROOF_DIR}/generated/fo_joint_kernel.f90
    ${FO_PROOF_DIR}/spectre_fo_gauss2.f90)
target_include_directories(fo_gauss2_concept PRIVATE ${FO_PROOF_DIR}/generated)
target_link_libraries(fo_gauss2_concept PUBLIC simple)
target_compile_options(fo_gauss2_concept PRIVATE ${SIMPLE_COMPILE_OPTIONS})

# Compare the concept implementation with the pinned handwritten predecessor.
file(READ "${FO_PROOF_DIR}/reference_gauss2.f90" FO_REFERENCE_SOURCE)
string(REPLACE "module spectre_fo_gauss2" "module reference_fo_gauss2"
    FO_REFERENCE_SOURCE "${FO_REFERENCE_SOURCE}")
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/reference_gauss2.f90" "${FO_REFERENCE_SOURCE}")
add_executable(test_fo_symplectic.x
    ${CMAKE_CURRENT_BINARY_DIR}/reference_gauss2.f90
    ${FO_PROOF_DIR}/generated_stepper.f90
    test_fo_symplectic.f90)
target_include_directories(test_fo_symplectic.x PRIVATE ${FO_PROOF_DIR}/generated)
target_link_libraries(test_fo_symplectic.x PRIVATE fo_gauss2_concept)
target_compile_options(test_fo_symplectic.x PRIVATE ${SIMPLE_COMPILE_OPTIONS})
set_target_properties(test_fo_symplectic.x PROPERTIES
    Fortran_MODULE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/fo_proof_modules)
add_test(NAME test_fo_symplectic COMMAND test_fo_symplectic.x
    ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
    ${CMAKE_CURRENT_SOURCE_DIR}/data/ncsx_freeboundary.h5 1000 1 -1 0 1e-12 64)
set_tests_properties(test_fo_symplectic PROPERTIES LABELS "integration" TIMEOUT 900)
# Schedule independent long energy orbits concurrently. Step-count-independent
# derivative and map checks run in the corresponding 1000-step tests.
function(add_fo_long_markers name field nsteps velocity)
    foreach(marker IN LISTS ARGN)
        add_test(NAME ${name}_marker${marker} COMMAND test_fo_symplectic.x
            ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
            ${field} ${nsteps} ${velocity} ${marker})
        set_tests_properties(${name}_marker${marker} PROPERTIES
            LABELS "slow;integration" TIMEOUT 14400
            PROCESSORS 1 ENVIRONMENT "OMP_NUM_THREADS=1")
    endforeach()
endfunction()
add_fo_long_markers(test_fo_symplectic_long
    ${CMAKE_CURRENT_SOURCE_DIR}/data/ncsx_freeboundary.h5 1000000 1
    0 1 2 9 20 21 120)

add_test(NAME test_fo_symplectic_resolved COMMAND test_fo_symplectic.x
    ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
    ${CMAKE_CURRENT_SOURCE_DIR}/data/ncsx_freeboundary.h5 1000 100 -1 0 1e-12 64)
set_tests_properties(test_fo_symplectic_resolved PROPERTIES
    LABELS "integration" TIMEOUT 900)
add_fo_long_markers(test_fo_symplectic_resolved_long
    ${CMAKE_CURRENT_SOURCE_DIR}/data/ncsx_freeboundary.h5 1000000 100 0 1 2)

add_test(NAME test_fo_symplectic_newton_boundary COMMAND test_fo_symplectic.x
    ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
    ${CMAKE_CURRENT_SOURCE_DIR}/data/ncsx_freeboundary.h5 1 failure)
set_tests_properties(test_fo_symplectic_newton_boundary PROPERTIES
    LABELS "integration" TIMEOUT 30)

set(SIMPLE_FORTSYM_BUILD "${CMAKE_SOURCE_DIR}/../fortsym/build" CACHE PATH
    "Existing FortSym build for the optional FO generator proof test")
if(EXISTS "${SIMPLE_FORTSYM_BUILD}/include/fortsym_fparse.mod")
    add_test(NAME test_fo_symplectic_generated COMMAND bash
        ${FO_PROOF_DIR}/gen/check_fo_generated.sh)
    set_tests_properties(test_fo_symplectic_generated PROPERTIES
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR} LABELS "proof;slow" TIMEOUT 1200
        ENVIRONMENT "FORTSYM_BUILD=${SIMPLE_FORTSYM_BUILD}")
endif()

# Second 3D stellarator already shipped with the pinned libneo dependency.
# Its provenance identifies SPECTRE's Nfp=5, Ntor=2 G3V3L3Fi case.
set(FO_SECOND_FIELD "${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5")
foreach(fo_suffix IN ITEMS second second_resolved)
    set(fo_velocity 1)
    if(fo_suffix MATCHES "resolved")
        set(fo_velocity 100)
    endif()
    set(fo_map_args -1 0 1e-12 64)
    add_test(NAME test_fo_symplectic_${fo_suffix} COMMAND test_fo_symplectic.x
        ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
        ${FO_SECOND_FIELD} 1000 ${fo_velocity} ${fo_map_args})
    set_tests_properties(test_fo_symplectic_${fo_suffix} PROPERTIES
        LABELS "integration" TIMEOUT 900)
    add_fo_long_markers(test_fo_symplectic_${fo_suffix}_long
        ${FO_SECOND_FIELD} 1000000 ${fo_velocity} 0 1 2)
endforeach()

# Same fictitious duration at successive resolutions; no hybrid switches.
foreach(fo_probe IN ITEMS base half quarter tight base_short captured)
    set(probe_marker 20)
    set(probe_steps 1000000)
    set(probe_factor 1)
    set(probe_tol 1e-12)
    if(fo_probe STREQUAL "half")
        set(probe_steps 2000000)
        set(probe_factor 0.5)
    elseif(fo_probe STREQUAL "quarter")
        set(probe_steps 4000000)
        set(probe_factor 0.25)
    elseif(fo_probe STREQUAL "tight")
        set(probe_steps 50000)
        set(probe_tol 1e-13)
    elseif(fo_probe STREQUAL "base_short")
        set(probe_steps 50000)
    elseif(fo_probe STREQUAL "captured")
        set(probe_marker 120)
        set(probe_factor 0.5)
    endif()
    add_test(NAME test_fo_gauss2_resolution_${fo_probe} COMMAND test_fo_symplectic.x
        ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
        ${CMAKE_CURRENT_SOURCE_DIR}/data/ncsx_freeboundary.h5
        ${probe_steps} 1 ${probe_marker} ${probe_factor} ${probe_tol})
    set_tests_properties(test_fo_gauss2_resolution_${fo_probe} PROPERTIES
        LABELS "regression;integration;slow" TIMEOUT 3600)
endforeach()

# Also retain the original proof's larger-velocity map oracle at base h.
add_test(NAME test_fo_gauss2_original_oracle COMMAND test_fo_symplectic.x
    ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
    ${CMAKE_CURRENT_SOURCE_DIR}/data/ncsx_freeboundary.h5 1000 100 -1 1 1e-12 64)
set_tests_properties(test_fo_gauss2_original_oracle PROPERTIES
    LABELS "integration" TIMEOUT 900)

# Fast checks compose 64 steps with the same strict defect/correspondence bounds.
# Retain every original 1000-step composition (and its energy checks) in slow.
foreach(fo_case IN ITEMS base resolved second second_resolved original_oracle)
    set(fo_name test_fo_symplectic)
    set(fo_field ${CMAKE_CURRENT_SOURCE_DIR}/data/ncsx_freeboundary.h5)
    set(fo_velocity 1)
    set(fo_factor 0)
    if(NOT fo_case STREQUAL "base")
        set(fo_name test_fo_symplectic_${fo_case})
    endif()
    if(fo_case MATCHES "second")
        set(fo_field ${FO_SECOND_FIELD})
    endif()
    if(fo_case MATCHES "resolved|original_oracle")
        set(fo_velocity 100)
    endif()
    if(fo_case STREQUAL "original_oracle")
        set(fo_name test_fo_gauss2_original_oracle)
        set(fo_factor 1)
    endif()
    add_test(NAME ${fo_name}_full COMMAND test_fo_symplectic.x
        ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
        ${fo_field} 1000 ${fo_velocity} -1 ${fo_factor})
    set_tests_properties(${fo_name}_full PROPERTIES
        LABELS "integration;slow" TIMEOUT 900
        PROCESSORS 1 ENVIRONMENT "OMP_NUM_THREADS=1")
endforeach()

# Same fictitious duration as the original P2 million-step larger-velocity run.
add_test(NAME test_fo_gauss2_resolution_large_matched_policy COMMAND test_fo_symplectic.x
    ${CMAKE_CURRENT_SOURCE_DIR}/data/tok2vol.h5
    ${CMAKE_CURRENT_SOURCE_DIR}/data/ncsx_freeboundary.h5 33333334 100 0 0)
set_tests_properties(test_fo_gauss2_resolution_large_matched_policy PROPERTIES
    LABELS "regression;integration;slow" TIMEOUT 3600)

# Gauss stages are too small to repay an OpenMP team. Run each serial orbit
# on one reserved core, also when CTest schedules independent tests together.
set(FO_STEPPER_TESTS test_fo_symplectic test_fo_symplectic_resolved
    test_fo_symplectic_newton_boundary test_fo_gauss2_original_oracle
    test_fo_gauss2_resolution_large_matched_policy)
foreach(fo_suffix IN ITEMS second second_resolved)
    list(APPEND FO_STEPPER_TESTS test_fo_symplectic_${fo_suffix})
endforeach()
foreach(fo_probe IN ITEMS base half quarter tight base_short captured)
    list(APPEND FO_STEPPER_TESTS test_fo_gauss2_resolution_${fo_probe})
endforeach()
set_tests_properties(${FO_STEPPER_TESTS} PROPERTIES
    PROCESSORS 1 ENVIRONMENT "OMP_NUM_THREADS=1")

# Reduced particle sets keep the per-marker invariants and non-vacuity checks.
# Full variants preserve every original particle, trace length and setup grid.
function(add_full_python_driver name timeout)
    if(TEST ${name})
        add_test(NAME ${name}_full COMMAND ${Python3_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/${name}.py ${ARGN} --full)
        set_tests_properties(${name}_full PROPERTIES
            LABELS "slow;integration;python" TIMEOUT ${timeout} PROCESSORS 2
            ENVIRONMENT "OMP_NUM_THREADS=2;OPENBLAS_NUM_THREADS=1"
            WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR})
    endif()
endfunction()
# Cold CI checkouts have no CTest cost history. Start the measured long drivers
# early instead of leaving their two-core reservations in an idle serial tail.
foreach(driver IN ITEMS test_class_scores_driver test_explicit_loss_detection
        test_axis_loss_consistency test_spectre_sympl_volume)
    if(TEST ${driver})
        set_tests_properties(${driver} PROPERTIES COST 100 PROCESSORS 2)
        set_property(TEST ${driver} APPEND PROPERTY ENVIRONMENT
            "OMP_NUM_THREADS=2" "OPENBLAS_NUM_THREADS=1")
    endif()
endforeach()

add_full_python_driver(test_axis_loss_consistency 1800
    $<TARGET_FILE:simple.x> ${WOUT_FILE})
add_full_python_driver(test_explicit_loss_detection 600
    $<TARGET_FILE:simple.x> ${WOUT_FILE})
add_full_python_driver(test_spectre_sympl_volume 300
    $<TARGET_FILE:simple.x> ${libneo_SOURCE_DIR}/test/spectre/data/spectre_test.h5)

add_subdirectory(
    "${CMAKE_SOURCE_DIR}/concept/fo_gc_derivations/D_canonical_switch"
    "${CMAKE_CURRENT_BINARY_DIR}/canonical_switch")
