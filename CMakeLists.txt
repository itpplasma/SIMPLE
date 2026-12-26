# CMakeLists files in this project can
# refer to the root source directory of the project as ${HELLO_SOURCE_DIR} and
# to the root binary directory of the project as ${HELLO_BINARY_DIR}.
cmake_minimum_required (VERSION 3.22)
set(CMAKE_DISABLE_IN_SOURCE_BUILD ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)
set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} ${CMAKE_SOURCE_DIR}/cmake)

project (SIMPLE LANGUAGES C Fortran)
include(${PROJECT_SOURCE_DIR}/cmake/ItpDeps.cmake)

# Optional: enable CGAL-based STL wall intersection support.
option(SIMPLE_ENABLE_CGAL "Enable CGAL STL wall intersection support" OFF)
if(SIMPLE_ENABLE_CGAL)
    enable_language(CXX)
endif()

# Get version from git describe (format: v1.5.2-42-g62fed6e[-dirty])
execute_process(
    COMMAND git describe --tags --dirty --always
    WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    OUTPUT_VARIABLE SIMPLE_VERSION
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
)
if(NOT SIMPLE_VERSION)
    set(SIMPLE_VERSION "unknown")
endif()
message(STATUS "SIMPLE version: ${SIMPLE_VERSION}")


add_compile_options(-g)

# Compiler-specific flags
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-fbacktrace>)
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-traceback>)
    # Keep denormals and IEEE division semantics for numerical robustness.
    # Needed across SIMPLE and Fortran dependencies (e.g., libneo ODE integrators).
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-Mnoflushz>)
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-Kieee>)
    # Dependencies built without -mp would keep local arrays in static memory,
    # which OpenMP threads share.
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-Mrecursive>)
    # Automatic arrays otherwise come from the heap, in OpenACC builds from the
    # locked managed-memory pool of the GPU runtime, at every field evaluation.
    add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-Mstack_arrays>)
endif()

option(SIMPLE_DETERMINISTIC_FP "Disable fast-math for reproducible floating-point" OFF)

# Link-time optimisation lets the field evaluation inline across SIMPLE, libneo
# and fortnum (about 10 % per orbit step) at about three times the build CPU
# time, since every test executable is optimised at link time. Production Fast
# builds get it; deterministic builds, which the tests and CI use, do not. Set
# before the dependencies are fetched so that their targets inherit it.
option(SIMPLE_ENABLE_LTO "Link-time optimisation in GNU Fast builds" ON)
if(SIMPLE_ENABLE_LTO AND NOT SIMPLE_DETERMINISTIC_FP
        AND CMAKE_BUILD_TYPE MATCHES Fast AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    include(CheckIPOSupported)
    check_ipo_supported(RESULT SIMPLE_IPO_SUPPORTED OUTPUT _ipo_output
        LANGUAGES C Fortran)
    if(SIMPLE_IPO_SUPPORTED)
        set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
    else()
        message(STATUS "Link-time optimisation not available: ${_ipo_output}")
    endif()
endif()

# Disable executable stack for security (trampolines/closures create execstack)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    # Apple's linker doesn't support -z,noexecstack (uses different security model)
    if(NOT APPLE)
        add_link_options(-Wl,-z,noexecstack)
    endif()
endif()

# Note: Trampoline warnings are applied per-target to SIMPLE code only,
# not globally, to avoid affecting subprojects like fortplot

set	(CMAKE_LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
set (CMAKE_Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/include)

set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
	Release Debug Profile Fast
)

if (NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release CACHE
	STRING "Choose the type of build." FORCE)
endif()

option(ENABLE_PYTHON_INTERFACE "Enables the Python-Wrapper." ON)
option(SIMPLE_TESTING "Enable testing." ON)
option(ENABLE_OPENMP "Enable OpenMP compiler flags." ON)
option(ENABLE_COVERAGE "Enable GNU code coverage analysis" OFF)
option(SIMPLE_ENABLE_PYTHON_TOOLS "Enable Python helpers (tests/data generation)" ON)
option(SIMPLE_ENABLE_OPENACC "Enable OpenACC offload (NVHPC only)" OFF)
option(SIMPLE_ENABLE_CUDA
    "Build direct-CUDA guiding-center kernels" OFF)
option(SIMPLE_ENABLE_METAL "Trace on the GPU of a Mac (macOS 26 or newer)" OFF)
if(SIMPLE_ENABLE_METAL AND (NOT APPLE OR SIMPLE_ENABLE_CUDA))
    message(FATAL_ERROR "SIMPLE_ENABLE_METAL needs macOS and excludes SIMPLE_ENABLE_CUDA")
endif()
option(SIMPLE_ENABLE_DEBUG_OUTPUT "Enable debug output in hot loops" OFF)
option(SIMPLE_ENABLE_MPI "Distribute particles over MPI ranks" OFF)
option(SIMPLE_ENABLE_VMECPP "Enable direct VMEC++ input-file geometry" OFF)

if(SIMPLE_ENABLE_VMECPP)
    # VMEC++ installs no C++ headers and exports no CMake package, so it is
    # built from source here. The ISO C adapter itself lives in SIMPLE
    # (src/field/vmecpp_c_api); upstream maintains only the C++ API.
    enable_language(CXX)
    include(FetchContent)
    set(VMECPP_GIT_REPOSITORY "https://github.com/proximafusion/vmecpp.git"
        CACHE STRING "VMEC++ source repository")
    # Pinned, not a branch: the geometry layer this adapter calls must match.
    set(VMECPP_GIT_TAG "0bd147f270a43f3fe52d0aac8049dce97d76668f"
        CACHE STRING "VMEC++ commit to build against")

    # Building a second x86-64-v3 copy of the whole core doubles build time and
    # buys SIMPLE nothing: the adapter is not on a hot loop.
    set(VMECPP_HWCAPS_DISPATCH OFF CACHE BOOL
        "Build the x86-64-v3 VMEC++ core variant" FORCE)

    # VMEC++ takes its optimization from CMAKE_CXX_FLAGS_<CONFIG>. SIMPLE's
    # Fast configuration defines no C++ flags, which would build the solver
    # unoptimized; give it the Release ones.
    if(NOT CMAKE_CXX_FLAGS_FAST)
        set(CMAKE_CXX_FLAGS_FAST "-O3 -DNDEBUG" CACHE STRING
            "C++ flags used by the Fast build type" FORCE)
    endif()

    FetchContent_Declare(vmecpp
        GIT_REPOSITORY ${VMECPP_GIT_REPOSITORY}
        GIT_TAG ${VMECPP_GIT_TAG}
        GIT_SHALLOW FALSE
    )
    FetchContent_MakeAvailable(vmecpp)

    # vmecpp_core carries no PUBLIC include directories: VMEC++ sets its own
    # include paths with directory-scoped include_directories(), which do not
    # propagate outside its subtree. Collect them here for the adapter target.
    FetchContent_GetProperties(eigen)
    FetchContent_GetProperties(abseil-cpp)
    FetchContent_GetProperties(abscab-cpp)
    set(VMECPP_ADAPTER_INCLUDE_DIRS
        ${vmecpp_SOURCE_DIR}/src/vmecpp/cpp
        ${eigen_SOURCE_DIR}
        ${abseil-cpp_SOURCE_DIR}
        ${abscab-cpp_SOURCE_DIR}
    )

    # VMEC++ pins Eigen's alignment so that cores built for different -march
    # settings stay interchangeable. These are ABI-affecting: an adapter built
    # without them mismatches Eigen::aligned_allocator and corrupts the heap
    # when it destroys a VMEC++ object. They are set by add_compile_definitions()
    # in the VMEC++ directory scope, which does not reach SIMPLE's targets.
    set(VMECPP_ADAPTER_COMPILE_DEFINITIONS
        EIGEN_MAX_ALIGN_BYTES=32
        EIGEN_MAX_STATIC_ALIGN_BYTES=32
    )

    # VMEC++ ships matching input and wout files for its own tests; use them
    # for the parity tests unless a site points somewhere else.
    set(VMECPP_TEST_DATA_DIR "${vmecpp_SOURCE_DIR}/src/vmecpp/cpp/vmecpp/test_data"
        CACHE PATH "Directory containing matching VMEC++ input and wout test data")
endif()

if(SIMPLE_ENABLE_CUDA)
    # CUDA 12 no longer provides a useful default for the Turing-and-newer
    # devices used by the native path. Keep the public build to one switch,
    # while allowing a site to override this cache value for another GPU.
    set(CMAKE_CUDA_ARCHITECTURES 75 CACHE STRING
        "CUDA architectures for native SIMPLE kernels")
    enable_language(CXX)
    include(CheckLanguage)
    check_language(CUDA)
    if(NOT CMAKE_CUDA_COMPILER)
        message(FATAL_ERROR "SIMPLE_ENABLE_CUDA requires a CUDA compiler")
    endif()
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)

    # Create this target before project-wide Fortran link dependencies are
    # introduced below. The standalone C ABI is intentionally usable by the
    # Landreman Python harness without pulling NetCDF/HDF5 or SIMPLE itself;
    # the related loss-threshold protocol is described at
    # https://arxiv.org/abs/2606.19523.
    add_library(simple_cuda_firm_rk54 SHARED
        src/simple_cuda_firm_rk54.cu
        src/simple_cuda_firm_rk54.h)
    target_include_directories(simple_cuda_firm_rk54 PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/src)
    target_link_libraries(simple_cuda_firm_rk54 PUBLIC CUDA::cudart)
    # nvcc's host compiler builds and links this library, not the C++ compiler.
    target_link_options(simple_cuda_firm_rk54 PRIVATE -fopenmp)
    target_compile_options(simple_cuda_firm_rk54 PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:-O3;--generate-line-info;--extra-device-vectorization;-Xptxas=-v;-Xcompiler=-fopenmp>)
    set_target_properties(simple_cuda_firm_rk54 PROPERTIES
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON
        CUDA_SEPARABLE_COMPILATION OFF
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

    add_library(simple_cuda_euler STATIC
        src/simple_cuda_euler.cu
        src/simple_cuda_euler.h
        src/bspline_form.h
        src/spline_field.h
        src/generated/cuda_euler1_boozer.cuh
        src/generated/cuda_rates_boozer.cuh
        src/generated/cuda_rates_flux.cuh
        src/generated/quintic.h
        src/device_vector.h)
    target_include_directories(simple_cuda_euler PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/src)
    target_link_libraries(simple_cuda_euler PUBLIC CUDA::cudart)
    target_compile_options(simple_cuda_euler PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:-O3;--generate-line-info;-Xptxas=-v;-Xcompiler=-fopenmp>)
    set_target_properties(simple_cuda_euler PROPERTIES
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON
        CUDA_SEPARABLE_COMPILATION OFF
        POSITION_INDEPENDENT_CODE ON)

    add_library(orbit_cuda STATIC
        src/orbit_cuda.cu
        src/orbit_device.h
        src/generated/orbit_shared_steps.h
        src/generated/orbit_gc_steps.h
        src/generated/orbit_fo_steps.h)
    target_link_libraries(orbit_cuda PUBLIC CUDA::cudart)
    target_compile_options(orbit_cuda PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:-O3>)
    set_target_properties(orbit_cuda PROPERTIES
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON
        CUDA_SEPARABLE_COMPILATION OFF
        POSITION_INDEPENDENT_CODE ON)

    add_library(simple_cuda_native_rk54 SHARED
        src/simple_cuda_native_rk54.cu
        src/simple_cuda_native_rk54.h)
    target_include_directories(simple_cuda_native_rk54 PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/src)
    target_link_libraries(simple_cuda_native_rk54 PUBLIC CUDA::cudart)
    target_compile_options(simple_cuda_native_rk54 PRIVATE
        $<$<COMPILE_LANGUAGE:CUDA>:-O3;--generate-line-info;--extra-device-vectorization;-Xptxas=-v>)
    set_target_properties(simple_cuda_native_rk54 PROPERTIES
        CUDA_STANDARD 17
        CUDA_STANDARD_REQUIRED ON
        CUDA_SEPARABLE_COMPILATION OFF
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
endif()

if(SIMPLE_DETERMINISTIC_FP)
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()

if(SIMPLE_ENABLE_DEBUG_OUTPUT)
    add_compile_definitions(SIMPLE_ENABLE_DEBUG_OUTPUT)
endif()

if(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    # NVHPC/nvfortran: disable all Python integration/tools by default.
    if(ENABLE_PYTHON_INTERFACE)
        message(STATUS "Python interface disabled for NVHPC compiler")
    endif()
    set(ENABLE_PYTHON_INTERFACE OFF CACHE BOOL "Enables the Python-Wrapper." FORCE)
    if(SIMPLE_ENABLE_PYTHON_TOOLS)
        message(STATUS "Python tools disabled for NVHPC compiler")
    endif()
    set(SIMPLE_ENABLE_PYTHON_TOOLS OFF CACHE BOOL
        "Enable Python helpers (tests/data generation)" FORCE)
    add_compile_definitions(SIMPLE_NVHPC)

    if(SIMPLE_ENABLE_OPENACC)
        # Memory model for OpenACC. "managed" is supported by the standard
        # cluster GPUs. "unified" additionally covers module/static data but
        # needs an HMM-capable driver and is an explicit override.
        set(SIMPLE_OPENACC_MEM "managed" CACHE STRING
            "OpenACC memory model: managed|unified|separate")
        set(SIMPLE_OPENACC_GPU_ARCH "ccnative" CACHE STRING
            "NVHPC OpenACC GPU architecture (for example ccnative or cc75)")
        # Use libneo's spelling of the memory model: legacy -gpu=managed before
        # NVHPC 24, mem:managed after. Mixing the spellings across linked
        # targets causes illegal-address failures at runtime.
        if(SIMPLE_OPENACC_MEM STREQUAL "managed" AND
           CMAKE_Fortran_COMPILER_VERSION VERSION_LESS "24.0")
            set(_simple_openacc_mem_option "managed")
        else()
            set(_simple_openacc_mem_option "mem:${SIMPLE_OPENACC_MEM}")
        endif()
        message(STATUS "OpenACC enabled for NVHPC compiler (arch:${SIMPLE_OPENACC_GPU_ARCH}, mem:${SIMPLE_OPENACC_MEM})")
        set(SIMPLE_OPENACC_GPU_FLAG
            "-gpu=${SIMPLE_OPENACC_GPU_ARCH},${_simple_openacc_mem_option}")
        set(ENABLE_OPENACC ON CACHE BOOL "Enable OpenACC compiler flags." FORCE)
        set(LIBNEO_OPENACC_MEM "${SIMPLE_OPENACC_MEM}" CACHE STRING
            "OpenACC memory model for libneo" FORCE)
        set(FORTNUM_GPU_BACKEND OPENACC CACHE STRING
            "GPU backend for Fortnum" FORCE)
        # Every target, libneo's included, must share one memory model: a
        # module compiled without it maps its data differently on the device.
        add_compile_options(
            $<$<COMPILE_LANGUAGE:Fortran>:-acc>
            $<$<COMPILE_LANGUAGE:Fortran>:${SIMPLE_OPENACC_GPU_FLAG}>
            $<$<COMPILE_LANGUAGE:C>:-acc>
        )
        add_link_options(
            -acc ${SIMPLE_OPENACC_GPU_FLAG}
        )
    endif()
endif()

set(CMAKE_MACOSX_RPATH 1)

if(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    # Use NVHPC-provided BLAS/LAPACK to avoid pulling in libgomp via system OpenBLAS.
    get_filename_component(_nvhpc_bin_dir "${CMAKE_Fortran_COMPILER}" DIRECTORY)
    get_filename_component(_nvhpc_compilers_dir "${_nvhpc_bin_dir}/.." REALPATH)
    set(_nvhpc_lib_dir "${_nvhpc_compilers_dir}/lib")

    find_library(NVHPC_BLAS_LIBRARY
        NAMES blas_lp64
        PATHS "${_nvhpc_lib_dir}"
        NO_DEFAULT_PATH
        REQUIRED
    )
    find_library(NVHPC_LAPACK_LIBRARY
        NAMES lapack_lp64
        PATHS "${_nvhpc_lib_dir}"
        NO_DEFAULT_PATH
        REQUIRED
    )

    if(NOT TARGET BLAS::BLAS)
        add_library(BLAS::BLAS INTERFACE IMPORTED)
    endif()
    set_target_properties(BLAS::BLAS PROPERTIES
        INTERFACE_LINK_LIBRARIES "${NVHPC_BLAS_LIBRARY}"
    )

    if(NOT TARGET LAPACK::LAPACK)
        add_library(LAPACK::LAPACK INTERFACE IMPORTED)
    endif()
    set_target_properties(LAPACK::LAPACK PROPERTIES
        INTERFACE_LINK_LIBRARIES "${NVHPC_LAPACK_LIBRARY}"
    )
else()
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU" AND UNIX AND NOT APPLE AND NOT DEFINED BLA_VENDOR)
        find_package(PkgConfig QUIET)
        if(PKG_CONFIG_FOUND)
            pkg_check_modules(OPENBLAS QUIET openblas)
            if(OPENBLAS_FOUND)
                set(BLA_VENDOR OpenBLAS)
                message(STATUS "Preferring OpenBLAS for BLAS/LAPACK on GNU/Linux")
            endif()
        endif()
    endif()
    find_package(BLAS REQUIRED)
    find_package(LAPACK REQUIRED)
endif()

if(SIMPLE_DETERMINISTIC_FP)
    set(LIBNEO_DETERMINISTIC_FP ON CACHE BOOL
        "Use deterministic floating-point options in libneo" FORCE)
endif()

# SIMPLE_ENABLE_OPENACC is the authoritative switch.  Otherwise libneo
# enables OpenACC automatically for nvfortran, even for CPU builds and for
# SIMPLE's native CUDA path.  That legacy interpolation path is not used by
# SIMPLE's CUDA kernels and fails with some current NVHPC releases.
if(NOT SIMPLE_ENABLE_OPENACC)
    set(ENABLE_OPENACC OFF CACHE BOOL
        "Disable libneo OpenACC when SIMPLE does not enable OpenACC" FORCE)
endif()

set(_dependency_versions_file "${CMAKE_CURRENT_SOURCE_DIR}/cmake/dependency_versions.json")
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
    "${_dependency_versions_file}")
file(READ "${_dependency_versions_file}" _dependency_versions)
foreach(_dependency IN ITEMS libneo fortio fortnum fortplot)
    string(JSON _simple_${_dependency}_ref GET "${_dependency_versions}" ${_dependency})
endforeach()

# fortnum provides the root finder, the ODE integrators behind the explicit
# integmodes, and the allocation-free GPU RK5(4) device integrator used by
# SIMPLE. Added before libneo, so this pin is built even when libneo asks for
# another fortnum (which ItpDeps then reports).
itp_add_dependency(fortnum REF ${_simple_fortnum_ref}
    GIT_REPOSITORY https://github.com/lazy-fortran/fortnum.git
    TARGET fortnum)

# Added before libneo, whose dependencies may ask for fortplot as well. SIMPLE
# uses the native plotting API and does not need the fortarray adapter.
if(NOT CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    itp_add_dependency(fortplot REF ${_simple_fortplot_ref}
        GIT_REPOSITORY https://github.com/lazy-fortran/fortplot.git
        TARGET fortplot
        OPTIONS "FORTPLOT_BUILD_FORTARRAY_ADAPTER OFF")
endif()

# fortio before libneo: wout files written by netCDF4-python need the dense
# HDF5 link reader of 0d745aa, and libneo still pins an older fortio.
itp_add_dependency(fortio REF ${_simple_fortio_ref}
    GIT_REPOSITORY https://github.com/lazy-fortran/fortio.git
    TARGET fortio)

itp_add_dependency(libneo REF ${_simple_libneo_ref} TARGET LIBNEO::neo)
FetchContent_GetProperties(libneo)
# ItpDeps builds only linked dependency targets; SIMPLE's Python tests also
# import libneo's f2py extension.
if(TARGET _efit_to_boozer)
    set_target_properties(_efit_to_boozer PROPERTIES EXCLUDE_FROM_ALL FALSE)
endif()

# NetCDF and HDF5 files go through Fortio; no NetCDF or HDF5 library is linked.
link_libraries(fortio::fortio)

# CGAL (optional, for STL wall intersections). Header-only: an installed CGAL
# >= 5.6 is used as is; otherwise 6.0.1 is fetched, pinned by hash, so a
# download failure cannot hit hosts that have CGAL.
if(SIMPLE_ENABLE_CGAL)
    # CGAL requires Boost headers
    find_package(Boost REQUIRED)
    message(STATUS "Boost found: ${Boost_VERSION}")

    find_path(CGAL_INCLUDE_DIR CGAL/version.h)
    set(_cgal_version "")
    if(CGAL_INCLUDE_DIR)
        file(STRINGS "${CGAL_INCLUDE_DIR}/CGAL/version.h" _cgal_version_line
             REGEX "^#define CGAL_VERSION ")
        string(REGEX MATCH "[0-9]+\\.[0-9]+(\\.[0-9]+)?" _cgal_version
               "${_cgal_version_line}")
    endif()
    if(_cgal_version AND _cgal_version VERSION_GREATER_EQUAL 5.6)
        message(STATUS "CGAL enabled from ${CGAL_INCLUDE_DIR}: ${_cgal_version} (header-only)")
    else()
        include(FetchContent)
        FetchContent_Declare(
            cgal
            URL https://github.com/CGAL/cgal/releases/download/v6.0.1/CGAL-6.0.1.tar.xz
            URL_HASH SHA256=0acdfbf317c556630dd526f3253780f29b6ec9713ee92903e81b5c93c0f59b7f
            DOWNLOAD_EXTRACT_TIMESTAMP TRUE
        )
        FetchContent_GetProperties(cgal)
        if(NOT cgal_POPULATED)
            FetchContent_Populate(cgal)
        endif()
        set(CGAL_INCLUDE_DIR "${cgal_SOURCE_DIR}/include" CACHE PATH "CGAL headers" FORCE)
        message(STATUS "CGAL enabled via FetchContent: 6.0.1 (header-only)")
    endif()
    message(STATUS "CGAL include dir: ${CGAL_INCLUDE_DIR}")
    add_compile_definitions(SIMPLE_ENABLE_CGAL)
else()
    message(STATUS "CGAL disabled (SIMPLE_ENABLE_CGAL=OFF)")
endif()

# Diagnostic plotting uses fortplot (disabled for nvfortran due to compatibility issues)
if(NOT CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    add_compile_definitions(USE_FORTPLOT)
else()
    message(STATUS "Fortplot disabled for NVHPC compiler (compatibility issues)")
endif()

if (SIMPLE_TESTING)
    message(STATUS "Unit Tests enabled!")
endif()

message(STATUS "CMake build type: " ${CMAKE_BUILD_TYPE})

# Compiler-specific flags (not applied to subprojects)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    set(SIMPLE_COMPILE_OPTIONS
        -Wall -Wextra -fPIC -g
        $<$<COMPILE_LANGUAGE:Fortran>:-cpp>
        $<$<COMPILE_LANGUAGE:Fortran>:-Wimplicit-interface>
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-external-argument-mismatch>
        $<$<COMPILE_LANGUAGE:Fortran>:-fmax-errors=5>
        $<$<COMPILE_LANGUAGE:Fortran>:-Wno-unused-dummy-argument>
        $<$<COMPILE_LANGUAGE:Fortran>:-ffree-line-length-132>
        $<$<COMPILE_LANGUAGE:Fortran>:-Werror=line-truncation>
        $<$<COMPILE_LANGUAGE:Fortran>:-fbacktrace>
    )
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    set(SIMPLE_COMPILE_OPTIONS
        -fPIC -g
        $<$<COMPILE_LANGUAGE:Fortran>:-Mpreprocess>
        # Avoid flush-to-zero altering numerics (notably chartmap/Meiss ODE integration).
        $<$<COMPILE_LANGUAGE:Fortran>:-Mnoflushz>
        # Use IEEE division semantics for numerical robustness.
        $<$<COMPILE_LANGUAGE:Fortran>:-Kieee>
        $<$<COMPILE_LANGUAGE:Fortran>:-traceback>
    )
else()
    set(SIMPLE_COMPILE_OPTIONS -fPIC -g)
endif()

if (ENABLE_OPENMP)
	# add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-fopenmp>)
	# add_link_options(-fopenmp)
    find_package(OpenMP REQUIRED)
    link_libraries(OpenMP::OpenMP_Fortran)
    if(SIMPLE_ENABLE_CGAL)
        # CGAL selects the C++ linker, which also needs the OpenMP driver flags.
        link_libraries(OpenMP::OpenMP_CXX)
        separate_arguments(SIMPLE_OPENMP_LINK_FLAGS NATIVE_COMMAND "${OpenMP_CXX_FLAGS}")
        foreach(flag IN LISTS SIMPLE_OPENMP_LINK_FLAGS)
            add_link_options("$<$<LINK_LANGUAGE:CXX>:${flag}>")
        endforeach()
        if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU" AND NOT APPLE)
            # GCC appends offload registration objects after the OpenMP library.
            add_link_options("$<$<LINK_LANGUAGE:CXX>:-Wl,--no-as-needed>")
        endif()
    endif()
endif()

# Coverage analysis uses the selected build profile, including normal Fast builds.
if (ENABLE_COVERAGE)
    if (CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        message(STATUS "Coverage analysis enabled for ${CMAKE_BUILD_TYPE} build")

        # Create interface library for coverage flags to scope them to specific targets
        add_library(coverage_flags INTERFACE)
        # OpenMP workers must not race when updating gcov counters.
        target_compile_options(coverage_flags INTERFACE
            --coverage -fprofile-arcs -ftest-coverage -fprofile-update=atomic)
        target_link_options(coverage_flags INTERFACE --coverage -lgcov)
        # Apply to SIMPLE targets declared below, after external dependencies.
        # Coverage must not depend on Debug-only initialization/trap options.
        link_libraries(coverage_flags)

        # Add custom target for coverage data generation
        find_program(LCOV_PATH lcov)
        if(LCOV_PATH)
            add_custom_target(coverage
                COMMAND ${CMAKE_COMMAND} -E echo "Generating coverage data..."
                COMMAND ${LCOV_PATH} --capture --directory ${CMAKE_BINARY_DIR} --output-file coverage.info
                    --rc branch_coverage=1
                    --ignore-errors inconsistent
                    --ignore-errors mismatch
                    --ignore-errors unused
                COMMAND ${LCOV_PATH} --remove coverage.info
                    "*/libneo/*"
                    "*/test/*"
                    "/usr/*"
                    --output-file coverage_filtered.info
                    --rc branch_coverage=1
                    --ignore-errors mismatch
                    --ignore-errors unused
                WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
                COMMENT "Generating code coverage report"
                VERBATIM
            )
        else()
            message(WARNING "lcov not found - coverage target will not be available")
        endif()
    else()
        message(FATAL_ERROR "Coverage analysis requires GNU Fortran")
    endif()
endif()

if (CMAKE_BUILD_TYPE MATCHES Debug)
	add_compile_options(-O0 -ggdb -fno-omit-frame-pointer -fno-inline)
	add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-C>)
	add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-ffpe-trap=invalid,zero,overflow>)
	add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-fbounds-check>)
	add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-fcheck=all,no-array-temps>)
	add_compile_options($<$<COMPILE_LANGUAGE:Fortran>:-finit-real=nan>)
elseif (CMAKE_BUILD_TYPE MATCHES Profile)
	add_compile_options(-Og -pg)
	add_link_options(-pg)
elseif (CMAKE_BUILD_TYPE MATCHES "Release|Fast")
	# Common optimization flags for Release and Fast builds
	if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
		if(SIMPLE_DETERMINISTIC_FP)
			# Deterministic floating-point: no fast-math, strict contract
			list(APPEND SIMPLE_COMPILE_OPTIONS -O3 -ffp-contract=off -funroll-loops)
			message(STATUS "Deterministic FP mode: disabled fast-math for reproducibility")
		else()
			list(APPEND SIMPLE_COMPILE_OPTIONS -O3 -ffast-math -ffp-contract=fast -funroll-loops)
		endif()

		# Architecture-specific flags for GNU
		if (CMAKE_HOST_SYSTEM_PROCESSOR MATCHES "aarch64|arm64|ARM64")
			# ARM processors (e.g., Apple Silicon): gfortran doesn't support -march=native
			# Use -mcpu=native instead for ARM
			list(APPEND SIMPLE_COMPILE_OPTIONS -mcpu=native)
		elseif (CMAKE_BUILD_TYPE MATCHES Fast)
			# Fast mode on x86: use native architecture
			list(APPEND SIMPLE_COMPILE_OPTIONS -march=native -mtune=native)
		else()
			# Release on x86-64: use v2 baseline for broad compatibility
			list(APPEND SIMPLE_COMPILE_OPTIONS -march=x86-64-v2 -mtune=native)
		endif()
	elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
		# NVHPC optimization flags
		if(SIMPLE_DETERMINISTIC_FP)
			# Deterministic floating-point: no fast-math, strict IEEE
			list(APPEND SIMPLE_COMPILE_OPTIONS -O3)
			message(STATUS "Deterministic FP mode: disabled fast-math for reproducibility (NVHPC)")
		else()
			list(APPEND SIMPLE_COMPILE_OPTIONS -fast -O3 -Mfprelaxed)
		endif()
	else()
		list(APPEND SIMPLE_COMPILE_OPTIONS -O3)
	endif()
elseif (CMAKE_BUILD_TYPE MATCHES Debug)
	if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
		list(APPEND SIMPLE_COMPILE_OPTIONS -O0 -ggdb -fno-omit-frame-pointer -fno-inline)
		list(APPEND SIMPLE_COMPILE_OPTIONS $<$<COMPILE_LANGUAGE:Fortran>:-C>)
		list(APPEND SIMPLE_COMPILE_OPTIONS $<$<COMPILE_LANGUAGE:Fortran>:-ffpe-trap=invalid,zero,overflow>)
		list(APPEND SIMPLE_COMPILE_OPTIONS $<$<COMPILE_LANGUAGE:Fortran>:-fbounds-check>)
		list(APPEND SIMPLE_COMPILE_OPTIONS $<$<COMPILE_LANGUAGE:Fortran>:-fcheck=all,no-array-temps>)
		list(APPEND SIMPLE_COMPILE_OPTIONS $<$<COMPILE_LANGUAGE:Fortran>:-finit-real=nan>)
	elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
		list(APPEND SIMPLE_COMPILE_OPTIONS -O0 -g -Mbounds -Mchkptr)
	else()
		list(APPEND SIMPLE_COMPILE_OPTIONS -O0 -g)
	endif()
elseif (CMAKE_BUILD_TYPE MATCHES Profile)
	if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
		list(APPEND SIMPLE_COMPILE_OPTIONS -O2 -p)
	elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
		list(APPEND SIMPLE_COMPILE_OPTIONS -O2 -Mprof=ccff)
	else()
		list(APPEND SIMPLE_COMPILE_OPTIONS -O2)
	endif()
else()
    message(FATAL_ERROR "Unknown build type: ${CMAKE_BUILD_TYPE}")
endif()

# CMake has no flags for the custom Fast build type, so fortnum and its runtime
# would build without optimisation. Their own -fno-fast-math stays in force.
if(CMAKE_BUILD_TYPE MATCHES Fast AND CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
	if(CMAKE_HOST_SYSTEM_PROCESSOR MATCHES "aarch64|arm64|ARM64")
		set(_fortnum_fast_options -O3 -mcpu=native)
	else()
		set(_fortnum_fast_options -O3 -march=native -mtune=native)
	endif()
	foreach(_target IN ITEMS fortnum fortgen_runtime)
		if(TARGET ${_target})
			target_compile_options(${_target} PRIVATE
				$<$<COMPILE_LANGUAGE:Fortran>:${_fortnum_fast_options}>)
		endif()
	endforeach()
endif()

# Trampoline error flags will be applied per-target to avoid affecting subprojects

add_subdirectory(src)
include_directories("${CMAKE_BINARY_DIR}/src")

add_executable (simple.x
	app/simple.f90
)

# Add diagnostic executables
add_executable(diag_meiss.x
    app/simple_diag_meiss.f90
)

add_executable(diag_albert.x
    app/simple_diag_albert.f90
)

add_executable(diag_orbit.x
    app/simple_diag_orbit.f90
)

add_executable(diag_traj.x
    app/simple_diag_traj.f90
)

# Apply SIMPLE-specific compile options to executable
target_compile_options(simple.x PRIVATE ${SIMPLE_COMPILE_OPTIONS})

# Apply trampoline error flags only to SIMPLE executable (not subprojects like fortplot)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(simple.x PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wtrampolines>
        $<$<COMPILE_LANGUAGE:Fortran>:-Werror=trampolines>
    )
endif()

target_link_libraries(simple.x PRIVATE simple)
set_target_properties(simple.x PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# Configure diagnostic executables
# Apply SIMPLE-specific compile options to diagnostic executables
target_compile_options(diag_meiss.x PRIVATE ${SIMPLE_COMPILE_OPTIONS})
target_compile_options(diag_albert.x PRIVATE ${SIMPLE_COMPILE_OPTIONS})
target_compile_options(diag_orbit.x PRIVATE ${SIMPLE_COMPILE_OPTIONS})
target_compile_options(diag_traj.x PRIVATE ${SIMPLE_COMPILE_OPTIONS})

# Apply trampoline error flags only to SIMPLE executable (not subprojects like fortplot)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(diag_meiss.x PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wtrampolines>
        $<$<COMPILE_LANGUAGE:Fortran>:-Werror=trampolines>
    )
    target_compile_options(diag_albert.x PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wtrampolines>
        $<$<COMPILE_LANGUAGE:Fortran>:-Werror=trampolines>
    )
    target_compile_options(diag_orbit.x PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wtrampolines>
        $<$<COMPILE_LANGUAGE:Fortran>:-Werror=trampolines>
    )
endif()

target_link_libraries(diag_meiss.x PRIVATE simple)
target_link_libraries(diag_albert.x PRIVATE simple)
target_link_libraries(diag_orbit.x PRIVATE simple)
target_link_libraries(diag_traj.x PRIVATE simple)
set_target_properties(diag_traj.x PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
set_target_properties(diag_meiss.x PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
set_target_properties(diag_albert.x PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})
set_target_properties(diag_orbit.x PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# Boozer chartmap export tool
add_executable(export_boozer_chartmap.x
    app/export_boozer_chartmap.f90
)
target_compile_options(export_boozer_chartmap.x PRIVATE ${SIMPLE_COMPILE_OPTIONS})
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(export_boozer_chartmap.x PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wtrampolines>
        $<$<COMPILE_LANGUAGE:Fortran>:-Werror=trampolines>
    )
endif()
target_link_libraries(export_boozer_chartmap.x PRIVATE simple)
set_target_properties(export_boozer_chartmap.x PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# SPECTRE symplectic field-line Poincare app
add_executable(spectre_poincare.x
    app/spectre_poincare.f90
)
target_compile_options(spectre_poincare.x PRIVATE ${SIMPLE_COMPILE_OPTIONS})
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(spectre_poincare.x PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wtrampolines>
        $<$<COMPILE_LANGUAGE:Fortran>:-Werror=trampolines>
    )
endif()
target_link_libraries(spectre_poincare.x PRIVATE simple)
set_target_properties(spectre_poincare.x PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR})

# Ensure fortplot is built before diagnostics (when available)
if(NOT CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    add_dependencies(diag_meiss.x fortplot)
    add_dependencies(diag_albert.x fortplot)
    add_dependencies(diag_orbit.x fortplot)
endif()

if (ENABLE_PYTHON_INTERFACE)
	add_subdirectory(python)
endif ()

if (SIMPLE_TESTING)
	enable_testing()
    include(CTestMemoryResources)
    add_subdirectory(test)
endif ()
