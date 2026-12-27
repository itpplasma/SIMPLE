    set(SOURCES
        version.F90
        finite_check.f90
        sorting_mod.f90
        wall/chartmap_metadata.f90
        wall/stl_wall_intersection.F90
        coordinates/coordinates.f90
        coordinates/reference_coordinates.f90
        coordinates/coordinate_scaling.f90
        coordinates/scaled_chartmap_coordinates.f90
    coordinates/cartesian_coordinates.f90
    field/field_coils.f90
    field/field_splined.f90
    field/field_gc_tables.f90
    field/field_gc_tables_input.f90
    field/field_file_kind.f90
    field/field_chartmap_nodes.f90
    field/field_boozer_chartmap.f90
    field.F90
    field/field_can_base.f90
    field/field_can_test.f90
    field/field_can_flux.f90
    field/field_can_boozer.f90
    field/field_can_meiss.f90
    field/psi_transform.f90
    field/field_can_albert.f90
    field/field_can_spectre.f90
    field_line_spectre.f90
    field_can.f90
    magfie.f90
    magfie_can_boozer.f90
    chamb_m.f90
    generated/axis_map_generated.f90
    generated/generated_event_energy.f90
    generated/orbit_systems_generated.f90
    generated/spectre_kernels_generated.f90
    sub_alpha_lifetime_can.f90
    orbit_rk4_general.f90
    spectre_orbit.f90
    spectre_fo_field.f90
    spectre_fo_hybrid.f90
    spectre_sympl_orbit.f90
    get_canonical_coordinates.F90
    orbit_symplectic_base.f90
    orbit_symplectic_quasi.f90
    orbit_rk4.f90
    orbit_symplectic_euler1.f90
    orbit_rk_core.f90
    orbit_newton.f90
    orbit_symplectic.f90
    orbit_fo_field.f90
    orbit_fo_coils.f90
    orbit_fo_boris.f90
    pauli_step_check.f90
    util.F90
    samplers.f90
    fusion_source.f90
    beam_stopping.f90
    nbi_source.f90
    nbi_birth.f90
    nbi_torque.f90
    thermal_ntv.f90
    cut_detector.f90
    classification.f90
    simple.f90
    orbit_invariants.f90
    orbit_frequencies.f90
    parse_ants.f90
    profiles.f90
    collis_alphas.f90
    collision_noise.c
    orbit_kernel_types.f90
    orbit_kernels.f90
    cpu_isa.c
    profile_label.f90
    profile_radius.f90
    netcdf_orbit_output.f90
    sha256.f90
    run_record.f90
    netcdf_results_output.f90
    callback.f90
    config_names.f90
    params.f90
    sorting.f90
    check_orbit_type.f90
    find_bminmax.f90
    gc_step_check.f90
    boozer_radial_bound.f90
    diag_counters.f90
    restart.f90
    progress_monitor.f90
    timing.f90
    simple_mpi.F90
    spline_field.f90
    spline_nodes.f90
    explicit_tables.f90
    orbit_tracer.f90
    orbit_fo_tracer.f90
    run_wall.f90
    run_field.f90
    run_start.f90
    run_collisions.f90
    run_method.f90
    step_recovery.f90
    marker_state.f90
    scalar_trace.f90
    vector_trace.f90
    step_error.f90
    orbit_queries.f90
    run_output.f90
    simple_main.f90
    simple_api.f90
    simple_entry.f90
    )

    set_source_files_properties(version.F90 PROPERTIES
        COMPILE_DEFINITIONS SIMPLE_HAS_VERSIONS
        INCLUDE_DIRECTORIES ${CMAKE_CURRENT_BINARY_DIR}/versions)
    set_source_files_properties(magfie.f90 run_field.f90 run_start.f90 run_method.f90 scalar_trace.f90 vector_trace.f90 simple_main.f90
        orbit_kernels.f90 explicit_tables.f90 orbit_tracer.f90
        PROPERTIES Fortran_PREPROCESS ON)
    if(SIMPLE_ENABLE_VMECPP)
        list(APPEND SOURCES field/field_vmecpp.f90)
    endif()

    if(SIMPLE_ENABLE_CUDA)
        list(APPEND SOURCES cuda_devices.f90)
    endif()
    if(SIMPLE_ENABLE_METAL)
        if(NOT CMAKE_OBJCXX_COMPILER)
            set(CMAKE_OBJCXX_COMPILER /usr/bin/clang++)
        endif()
        enable_language(OBJCXX)
        set(SIMPLE_METAL_DIR ${CMAKE_CURRENT_BINARY_DIR}/metal)
        file(MAKE_DIRECTORY ${SIMPLE_METAL_DIR})
        foreach(program IN ITEMS gc rk4 fo)
            set(output ${SIMPLE_METAL_DIR}/orbit_${program}.metal.i)
            set(source ${CMAKE_CURRENT_SOURCE_DIR}/orbit_kernels.metal)
            add_custom_command(OUTPUT ${output}
                COMMAND ${CMAKE_OBJCXX_COMPILER} -E -P -nostdinc -x c++
                    -D__METAL_VERSION__=400 $<$<STREQUAL:${program},fo>:-DORBIT_FULL>
                    $<$<STREQUAL:${program},rk4>:-DORBIT_RK4>
                    -MD -MF ${output}.d -MT ${output} -o ${output} ${source}
                DEPENDS ${source} DEPFILE ${output}.d VERBATIM COMMAND_EXPAND_LISTS)
            list(APPEND SIMPLE_METAL_PROGRAMS ${output})
        endforeach()
        list(APPEND SOURCES orbit_metal.mm)
        set_source_files_properties(orbit_metal.mm PROPERTIES
            COMPILE_OPTIONS "-std=c++20;-fobjc-arc;-Wno-c23-extensions;--embed-dir=${SIMPLE_METAL_DIR}"
            OBJECT_DEPENDS "${SIMPLE_METAL_PROGRAMS}")
    endif()

    if(SIMPLE_ENABLE_CGAL)
        add_library(stl_wall_cgal STATIC wall/stl_wall_cgal.cpp)
        target_include_directories(stl_wall_cgal PUBLIC ${CGAL_INCLUDE_DIR})

        # CGAL_DISABLE_GMP makes CGAL's bundled CORE use Boost.Multiprecision
        # cpp_int instead of GMP-backed mpz_int, so the wall feature needs only
        # Boost headers. Without it, CORE pulls in GMP (CORE::BigInt is
        # boost::multiprecision::mpz_int) and the build fails wherever gmp.h is
        # absent, which is most HPC nodes (only libgmp.so, no -dev package).
        target_compile_definitions(stl_wall_cgal PUBLIC CGAL_DISABLE_GMP)
        target_link_libraries(stl_wall_cgal PUBLIC Boost::headers)
    endif()

# Add diagnostic sources
list(APPEND SOURCES
    diag/diag_meiss.f90
    diag/diag_albert.f90
    diag/diag_orbit.f90
)

    # The generated steps, once per instruction set and chosen at run time.
    set(ORBIT_LANES "baseline")
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64)$")
        list(APPEND ORBIT_LANES "avx2\;-march=x86-64-v3"
            "avx512\;-march=x86-64-v4\;-mprefer-vector-width=512")
        set_source_files_properties(orbit_kernels.f90 PROPERTIES
            COMPILE_DEFINITIONS SIMPLE_SIMD_X86)
    endif()
    # CMake does not follow the include statement of Fortran.
    file(GLOB ORBIT_LANE_FILES CONFIGURE_DEPENDS
        ${CMAKE_CURRENT_SOURCE_DIR}/generated/orbit_*_lanes.inc)
    file(GLOB ORBIT_TYPE_FILES CONFIGURE_DEPENDS
        ${CMAKE_CURRENT_SOURCE_DIR}/generated/orbit_*_types.inc)
    set_source_files_properties(orbit_kernel_types.f90 PROPERTIES
        OBJECT_DEPENDS "${ORBIT_TYPE_FILES}")
    foreach(set IN LISTS ORBIT_LANES)
        list(POP_FRONT set ISA)
        set(source ${CMAKE_CURRENT_BINARY_DIR}/orbit_lanes_${ISA}.f90)
        configure_file(orbit_lanes.f90.in ${source} @ONLY)
        # Optimised in every build type: without vector registers the lanes cost more than
        # the scalar step.
        set_source_files_properties(${source} PROPERTIES
            INCLUDE_DIRECTORIES ${CMAKE_CURRENT_SOURCE_DIR}
            OBJECT_DEPENDS "${ORBIT_LANE_FILES}"
            COMPILE_OPTIONS "-O3;-fno-math-errno;-fno-trapping-math;-ffp-contract=fast;-fopenmp-simd;-fstack-arrays;-fwrapv;-fcheck=no-all;${set}")
        list(APPEND SOURCES ${source})
    endforeach()

    set_source_files_properties(orbit_symplectic_euler1.f90 PROPERTIES OBJECT_DEPENDS
        ${CMAKE_CURRENT_SOURCE_DIR}/generated/orbit_systems_euler1.inc)
    set_source_files_properties(field_can.f90 PROPERTIES OBJECT_DEPENDS
        ${CMAKE_CURRENT_SOURCE_DIR}/generated/field_can_derivatives.inc)

    add_library (simple STATIC ${SOURCES})

    # The automatic arrays of the Newton kernels hold a few dozen doubles; keep
    # them off the heap. Not global, since larger automatic arrays elsewhere
    # could overflow OpenMP thread stacks.
    if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
        set_source_files_properties(orbit_rk_core.f90 orbit_symplectic.f90
            orbit_symplectic_base.f90 orbit_symplectic_euler1.f90 orbit_newton.f90
            PROPERTIES COMPILE_OPTIONS -fstack-arrays)
    endif()

    if(SIMPLE_ENABLE_MPI)
        find_package(MPI REQUIRED COMPONENTS Fortran)
        target_compile_definitions(simple PRIVATE SIMPLE_ENABLE_MPI)
        target_link_libraries(simple PUBLIC MPI::MPI_Fortran)
    endif()

    if(SIMPLE_ENABLE_CUDA)
        target_compile_definitions(simple PRIVATE SIMPLE_ENABLE_CUDA_NATIVE
            SIMPLE_ENABLE_GPU)
        target_link_libraries(simple PUBLIC orbit_cuda)
    endif()
    if(SIMPLE_ENABLE_METAL)
        target_compile_definitions(simple PRIVATE SIMPLE_ENABLE_METAL SIMPLE_ENABLE_GPU)
        target_link_libraries(simple PUBLIC "-framework Metal" "-framework CoreGraphics"
            "-framework Foundation" objc c++)
    endif()

    target_include_directories(simple PUBLIC
        $<BUILD_INTERFACE:${CMAKE_Fortran_MODULE_DIRECTORY}>
    )

    if(SIMPLE_ENABLE_CGAL)
        target_link_libraries(simple PUBLIC stl_wall_cgal)
    endif()

set(SIMPLE_VERSIONS_COMMAND ${CMAKE_COMMAND}
    -DOUTPUT=${CMAKE_CURRENT_BINARY_DIR}/versions/simple_versions.h
    -DSIMPLE_DIR=${CMAKE_SOURCE_DIR}
    -DLIBRARIES=libneo=${libneo_SOURCE_DIR},fortnum=${fortnum_SOURCE_DIR},fortio=${fortio_SOURCE_DIR}
    -P ${CMAKE_SOURCE_DIR}/cmake/write_versions.cmake)
add_custom_target(simple_versions COMMAND ${SIMPLE_VERSIONS_COMMAND}
    BYPRODUCTS ${CMAKE_CURRENT_BINARY_DIR}/versions/simple_versions.h
    COMMENT "Revisions of SIMPLE and its libraries" VERBATIM)
add_dependencies(simple simple_versions)

# Apply SIMPLE-specific compile options
target_compile_options(simple PRIVATE ${SIMPLE_COMPILE_OPTIONS})

# Apply trampoline error flags only to SIMPLE library (not subprojects like fortplot)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(simple PRIVATE
        $<$<COMPILE_LANGUAGE:Fortran>:-Wtrampolines>
        $<$<COMPILE_LANGUAGE:Fortran>:-Werror=trampolines>
    )
endif()

target_link_libraries(simple PUBLIC
    BLAS::BLAS LAPACK::LAPACK
)

if(SIMPLE_ENABLE_VMECPP)
    # ISO C adapter over the VMEC++ C++ geometry API, owned by SIMPLE.
    add_library(simple_vmecpp_c_api STATIC
        field/vmecpp_c_api/geometry_c_api.cc)
    target_include_directories(simple_vmecpp_c_api PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/field/vmecpp_c_api)
    target_include_directories(simple_vmecpp_c_api PRIVATE
        ${VMECPP_ADAPTER_INCLUDE_DIRS})
    target_compile_definitions(simple_vmecpp_c_api PRIVATE
        ${VMECPP_ADAPTER_COMPILE_DEFINITIONS})
    set_target_properties(simple_vmecpp_c_api PROPERTIES
        CXX_STANDARD 20
        CXX_STANDARD_REQUIRED ON)
    target_link_libraries(simple_vmecpp_c_api PUBLIC vmecpp_core)

    target_link_libraries(simple PUBLIC simple_vmecpp_c_api)
    target_compile_definitions(simple PRIVATE SIMPLE_ENABLE_VMECPP)
endif()

target_link_libraries(simple PUBLIC
    LIBNEO::boozer
    LIBNEO::coordinates
    LIBNEO::field
    LIBNEO::odeint
    LIBNEO::spectre
    LIBNEO::spectre_field
    LIBNEO::util
    LIBNEO::vmec_field
    LIBNEO::frozen_current
)

# The abstract field_base module lives in its own decompose-neo-core target in
# recent libneo, but is bundled into vmec_field on the SPECTRE feature branch.
# Link the granular target only when the paired libneo exports it.
if(TARGET LIBNEO::magnetic_field_base)
    target_link_libraries(simple PUBLIC LIBNEO::magnetic_field_base)
endif()

target_link_libraries(simple PUBLIC
    fortnum
)

# For NVHPC: add built deps includes first to avoid gfortran-compiled modules in /usr/include
if(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    target_include_directories(simple BEFORE PUBLIC
        ${CMAKE_BINARY_DIR}/deps/include
    )
endif()

# Link fortplot (when available)
if(NOT CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
    target_link_libraries(simple PUBLIC
        fortplot::fortplot
    )
endif()

# Link coverage flags to library when coverage is enabled
if (ENABLE_COVERAGE AND CMAKE_BUILD_TYPE MATCHES "Debug|Profile")
    target_link_libraries(simple PUBLIC coverage_flags)
endif()
