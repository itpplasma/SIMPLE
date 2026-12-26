cmake_minimum_required(VERSION 3.20)
project(simple_axis_generator LANGUAGES Fortran C CXX)
find_package(fortsym CONFIG REQUIRED)
add_executable(generate_axis_maps generate_axis_maps.f90)
target_link_libraries(generate_axis_maps PRIVATE fortsym::fortsym)

add_executable(generate_event_energy generate_event_energy.f90)
target_link_libraries(generate_event_energy PRIVATE fortsym::fortsym)

# It reads orbit_shared_program.f90, orbit_gc_program.f90 and orbit_fo_program.f90 at run time.
add_executable(generate_orbit_systems orbit_step_writer.f90 generate_orbit_systems.f90)
target_link_libraries(generate_orbit_systems PRIVATE fortsym::fortsym)

add_executable(generate_spectre_kernels generate_spectre_kernels.f90)
target_link_libraries(generate_spectre_kernels PRIVATE fortsym::fortsym)

add_executable(derive_collision_operator derive_collision_operator.f90)
target_link_libraries(derive_collision_operator PRIVATE fortsym::fortsym)
