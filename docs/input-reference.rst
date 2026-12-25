SIMPLE Input Reference
======================

Generated from the Fortran declarations; do not edit this page by hand.
``simple.in`` requires ``&config`` and optionally contains ``&profiles``.
``&poincare`` belongs to the separate ``spectre_poincare.in`` input.
The readers are ``src/params.f90:read_config_namelist``,
``src/profiles.f90:read_profiles`` and ``app/spectre_poincare.f90:read_input``.

Regenerate after configuring SIMPLE so that libneo sources are available::

   make configure CONFIG=Fast
   python tools/generate_input_reference.py
   python tools/generate_input_reference.py --check

For a custom libneo checkout, pass ``--libneo-source PATH`` to the generator.
Type selectors, shapes and initial defaults retain their source expressions;
named constants are also resolved in JSON's ``default_value`` and ``extent``.
A scalar initializer for an array applies to every element. Character lengths
are shown with the type. Defaults precede runtime alias resolution and depend
on the libneo sources selected for generation. An empty documentation cell
means no adjacent declaration comment was found; see ``examples/simple_full.in``
and ``DOC/config.md`` for additional usage, units and option interactions.

&config
-------

Source: ``src/params.f90``.

.. list-table::
   :header-rows: 1
   :widths: 15 10 10 10 20 35

   * - Name
     - Type
     - Kind
     - Shape
     - Initial default
     - Declaration documentation
   * - ``notrace_passing``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     - Further configuration parameters
   * - ``nper``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1000``
     -
   * - ``npoiper``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``100``
     -
   * - ``ntimstep``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``10000``
     -
   * - ``ntestpart``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1024``
     -
   * - ``trace_time``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1d-1``
     -
   * - ``num_surf``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1``
     -
   * - ``sbeg``
     - ``real``
     - ``dp``
     - ``1024``
     - ``0.5d0``
     -
   * - ``phibeg``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     -
   * - ``thetabeg``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     -
   * - ``contr_pp``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     -
   * - ``face_al``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1d0``
     -
   * - ``particle_energy_ev``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - particle energy in eV; <= 0 selects 3.5 MeV/facE_al
   * - ``npoiper2``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``256``
     -
   * - ``n_e``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``2``
     -
   * - ``n_d``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``4``
     -
   * - ``netcdffile``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - Empty = unset, apply 'wout.nc' default at usage
   * - ``ns_s``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     - <- spline order for R,Z,lambda over s
   * - ``ns_tp``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     - <- spline order for R,Z,lambda over theta and varphi
   * - ``multharm``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     -
   * - ``isw_field_type``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     -
   * - ``generate_start_only``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``startmode``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1``
     -
   * - ``fusion_grid``
     - ``integer``
     - ``default``
     - ``3``
     - ``(/128, 32, 32/)``
     -
   * - ``grid_density``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     -
   * - ``nbi_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``'nbi_beamlets.dat'``
     - Neutral beam births (startmode 8): beamlet file, path step and length [m].
   * - ``nbi_path_step``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.005d0``
     -
   * - ``nbi_path_length``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``8.0d0``
     -
   * - ``nbi_torque_bins``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``50``
     - Radial bins of the beam torque tally in VMEC s; 0 switches the tally off, as needed on chartmap reference coordinates.
   * - ``ntv_tally``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - Thermal delta-f NTV tally (thermal_ntv.f90), writes thermal_ntv.dat.
   * - ``ntv_drive``
     - ``real``
     - ``dp``
     - ``2``
     - ``0.0d0``
     - A_1, A_2 of the weight equation dw = -(A_1 + A_2 E/T) dP/(dP/ds).
   * - ``ntv_temperature_ev``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - Background temperature T of the tally [eV].
   * - ``ntv_bin``
     - ``real``
     - ``dp``
     - ``2``
     - ``(/0.0d0, 1.0d0/)``
     - Range of the birth s of the markers whose torque is tallied.
   * - ``ntv_window_start``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - Start of the tally window [s].
   * - ``ntv_flux_drive``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - Drive the weight with the flux displacement ds.
   * - ``special_ants_file``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``integmode``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``MIDPOINT``
     -
   * - ``orbit_model``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``ORBIT_GC``
     -
   * - ``orbit_coord``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     -
   * - ``relerr``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1d-13``
     -
   * - ``cpu_method``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'midpoint'``
     - 'midpoint' steps many markers at once in single precision wherever the run allows it, 'midpoint64' traces every marker in double precision.
   * - ``gpu_mode``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'off'``
     - GPU execution is configured in the same namelist as the CPU run. The midpoint step on the device of the build, CUDA or Metal, is the default production path. The legacy OpenACC path remains available only when selected explicitly.
   * - ``gpu_backend``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'auto'``
     -
   * - ``gpu_method``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'auto'``
     -
   * - ``gpu_start_coordinates``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'reference'``
     -
   * - ``gpu_landreman``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     -
   * - ``gpu_compact_init``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     -
   * - ``gpu_work_order``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.true.``
     -
   * - ``gpu_num_devices``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1``
     - GPUs per process; 0 = every visible GPU
   * - ``gpu_t_block``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d-3``
     -
   * - ``gpu_loss_tau``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.1d0``
     -
   * - ``gpu_maxloss``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.02d0``
     -
   * - ``gpu_min_timestep``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d-10``
     -
   * - ``gpu_pilot_fraction``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.04d0``
     -
   * - ``gpu_particle_profile``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     -
   * - ``symplectic_newton_warning_mode``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.true.``
     -
   * - ``max_rk_recoveries``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1000``
     - RK recoveries one marker may need before it counts as unresolved.
   * - ``boundary_event_fraction_tolerance``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     -
   * - ``boundary_event_radial_tolerance``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     -
   * - ``canonical_grid_nr``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``62``
     -
   * - ``canonical_grid_ntheta``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``63``
     -
   * - ``canonical_grid_nphi``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``64``
     -
   * - ``canonical_ode_relerr``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1d-11``
     -
   * - ``tcut``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     -
   * - ``nturns``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``8``
     -
   * - ``debug``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``class_plot``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - <=AAA
   * - ``cut_in_per``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     - <=AAA
   * - ``fast_class``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``vmec_b_scale``
     - ``real``
     - ``kind(1d0)``
     - ``scalar``
     - ``1d0``
     -
   * - ``vmec_rz_scale``
     - ``real``
     - ``kind(1d0)``
     - ``scalar``
     - ``1d0``
     -
   * - ``swcoll``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - Colliding with D-T reactor plasma. TODO: Make configurable
   * - ``collision_model``
     - ``character(len=24)``
     - ``default``
     - ``scalar``
     - ``'full'``
     - 'full' (Coulomb operator), 'lorentz_nustar' (monoenergetic pitch scattering), or the full operator restricted to one part for diagnostics: 'full_no_pitch' (slowing down and energy diffusion), 'pitch_only' (pitch scattering at fixed energy) or 'drag_only' (slowing down without energy diffusion or pitch scattering)
   * - ``collision_scheme``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'adaptive'``
     - Collision step of the full operator: 'adaptive' (substepped, default) or 'euler', one Euler-Maruyama step per microstep in (p, lambda), term for term ASCOT5's mccc_gc_euler step, for marker-wise comparison.
   * - ``collision_noise``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'random'``
     - Noise of the 'euler' scheme: 'random' (the marker's stream), 'counter' (shared with ASCOT5: a function of collision_noise_seed, marker index and microstep) or 'zero' (drift only)
   * - ``collision_interval``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     - Steps between two collisions of a marker, 0 = npoiper2/16
   * - ``collision_noise_seed``
     - ``integer``
     - ``8``
     - ``scalar``
     - ``0``
     -
   * - ``thermal_stop_factor``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - Stop a collisional marker once E < thermal_stop_factor\*T_i(s); 0 disables.
   * - ``nu_star_standard``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - Lorentz mode: nu\* = R0\*nu/(abs(iota)\*v0), must be >= 0
   * - ``lorentz_major_radius_cm``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - Lorentz mode: local major radius R0 in cm, must be > 0
   * - ``lorentz_iota``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0_dp``
     - Lorentz mode: local rotational transform, must be nonzero
   * - ``radial_electric_potential_slope``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0_dp``
     - slope of Phi(s) = slope\*s, added to the Boozer Hamiltonian H (normalized units)
   * - ``deterministic``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``allow_poor_equilibrium``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - Trace VMEC files that fail libneo's Boozer equilibrium checks. The required reason is logged with the override.
   * - ``poor_equilibrium_reason``
     - ``character(len=256)``
     - ``default``
     - ``scalar``
     - ``''``
     -
   * - ``old_axis_healing``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.True.``
     - DEPRECATED boolean switches (use axis_healing), mapped to a mode with a warning.
   * - ``old_axis_healing_boundary``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.True.``
     -
   * - ``axis_healing_power_law``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``rho_axis_heal``
     - ``real``
     - ``kind(1d0)``
     - ``scalar``
     - ``-1.0d0``
     - deprecated; use s_axis_heal
   * - ``axis_healing``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``''``
     - Near-axis healing of the VMEC harmonics. Preferred selector: axis_healing = 'smooth'          - default: rho\*\*\|m\| \* poly(s) from a least-squares fit with weight rho\*\*\|m\| below 8 s_axis_heal, blended into the data above 2 s_axis_heal. The only mode that also applies to the hybrid Boozer transformation. 'legacy'          - former default: discard min(\|m\|,4) surfaces and extrapolate. 'legacy_adaptive' - old adaptive boundary from determine_nheal_for_axis. 'powerlaw'        - rho\*\*\|m\| continuation below s_axis_heal. 'polyfit'         - rho\*\*\|m\| \* least-squares poly(s) below s_axis_heal. The empty string selects 'smooth' unless a deprecated logical switch below is set (see resolve_axis_healing_mode).
   * - ``s_axis_heal``
     - ``real``
     - ``kind(1d0)``
     - ``scalar``
     - ``1.0d-2``
     - flux of smooth/powerlaw/polyfit
   * - ``axis_healing_polyfit_degree``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``3``
     - polyfit polynomial degree in s
   * - ``am1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``2.0d0``
     -
   * - ``am2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``3.0d0``
     -
   * - ``z1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     -
   * - ``z2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     -
   * - ``densi1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.5d14``
     -
   * - ``densi2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.5d14``
     -
   * - ``tempi1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     -
   * - ``tempi2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     -
   * - ``tempe``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     -
   * - ``batch_size``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``2000000000``
     - Initialize large so batch mode is not default
   * - ``ran_seed``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``42``
     -
   * - ``particle_index_offset``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     -
   * - ``reuse_batch``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``field_input``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     -
   * - ``coord_input``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     -
   * - ``profile_label_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - Optional netCDF profile label s(R, phi, Z) for the collision profiles with integ_coords = REFCOORDS, MEISS or ALBERT (format: src/profile_label.f90).
   * - ``marker_weight_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - Optional file with one relative source weight per start.dat row (startmode 2 or 6), written to results.nc marker_weight.
   * - ``wall_input``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     -
   * - ``wall_units``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'m'``
     -
   * - ``wall_query_min_rho``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - -1: LCFS radius, 0: all chords, >0: chart-radius cutoff
   * - ``chart_boundary_kind``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'auto'``
     -
   * - ``integ_coords``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``-1000``
     - Sentinel: -1000 means user did not set it
   * - ``crossing_level``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``3``
     - SPECTRE interface treatment: only full orbit (3) is supported.
   * - ``spectre_fo_entry_larmor``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.5_dp``
     - Full orbit near SPECTRE interfaces: entry distance in radial gyroradii and the relative tolerance of RK45 on the sharp per-volume field. 1.5 keeps the switch's p_zeta invariant as at 3 (entry 1 breaks it) at about half the FO time (concept/spectre_loss_study/results/fo-residence).
   * - ``spectre_fo_tolerance``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0e-9_dp``
     -
   * - ``spectre_fo_grid``
     - ``integer``
     - ``default``
     - ``3``
     - ``(/32, 64, 32/)``
     - Per-volume FO spline points: rho, theta, zeta per field period.
   * - ``spectre_outer_loss``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'guiding_centre'``
     - Loss at the outer SPECTRE boundary: 'guiding_centre' when the guiding centre crosses it, as for VMEC and GVEC fields; 'particle' when the full orbit touches it, a finite-Larmor-radius loss.
   * - ``spectre_fo_jump_tol``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0e-3_dp``
     - Interfaces whose largest jump of \|B\|/B or of the field direction is below this are crossed by the guiding centre directly, with an error of that size per crossing, instead of in full orbit.
   * - ``spectre_sbeg_is_toroidal_flux``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     -
   * - ``spectre_ncon_r``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``48``
     - SPECTRE per-volume Meiss construction grid (n_r, n_th, n_phi). Each volume allocates rank-3 arrays plus batch splines of this size, so the total peak memory scales as Mvol\*n_r\*n_th\*n_phi. spectre_ncon_phi = -1 means automatic: 32 for fields with toroidal harmonics and a minimal phi grid for axisymmetric fields (all n = 0), the dominant memory saver for tokamak cases. A positive value forces that phi count verbatim, bypassing the axisymmetric clamp.
   * - ``spectre_ncon_th``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``48``
     -
   * - ``spectre_ncon_phi``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``-1``
     -
   * - ``spectre_ncon_order``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     -
   * - ``spectre_ncon_ode_max_steps``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1000000``
     -
   * - ``spectre_ncon_ode_relerr``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0e-2_dp``
     -
   * - ``output_results_netcdf``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``output_error``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``output_orbits_macrostep``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``macrostep_time_grid``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'linear'``
     -
   * - ``checkpoint_interval``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``10.0d0``
     - Legacy progress/checkpoint interval, retained for input compatibility. Tracing performs no timed I/O; results and event totals are emitted after the OpenMP team joins.
   * - ``restart``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     -
   * - ``local``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.true.``
     - Removed &config keys. They are still read so that old input files run; a value other than the historical default prints a warning.
   * - ``loopskip``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     -
   * - ``bmod_ref``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``5.0d4``
     -
   * - ``macrostep_log_ratio``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d3``
     -
   * - ``field_tables_order``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     -

&profiles
---------

Source: ``src/profiles.f90``.

.. list-table::
   :header-rows: 1
   :widths: 15 10 10 10 20 35

   * - Name
     - Type
     - Kind
     - Shape
     - Initial default
     - Declaration documentation
   * - ``profile_type``
     - ``character(len=32)``
     - ``default``
     - ``scalar``
     - ``"power_series"``
     -
   * - ``profile_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``""``
     -
   * - ``te_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     -
   * - ``ti1_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     -
   * - ``ti2_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     -
   * - ``ni1_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.5d20``
     -
   * - ``ni2_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.5d20``
     -
   * - ``te_coef``
     - ``real``
     - ``dp``
     - ``MAX_POWER_SERIES``
     - ``[1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]``
     -
   * - ``ti1_coef``
     - ``real``
     - ``dp``
     - ``MAX_POWER_SERIES``
     - ``[1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]``
     -
   * - ``ti2_coef``
     - ``real``
     - ``dp``
     - ``MAX_POWER_SERIES``
     - ``[1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]``
     -
   * - ``ni1_coef``
     - ``real``
     - ``dp``
     - ``MAX_POWER_SERIES``
     - ``[1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]``
     -
   * - ``ni2_coef``
     - ``real``
     - ``dp``
     - ``MAX_POWER_SERIES``
     - ``[1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]``
     -
   * - ``te_p1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     -
   * - ``te_p2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     -
   * - ``ti1_p1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     -
   * - ``ti1_p2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     -
   * - ``ti2_p1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     -
   * - ``ti2_p2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     -
   * - ``ni1_p1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     -
   * - ``ni1_p2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     -
   * - ``ni2_p1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     -
   * - ``ni2_p2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     -

&poincare
---------

Source: ``app/spectre_poincare.f90``.

.. list-table::
   :header-rows: 1
   :widths: 15 10 10 10 20 35

   * - Name
     - Type
     - Kind
     - Shape
     - Initial default
     - Declaration documentation
   * - ``spectre_file``
     - ``character(len=1024)``
     - ``default``
     - ``scalar``
     - ``'spectre.h5'``
     -
   * - ``zeta0``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0_dp``
     -
   * - ``nturns``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``200``
     -
   * - ``nsteps_per_period``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``256``
     -
   * - ``nseeds_per_volume``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``4``
     -
   * - ``volumes``
     - ``integer``
     - ``default``
     - ``max_volumes``
     - ``-1``
     -
   * - ``seed_file``
     - ``character(len=1024)``
     - ``default``
     - ``scalar``
     - ``''``
     -
   * - ``spline_n_s``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``32``
     -
   * - ``spline_n_theta``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``32``
     -
   * - ``spline_n_zeta``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``32``
     -
   * - ``spline_order``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``3``
     -
