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
on the libneo sources selected for generation. The descriptions come from
``examples/simple_full.in``. :doc:`/reference/numerical-settings` explains the
step size, event location and random streams.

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
     - Description
   * - ``notrace_passing``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     - 1 = do not trace passing particles; they count as confined
   * - ``nper``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1000``
     - field periods followed along the start field line
   * - ``npoiper``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``100``
     - points per field period on the start field line
   * - ``ntimstep``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``10000``
     - output times over trace_time (rows of confined_fraction.dat), without effect on the steps
   * - ``ntestpart``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1024``
     - number of test particles (markers)
   * - ``trace_time``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1d-1``
     - total tracing time, s
   * - ``num_surf``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1``
     - startmode 5/7 range: 0 = [0,1], 1 = [0,sbeg(1)], 2 = [sbeg(1),sbeg(2)]; mode 5 clamps s >= 0.01 and stops if the upper bound is below 0.01. /= 1: Bmin/Bmax per surface
   * - ``sbeg``
     - ``real``
     - ``dp``
     - ``1024``
     - ``0.5d0``
     - start surfaces: normalized toroidal flux s (SPECTRE: rho_g unless spectre_sbeg_is_toroidal_flux; TEST field: r/a)
   * - ``phibeg``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     - toroidal angle of the start field line, rad (startmode 1)
   * - ``thetabeg``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - poloidal angle of the start field line, rad (startmode 1)
   * - ``contr_pp``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     - passing particles with trapping parameter <= contr_pp are not traced and count as confined (dimensionless)
   * - ``face_al``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1d0``
     - energy divisor: particle energy = 3.5 MeV / facE_al
   * - ``particle_energy_ev``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - 0: particle energy in eV (facE_al must then be 1 or consistent)
   * - ``npoiper2``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     - integration microsteps per path length 2\*pi\*R0 at speed v0;; 0 = chosen from the field and step_error
   * - ``step_error``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     - accepted relative error of bounce frequency and energy (npoiper2 = 0);; 0 = 1/(4 sqrt(ntestpart))
   * - ``check_losses``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.true.``
     - trace some markers again with twice the steps, see loss_error.dat
   * - ``remove_radial_current``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.true.``
     - solve lambda of a VMEC file again if its radial current exceeds 1 % of the grad-B drift, .false. keeps the field of the file
   * - ``n_e``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``2``
     - test particle charge number Z
   * - ``n_d``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``4``
     - test particle mass number A
   * - ``netcdffile``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - VMEC wout file; default of field_input and coord_input. Needed only if neither is the equilibrium, as for coils on a chartmap; '' = 'wout.nc' where a VMEC file is required
   * - ``ns_s``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     - spline order over s (VMEC R, Z, lambda; Boozer chartmap)
   * - ``ns_tp``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     - spline order over the angles (VMEC; Boozer chartmap)
   * - ``multharm``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     - VMEC angular spline grid: n_theta = m_max\*multharm + 1, n_phi = n_max\*multharm + 1
   * - ``generate_start_only``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - .true.: write start.dat and stop without tracing
   * - ``startmode``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1``
     - initial conditions, see the list below; 1 = random on field line on surface sbeg(1), volume-weighted (grid if grid_density set); 2 = read start.dat (s, theta, phi in reference coordinates, v/v0, v_par/v); 3 = read ANTS-format start file (see special_ants_file); 4 = random batch of start.dat (see batch_size, reuse_batch); 5 = uniform random s in the range set by num_surf, random angles; 6 = read start.dat with positions in integration coordinates (e.g. Boozer); 7 = D-T fusion births from &profiles and the volume Jacobian; see docs/alpha-birth.md; 8 = neutral-beam births from nbi_file, Suzuki stopping on &profiles. Modes 1, 5 and 7 write start.dat. Random pitch v_par/v in [-1, 1].
   * - ``fusion_grid``
     - ``integer``
     - ``default``
     - ``3``
     - ``(/128, 32, 32/)``
     - mode 7 midpoint cells: s, poloidal, toroidal (full torus)
   * - ``grid_density``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     - startmode 1: in (0,1) places markers on a (theta, phi) grid with int(1/grid_density-1)\*\*2 points (overrides ntestpart);; 0 = random sampling
   * - ``nbi_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``'nbi_beamlets.dat'``
     - mode 8 beamlets, one per line: name mass energy_eV power_W f_full f_half f_third x y z dx dy dz (m, Cartesian)
   * - ``nbi_path_step``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.005d0``
     - mode 8 path step for the beam optical depth, m
   * - ``nbi_path_length``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``8.0d0``
     - mode 8 path length from the source, m; must end outside the plasma (stops otherwise)
   * - ``nbi_torque_bins``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``50``
     - mode 8 radial bins in s of nbi_torque.dat
   * - ``ntv_tally``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - thermal delta-f NTV tally, writes thermal_ntv.dat
   * - ``ntv_drive``
     - ``real``
     - ``dp``
     - ``2``
     - ``0.0d0``
     - A_1, A_2 of the weight equation at fixed energy
   * - ``ntv_temperature_ev``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - background temperature T of the tally [eV]
   * - ``ntv_bin``
     - ``real``
     - ``dp``
     - ``2``
     - ``(/0.0d0, 1.0d0/)``
     - s range of the tally
   * - ``ntv_window_start``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - tally start time [s]
   * - ``ntv_flux_drive``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - use ds in the weight drive
   * - ``special_ants_file``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - startmode 3: .true. reads start_ants.dat, .false. start.dat
   * - ``integmode``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``MIDPOINT``
     - integrator: 0 = RK45 (adaptive, non-canonical), 1 = symplectic Euler (explicit-implicit), 2 = symplectic Euler (implicit-explicit), 3 = midpoint, 4-7 = Gauss 1-4 stages, 15 = Lobatto IIIA-IIIB 3 stages, 20 = Gauss-Radau, 21 = Bulirsch-Stoer, 22 = Cash-Karp, 23 = RK4 (fixed step, energy restored after each step), 24 = TDRK (fixed step), 25 = TDRK (adaptive), -1 = RK45 without loading the field_input field object. Values > 0 other than 23 require a canonical integ_coords (not 1 or 5)
   * - ``orbit_model``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``ORBIT_GC``
     - 0 = guiding center, 7 = full orbit (Boris pusher)
   * - ``orbit_coord``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     - field of orbit_model = 7, 8: 1 = Boozer chartmap, 2 = coils in Cartesian position; 3 = Cartesian position for integmode = 23 with integ_coords = 1 or 5
   * - ``relerr``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     - relative tolerance of the Newton solves and of the adaptive methods; 0 = 1d-13 for Newton, for the others what step_error and the trace time allow
   * - ``cpu_method``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'midpoint'``
     - with integmode = 3 and integ_coords = 0, 2, 3, 4: 'midpoint' steps many markers at once in single precision, unless the run has collisions, a wall, a radial electric field, orbit output, classification or tallies; 'midpoint64' = double precision
   * - ``gpu_mode``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'off'``
     - 'off' (CPU/OpenMP) or 'production'
   * - ``gpu_backend``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'auto'``
     - 'auto' (device of the build), 'cuda-native' or 'metal'
   * - ``gpu_method``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'auto'``
     - 'midpoint' (integ_coords = 0, 2, 3, 4), 'rk4' (also 5) or 'auto': 'midpoint' where it exists, else 'rk4'
   * - ``rk_table``
     - ``character(len=17)``
     - ``default``
     - ``scalar``
     - ``'rk4'``
     - explicit steps of integmode = 23: 'bogacki-shampine3', 'rk4', 'cash-karp5', 'dopri5', 'tsit5', 'vern6', 'vern7', 'dop853'
   * - ``gpu_num_devices``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1``
     - GPUs per process; 0 = every visible GPU
   * - ``loss_tau``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.1d0``
     - decay time of the weight, s
   * - ``max_weighted_loss``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - stop all markers above this weighted loss fraction; 1 = never
   * - ``symplectic_newton_warning_mode``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.true.``
     - .true.: accept bounded Newton corrections after maxit
   * - ``max_rk_recoveries``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1000``
     - RK recoveries per marker before it counts as unresolved (#508) and retry failed steps (see docs/reference/numerical-settings.md); .false.: end the marker at the first exhausted recovery
   * - ``boundary_event_fraction_tolerance``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     - fractional-step tolerance of the s = 1 event, dimensionless; positive, or -1 = derived from relerr
   * - ``boundary_event_radial_tolerance``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     - radial residual tolerance of the s = 1 event in integration coordinates; positive, or -1 = from relerr
   * - ``canonical_grid_nr``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``62``
     - MEISS/ALBERT canonical map grid, radial; 6..512
   * - ``canonical_grid_ntheta``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``63``
     - MEISS/ALBERT canonical map grid, poloidal; 6..512
   * - ``canonical_grid_nphi``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``64``
     - MEISS/ALBERT canonical map grid, toroidal; 6..512; nr\*ntheta\*nphi <= 2097152
   * - ``canonical_ode_relerr``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1d-11``
     - relative tolerance of the canonical transformation ODE
   * - ``tcut``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     - classification cut time, s; > 0 enables regular/chaotic classification at tcut, -1 = off
   * - ``nturns``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``8``
     - tip-footprint recurrences for J_parallel/ideal-orbit tests
   * - ``debug``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - per-particle diagnostic output; only in builds with SIMPLE_ENABLE_DEBUG_OUTPUT
   * - ``class_plot``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - .true.: move starts to the cut phi and write classification plot data to fort.10000-10022, 20000, 40012-50032
   * - ``cut_in_per``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     - cut phi as a fraction of one field period, [0, 1]
   * - ``fast_class``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - .true.: stop tracing trapped orbits classified regular by J_parallel; they count as confined (ignored with class_plot)
   * - ``vmec_b_scale``
     - ``real``
     - ``kind(1d0)``
     - ``scalar``
     - ``1d0``
     - factor applied to the VMEC magnetic field
   * - ``vmec_rz_scale``
     - ``real``
     - ``kind(1d0)``
     - ``scalar``
     - ``1d0``
     - factor applied to the VMEC R and Z (device size)
   * - ``swcoll``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - .true.: collisions with the background plasma (&profiles); incompatible with classification
   * - ``collision_model``
     - ``character(len=24)``
     - ``default``
     - ``scalar``
     - ``'full'``
     - 'full': Coulomb operator; 'lorentz_nustar': monoenergetic pitch-angle scattering, p_abs unchanged; 'full_no_pitch', 'pitch_only', 'drag_only': one part of the full operator (diagnostics)
   * - ``collision_scheme``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'adaptive'``
     - 'euler': one Euler step per microstep, as ASCOT5
   * - ``collision_noise``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'random'``
     - euler noise: 'random', 'counter' (shared with ASCOT5) or 'zero'
   * - ``collision_interval``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     - orbit steps per collision step; 0 = 1/16 of npoiper2
   * - ``collision_noise_seed``
     - ``integer``
     - ``8``
     - ``scalar``
     - ``0``
     - seed of the counter noise
   * - ``thermal_stop_factor``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - stop a collisional marker once E < factor\*T_i(s), counted confined (classification 5); 0 disables
   * - ``nu_star_standard``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - Lorentz mode: nu\* = R0\*nu/(abs(iota)\*v0), >= 0
   * - ``lorentz_major_radius_cm``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - Lorentz mode: local major radius R0, cm, > 0
   * - ``lorentz_iota``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0_dp``
     - Lorentz mode: local rotational transform, nonzero
   * - ``radial_electric_potential_slope``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0_dp``
     - Boozer integration: Phi(s) = slope\*s added to H; 0 = off
   * - ``deterministic``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - .true.: seed the random generator with ran_seed
   * - ``allow_poor_equilibrium``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - .true.: trace a VMEC file failing the Boozer checks
   * - ``poor_equilibrium_reason``
     - ``character(len=256)``
     - ``default``
     - ``scalar``
     - ``''``
     - required with allow_poor_equilibrium, logged
   * - ``axis_healing``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``''``
     - 'smooth', 'legacy', 'legacy_adaptive', 'powerlaw' or 'polyfit'; '' = 'smooth'
   * - ``s_axis_heal``
     - ``real``
     - ``kind(1d0)``
     - ``scalar``
     - ``1.0d-2``
     - normalized toroidal flux below which 'powerlaw' and 'polyfit' replace the harmonics; 'smooth': 8 s_axis_heal
   * - ``axis_healing_polyfit_degree``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``3``
     - polynomial degree in s for 'polyfit'
   * - ``am1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``2.0d0``
     - mass number of background ion species 1
   * - ``am2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``3.0d0``
     - mass number of background ion species 2
   * - ``z1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - charge number of background ion species 1
   * - ``z2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - charge number of background ion species 2
   * - ``batch_size``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``2000000000``
     - if < ntestpart: trace a random subset of batch_size particles (indices in batch.dat); ntestpart = batch_size
   * - ``ran_seed``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``42``
     - seed of the batch index draw and of deterministic runs
   * - ``particle_index_offset``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     - original rows before a contiguous external shard
   * - ``reuse_batch``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - .true.: reuse the batch indices from batch.dat if present
   * - ``field_input``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - field file, recognised by content: VMEC wout, Boozer chartmap, field on the coord_input chartmap, SPECTRE, frozen-current (libneo) or coils file; '' = use netcdffile. Coil and frozen-current fields with integ_coords = 5, integmode <= 0 and a chartmap coord_input use guiding-centre field tables
   * - ``coord_input``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - reference coordinate file: VMEC wout or chartmap (.nc); '' = netcdffile, then field_input
   * - ``profile_label_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - netCDF label s(R,phi,Z) as &profiles radius for integ_coords = 5 (src/profile_label.f90); '' = chart radius
   * - ``marker_weight_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - one relative source weight per start.dat row (startmode 2 or 6), written to results.nc; '' = equal weights
   * - ``wall_input``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - STL wall file; '' = no wall; requires chartmap coord_input
   * - ``wall_units``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'m'``
     - length unit of the STL file: 'm' or 'mm'
   * - ``wall_query_min_rho``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - query STL when a chord ends above this chart radius -1 uses chart LCFS, 0 queries every accepted chord
   * - ``chart_boundary_kind``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'auto'``
     - meaning of the chartmap outer boundary: 'lcfs' (loss, exit code 1), 'wall' (exit code 2), 'domain' (numerical exit 101), 'auto' = 'lcfs' if the chart rho_lcfs = 1, else 'domain'
   * - ``integ_coords``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``-1000``
     - integration coordinates: -1 = TEST (analytic tokamak), 0 = CANFLUX (canonical flux), 1 = VMEC, 2 = BOOZER, 3 = MEISS, 4 = ALBERT, 5 = REFCOORDS (field_input splined on coord_input), 6 = SPECTRE; -1000 = unset: CANFLUX, or BOOZER for a Boozer chartmap
   * - ``crossing_level``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``3``
     - full orbit near interfaces (integmode > 0); fixed-mu levels 0/1 were removed
   * - ``spectre_fo_entry_larmor``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.5_dp``
     - crossing_level 3: enter full orbit closer than this many radial gyroradii to an interface
   * - ``spectre_fo_tolerance``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0e-9_dp``
     - relative tolerance of the 'rk45' full orbit
   * - ``spectre_fo_grid``
     - ``integer``
     - ``default``
     - ``3``
     - ``(/32, 64, 32/)``
     - per-volume FO spline points: rho, theta, zeta
   * - ``spectre_outer_loss``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'guiding_centre'``
     - outer-boundary loss: 'guiding_centre' (as VMEC, GVEC) or 'particle' (finite Larmor radius)
   * - ``spectre_fo_jump_tol``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0e-3_dp``
     - interfaces with a smaller field jump are crossed by the guiding centre without full orbit
   * - ``spectre_sbeg_is_toroidal_flux``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - startmode 1: .true. reads sbeg(1) as normalized toroidal flux, .false. as rho_g
   * - ``spectre_ncon_r``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``48``
     - per-volume Meiss construction grid, radial (integmode > 0)
   * - ``spectre_ncon_th``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``48``
     - per-volume Meiss construction grid, poloidal
   * - ``spectre_ncon_phi``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``-1``
     - per-volume construction grid, toroidal; -1 = automatic (8 if axisymmetric, else 32); > 0 = fixed
   * - ``spectre_ncon_order``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     - spline order of the per-volume construction
   * - ``spectre_ncon_ode_max_steps``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1000000``
     - step limit of the per-volume construction ODE
   * - ``spectre_ncon_ode_relerr``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0e-2_dp``
     - relative tolerance of the per-volume construction ODE
   * - ``output_results_netcdf``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.True.``
     - results.nc with all results and settings
   * - ``output_orbits_macrostep``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - .true.: write each orbit at every output time to orbits.nc
   * - ``macrostep_time_grid``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'linear'``
     - spacing of the output times: 'linear' or 'log' (last/first interval = 10)
   * - ``restart``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - .true.: resume from times_lost.dat and orbit_exit_code.dat; particles that reached trace_time are not traced again; random starts need deterministic = .true.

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
     - Description
   * - ``profile_type``
     - ``character(len=32)``
     - ``default``
     - ``scalar``
     - ``"power_series"``
     - 'power_series' or 'two_power'; other values = power_series
   * - ``profile_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``""``
     - optional table: count, then s Te Ti1 Ti2 ni1 ni2
   * - ``te_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     - electron temperature scale, eV
   * - ``ti1_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     - ion species 1 temperature scale, eV
   * - ``ti2_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     - ion species 2 temperature scale, eV
   * - ``ni1_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.5d20``
     - ion species 1 density scale, m^-3
   * - ``ni2_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.5d20``
     - ion species 2 density scale, m^-3
   * - ``te_coef``
     - ``real``
     - ``dp``
     - ``MAX_POWER_SERIES``
     - ``[1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]``
     - electron temperature coefficients
   * - ``ti1_coef``
     - ``real``
     - ``dp``
     - ``MAX_POWER_SERIES``
     - ``[1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]``
     - ion species 1 temperature coefficients
   * - ``ti2_coef``
     - ``real``
     - ``dp``
     - ``MAX_POWER_SERIES``
     - ``[1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]``
     - ion species 2 temperature coefficients
   * - ``ni1_coef``
     - ``real``
     - ``dp``
     - ``MAX_POWER_SERIES``
     - ``[1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]``
     - ion species 1 density coefficients
   * - ``ni2_coef``
     - ``real``
     - ``dp``
     - ``MAX_POWER_SERIES``
     - ``[1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0]``
     - ion species 2 density coefficients
   * - ``te_p1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - electron temperature exponent p1
   * - ``te_p2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - electron temperature exponent p2
   * - ``ti1_p1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - ion species 1 temperature exponent p1
   * - ``ti1_p2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - ion species 1 temperature exponent p2
   * - ``ti2_p1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - ion species 2 temperature exponent p1
   * - ``ti2_p2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - ion species 2 temperature exponent p2
   * - ``ni1_p1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - ion species 1 density exponent p1
   * - ``ni1_p2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - ion species 1 density exponent p2
   * - ``ni2_p1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - ion species 2 density exponent p1
   * - ``ni2_p2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - ion species 2 density exponent p2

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
     - Description
   * - ``spectre_file``
     - ``character(len=1024)``
     - ``default``
     - ``scalar``
     - ``'spectre.h5'``
     - SPECTRE file (HDF5)
   * - ``zeta0``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0_dp``
     - toroidal angle of the section, rad
   * - ``nturns``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``200``
     - toroidal turns of each field line
   * - ``nsteps_per_period``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``256``
     - steps per field period
   * - ``nseeds_per_volume``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``4``
     - field lines per volume
   * - ``volumes``
     - ``integer``
     - ``default``
     - ``max_volumes``
     - ``-1``
     - volumes to trace; -1 = all
   * - ``seed_file``
     - ``character(len=1024)``
     - ``default``
     - ``scalar``
     - ``''``
     - start points; '' = nseeds_per_volume per volume
   * - ``spline_n_s``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``32``
     - radial spline points per volume
   * - ``spline_n_theta``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``32``
     - poloidal spline points
   * - ``spline_n_zeta``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``32``
     - toroidal spline points per field period
   * - ``spline_order``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``3``
     - spline order

Removed keys
------------

SIMPLE stops if ``&config`` sets one of these.

.. list-table::
   :widths: 30 70

   * - ``isw_field_type``
     - use integ_coords, same values
   * - ``old_axis_healing``
     - delete it, or set axis_healing = 'legacy' for .false.
   * - ``old_axis_healing_boundary``
     - delete it, or set axis_healing = 'legacy_adaptive' for .false.
   * - ``axis_healing_power_law``
     - delete it, or set axis_healing = 'powerlaw' for .true.
   * - ``rho_axis_heal``
     - use s_axis_heal = rho_axis_heal\*\*2
   * - ``densi1``
     - set the density in &profiles, ni1_scale
   * - ``densi2``
     - set the density in &profiles, ni2_scale
   * - ``tempi1``
     - set the temperature in &profiles, Ti1_scale
   * - ``tempi2``
     - set the temperature in &profiles, Ti2_scale
   * - ``tempe``
     - set the temperature in &profiles, Te_scale
   * - ``bmod_ref``
     - use vmec_B_scale to scale the field
   * - ``local``
     - use num_surf = 0 for starts in the volume
   * - ``loopskip``
     - delete it, it had no effect
   * - ``macrostep_log_ratio``
     - delete it, it had no effect
   * - ``field_tables_order``
     - delete it, it had no effect
   * - ``checkpoint_interval``
     - delete it, it had no effect
   * - ``output_error``
     - delete it, it had no effect
