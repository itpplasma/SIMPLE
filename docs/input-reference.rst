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
are shown with the type. An empty name is resolved at the start of a run. Defaults depend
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
     - 1 = skip all passing particles
   * - ``start_line_periods``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1000``
     - 'surface': field periods along the start field line
   * - ``start_line_points``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``100``
     - 'surface': points per field period
   * - ``n_output_times``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``10000``
     - rows of confined_fraction.dat, t = 0 included
   * - ``ntestpart``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1024``
     - number of particles
   * - ``trace_time``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1d-1``
     - tracing time, s
   * - ``num_surf``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1``
     - range of 'volume' and 'fusion': 0 = [0,1], 1 = [0,sbeg(1)], 2 = [sbeg(1),sbeg(2)]; 'volume' starts at s >= 0.01. /= 1: Bmin and Bmax per surface
   * - ``sbeg``
     - ``real``
     - ``dp``
     - ``1024``
     - ``0.5d0``
     - start surfaces: normalized toroidal flux s (SPECTRE: rho_g unless spectre_sbeg_is_toroidal_flux; 'test': r/a)
   * - ``phibeg``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     - 'surface': toroidal angle of the line start, rad
   * - ``thetabeg``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - 'surface': poloidal angle of the line start, rad
   * - ``skip_passing_below``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     - passing particles up to this trapping parameter; -1d10 = trace all
   * - ``particle_energy_ev``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - energy, eV; -1 = 3.5 MeV
   * - ``steps_per_turn``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     - steps per path length 2 pi R0 at the start speed;; 0 = from the field and step_error
   * - ``step_error``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     - accepted relative error of bounce frequency and energy for steps_per_turn = 0; 0 = 1/(4 sqrt(ntestpart))
   * - ``check_losses``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.true.``
     - trace some particles again with finer steps, see loss_error.dat
   * - ``remove_radial_current``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.true.``
     - solve lambda of a VMEC file again if its radial current exceeds 1 % of the grad-B drift
   * - ``particle_charge``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``2``
     - charge number
   * - ``particle_mass``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``4``
     - mass number
   * - ``equil_input``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - VMEC wout file, only needed if neither key above names the equilibrium, as for coils on a chartmap; '' = 'wout.nc' where a run needs one
   * - ``ns_s``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     - spline order in s
   * - ``ns_tp``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     - spline order in the angles
   * - ``multharm``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     - angular grid points per highest harmonic
   * - ``generate_start_only``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - write start.dat and stop
   * - ``start``
     - ``character``
     - ``default``
     - ``scalar``
     - ``'surface'``
     - starting points: 'surface' = random on the surface sbeg(1), weighted with the volume 'volume' = uniform in s in the range of num_surf, random angles 'file' = start.dat: s, theta, phi in reference coordinates, v/v0, v_par/v 'file_integ' = start.dat with positions in integration coordinates 'batch' = random batch of start.dat, see batch_size and reuse_batch 'ants' = file in ANTS format, see special_ants_file 'fusion' = D-T fusion births from &profiles, see docs/alpha-birth.md 'nbi' = neutral-beam births from nbi_file, with Suzuki stopping on &profiles 'surface', 'volume' and 'fusion' write start.dat, with random pitch v_par/v in [-1, 1].
   * - ``fusion_grid``
     - ``integer``
     - ``default``
     - ``3``
     - ``(/128, 32, 32/)``
     - cells in s, poloidal and toroidal angle
   * - ``grid_density``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     - 'surface': in (0,1) = grid of angles with int(1/grid_density-1)\*\*2 points instead of ntestpart
   * - ``nbi_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``'nbi_beamlets.dat'``
     - beamlets, one per line: name mass energy_eV power_W f_full f_half f_third x y z dx dy dz (m, Cartesian)
   * - ``nbi_path_step``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.005d0``
     - step along the beam, m
   * - ``nbi_path_length``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``8.0d0``
     - path length from the source, m, must end outside the plasma
   * - ``nbi_torque_bins``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``50``
     - radial bins of nbi_torque.dat; 0 = off
   * - ``ntv_tally``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - write thermal_ntv.dat
   * - ``ntv_drive``
     - ``real``
     - ``dp``
     - ``2``
     - ``0.0d0``
     - drives A_1, A_2
   * - ``ntv_temperature_ev``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - background temperature, eV
   * - ``ntv_bin``
     - ``real``
     - ``dp``
     - ``2``
     - ``(/0.0d0, 1.0d0/)``
     - range in s
   * - ``ntv_window_start``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - start of the tally, s
   * - ``ntv_flux_drive``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - use the flux displacement as drive
   * - ``special_ants_file``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - 'ants': read start_ants.dat instead of start.dat
   * - ``integrator``
     - ``character``
     - ``default``
     - ``scalar``
     - ``''``
     - time steps, '' = 'midpoint' in canonical coordinates, 'vern7' in 'boozer', 'vmec' and 'refcoords', 'boris' for 'full' and 'pauli': 'midpoint' = symplectic, second order 'expl_impl_euler', 'impl_expl_euler' = symplectic, first order 'gauss1', 'gauss2', 'gauss3', 'gauss4', 'lobatto3' = symplectic, by number of stages 'rk4', 'cash-karp5', 'dopri5', 'tsit5', 'vern7', 'dop853' = explicit, fixed step 'rk45' = explicit, adaptive step with tolerance relerr 'radau15', 'gbs16', 'tdrk24', 'tdrk24a' = canonical, not symplectic, for comparison 'boris' = steps of the gyrating orbits
   * - ``gc_equations``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``''``
     - guiding-centre equations: 'general' = in any coordinates, 'canonical' = in canonical coordinates; '' = from integrator and integ_coords. 'rk45' has both
   * - ``orbit_model``
     - ``character``
     - ``default``
     - ``scalar``
     - ``'gc'``
     - 'gc' = guiding centre, 'full' = full orbit, 'pauli' = classical Pauli particle
   * - ``orbit_coord``
     - ``character``
     - ``default``
     - ``scalar``
     - ``''``
     - field of 'full' and 'pauli': 'boozer' = Boozer chartmap, 'coils' = coils in Cartesian position; 'cartesian' = Cartesian position of explicit 'gc' steps in 'vmec' or 'refcoords'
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
     - 'midpoint' = many particles at once in single precision where the run allows it, 'midpoint64' = double precision
   * - ``gpu_mode``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'off'``
     - 'off' or 'production'
   * - ``gpu_backend``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'auto'``
     - 'auto', 'cuda-native', 'metal'
   * - ``gpu_num_devices``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1``
     - GPUs per process; 0 = all
   * - ``loss_tau``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.1d0``
     - decay time of the loss weight, s
   * - ``max_weighted_loss``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - stop above this weighted loss; 1 = never
   * - ``symplectic_newton_warning_mode``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.true.``
     - accept bounded Newton corrections and retry failed steps; .false. = end the particle there
   * - ``max_rk_recoveries``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1000``
     - recovery steps before a particle counts as unresolved
   * - ``boundary_event_fraction_tolerance``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     - tolerance of the crossing time; -1 = from relerr
   * - ``boundary_event_radial_tolerance``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     - tolerance of the crossing radius; -1 = from relerr
   * - ``canonical_grid_nr``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``62``
     - radial points, 6 to 512, at most 2097152 in total
   * - ``canonical_grid_ntheta``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``63``
     - poloidal points, 6 to 512
   * - ``canonical_grid_nphi``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``64``
     - toroidal points, 6 to 512
   * - ``canonical_ode_relerr``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1d-11``
     - tolerance of the transformation
   * - ``tcut``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1d0``
     - time of the fractal test, s; > 0 switches classification on
   * - ``nturns``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``8``
     - banana tip recurrences of the other two tests
   * - ``debug``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - needs a debug build
   * - ``class_plot``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - start at the cut and write plot data
   * - ``cut_in_per``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0d0``
     - toroidal cut, fraction of a field period
   * - ``fast_class``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - stop trapped orbits that J_parallel finds regular, they count as confined; no effect with class_plot
   * - ``vmec_b_scale``
     - ``real``
     - ``kind(1d0)``
     - ``scalar``
     - ``1d0``
     - factor on the field
   * - ``vmec_rz_scale``
     - ``real``
     - ``kind(1d0)``
     - ``scalar``
     - ``1d0``
     - factor on the size
   * - ``collisions``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - collisions with the plasma of &profiles
   * - ``collision_model``
     - ``character(len=24)``
     - ``default``
     - ``scalar``
     - ``'full'``
     - 'full', 'full_no_pitch', 'pitch_only', 'drag_only', 'lorentz_nustar'
   * - ``collision_scheme``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'adaptive'``
     - 'adaptive' or 'euler'
   * - ``collision_noise``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'random'``
     - 'random'; for 'euler' also 'counter' or 'zero'
   * - ``collision_interval``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     - orbit steps per collision step; 0 = 1/16 of steps_per_turn
   * - ``collision_noise_seed``
     - ``integer``
     - ``8``
     - ``scalar``
     - ``0``
     - seed of 'counter'
   * - ``thermal_stop_factor``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0d0``
     - stop below this multiple of the ion temperature; 0 = off
   * - ``nu_star_standard``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - 'lorentz_nustar': collisionality, >= 0
   * - ``lorentz_major_radius_cm``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - 'lorentz_nustar': major radius, cm
   * - ``lorentz_iota``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0_dp``
     - 'lorentz_nustar': rotational transform
   * - ``radial_electric_potential_slope``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.0_dp``
     - 'boozer': Phi(s) = slope\*s added to the Hamiltonian
   * - ``deterministic``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - use ran_seed instead of a new seed
   * - ``allow_poor_equilibrium``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - go on when a file fails the Boozer checks
   * - ``poor_equilibrium_reason``
     - ``character(len=256)``
     - ``default``
     - ``scalar``
     - ``''``
     - required for allow_poor_equilibrium
   * - ``axis_healing``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``''``
     - 'smooth' (= ''), 'legacy', 'legacy_adaptive', 'powerlaw', 'polyfit'
   * - ``s_axis_heal``
     - ``real``
     - ``kind(1d0)``
     - ``scalar``
     - ``1.0d-2``
     - flux s below which 'powerlaw' and 'polyfit' replace the harmonics; 'smooth' uses 8 s_axis_heal
   * - ``axis_healing_polyfit_degree``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``3``
     - degree for 'polyfit'
   * - ``am1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``2.0d0``
     - mass number, ion species 1
   * - ``am2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``3.0d0``
     - mass number, ion species 2
   * - ``z1``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - charge number, ion species 1
   * - ``z2``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d0``
     - charge number, ion species 2
   * - ``batch_size``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``2000000000``
     - trace a random subset of this size if below ntestpart
   * - ``ran_seed``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``42``
     - seed
   * - ``particle_index_offset``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``0``
     - rows before this part of a divided run
   * - ``reuse_batch``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - use the subset of batch.dat again
   * - ``field_input``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - magnetic field, recognised by content: VMEC wout, Boozer chartmap, field on a chartmap, SPECTRE, frozen current (libneo) or coils; '' = equil_input
   * - ``refcoord_input``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - reference coordinates of starts and results: VMEC wout or chartmap; '' = equil_input, then field_input
   * - ``profile_label_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - netCDF label s(R,phi,Z) as radius of &profiles in 'refcoords', 'meiss' and 'albert'; '' = radius of the chart
   * - ``marker_weight_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - 'file', 'file_integ': one weight per row of start.dat
   * - ``wall_input``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``''``
     - STL file of the wall, needs a chartmap as refcoord_input
   * - ``wall_units``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'m'``
     - 'm' or 'mm'
   * - ``wall_query_min_rho``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``-1.0_dp``
     - test the wall above this radius; -1 = plasma edge, 0 = always
   * - ``chart_boundary_kind``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'auto'``
     - outer boundary of the chartmap: 'lcfs' (loss, exit code 1), 'wall' (exit code 2), 'domain' (numerical exit 101), 'auto' = 'lcfs' if rho_lcfs of the chart is 1, else 'domain'
   * - ``integ_coords``
     - ``character``
     - ``default``
     - ``scalar``
     - ``''``
     - integration coordinates, '' = from the kind of field_input: 'flux' = canonical flux coordinates of a VMEC field ('' for VMEC) 'boozer' = Boozer coordinates of a VMEC field or Boozer chartmap ('' for a chartmap) 'meiss', 'albert' = canonical coordinates of any field on refcoord_input ('meiss' is '' for coils) 'vmec' = VMEC coordinates, not canonical 'refcoords' = coordinates of refcoord_input, not canonical 'spectre' = Meiss coordinates in each SPECTRE volume ('' for SPECTRE) 'test' = analytic tokamak
   * - ``spectre_fo_entry_larmor``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.5_dp``
     - full orbit within this many gyroradii of an interface
   * - ``spectre_fo_tolerance``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0e-9_dp``
     - tolerance of the full orbit
   * - ``spectre_fo_grid``
     - ``integer``
     - ``default``
     - ``3``
     - ``(/32, 64, 32/)``
     - spline points per volume: rho, theta, zeta
   * - ``spectre_outer_loss``
     - ``character(len=16)``
     - ``default``
     - ``scalar``
     - ``'guiding_centre'``
     - 'guiding_centre' or 'particle'
   * - ``spectre_fo_jump_tol``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0e-3_dp``
     - no full orbit at interfaces with a smaller field jump
   * - ``spectre_sbeg_is_toroidal_flux``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.false.``
     - read sbeg as toroidal flux instead of rho_g
   * - ``spectre_ncon_r``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``48``
     - Meiss grid per volume, radial
   * - ``spectre_ncon_th``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``48``
     - Meiss grid per volume, poloidal
   * - ``spectre_ncon_phi``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``-1``
     - Meiss grid per volume, toroidal; -1 = automatic
   * - ``spectre_ncon_order``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``5``
     - spline order
   * - ``spectre_ncon_ode_max_steps``
     - ``integer``
     - ``default``
     - ``scalar``
     - ``1000000``
     - step limit of the transformation
   * - ``spectre_ncon_ode_relerr``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0e-2_dp``
     - tolerance of the transformation
   * - ``output_results_netcdf``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.True.``
     - write results.nc
   * - ``output_orbits_macrostep``
     - ``logical``
     - ``default``
     - ``scalar``
     - ``.False.``
     - write every orbit at the output times to orbits.nc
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
     - continue from times_lost.dat and orbit_exit_code.dat; random starts need deterministic = .true.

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
     - 'power_series' or 'two_power'
   * - ``profile_file``
     - ``character(len=1000)``
     - ``default``
     - ``scalar``
     - ``""``
     - table: count, then s Te Ti1 Ti2 ni1 ni2
   * - ``te_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     - electron temperature, eV
   * - ``ti1_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     - ion 1 temperature, eV
   * - ``ti2_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``1.0d4``
     - ion 2 temperature, eV
   * - ``ni1_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.5d20``
     - ion 1 density, m^-3
   * - ``ni2_scale``
     - ``real``
     - ``dp``
     - ``scalar``
     - ``0.5d20``
     - ion 2 density, m^-3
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

Old names
---------

``&config`` accepts these until v3.0, see :doc:`/reference/old-names`.

.. list-table::
   :widths: 30 70

   * - ``nper``
     - ``start_line_periods``
   * - ``npoiper``
     - ``start_line_points``
   * - ``ntimstep``
     - ``n_output_times``
   * - ``contr_pp``
     - ``skip_passing_below``
   * - ``face_al``
     - ``particle_energy_ev``
   * - ``npoiper2``
     - ``steps_per_turn``
   * - ``n_e``
     - ``particle_charge``
   * - ``n_d``
     - ``particle_mass``
   * - ``netcdffile``
     - ``equil_input``
   * - ``startmode``
     - ``start``
   * - ``integmode``
     - ``integrator``
   * - ``gpu_method``
     - ``integrator``
   * - ``swcoll``
     - ``collisions``
   * - ``coord_input``
     - ``refcoord_input``
   * - ``crossing_level``
     - delete it
   * - ``isw_field_type``
     - ``integ_coords``

Removed keys
------------

SIMPLE stops if ``&config`` sets one of these.

.. list-table::
   :widths: 30 70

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
