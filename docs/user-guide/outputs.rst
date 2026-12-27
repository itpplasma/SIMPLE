Outputs
========

This page lists every file SIMPLE writes, its columns and the meaning of the
exit codes. Times are in s; angles in radians, not wrapped; positions in the
reference coordinates (:math:`s` for VMEC, :math:`\rho = \sqrt{s}` for Boozer
chartmaps, the native radius for other chartmaps).

Phase-space state
-----------------

=====  ==================================  ============================================
Index  Symbol                              Meaning
=====  ==================================  ============================================
1      :math:`s` or :math:`\rho`           radial reference coordinate
2      :math:`\vartheta`                   poloidal reference angle
3      :math:`\varphi`                     toroidal reference angle
4      :math:`v/v_0`                       speed over birth speed; 1 without collisions
5      :math:`\lambda = v_\parallel/v`     pitch
=====  ==================================  ============================================

Text files
----------

``confined_fraction.dat``
   One row per output time (``n_output_times``): time, confined fraction of passing markers,
   confined fraction of trapped markers, number of resolved markers. Both
   fractions are divided by the resolved markers at that time; the loss
   fraction is :math:`1 - f_\text{pass} - f_\text{trap}`. Passing means
   :math:`\kappa < 0` at the start.
``loss_error.dat``
   One row per output time: time, lost fraction, its lower and upper 95 %
   statistical limit (Wilson), change of the lost fraction with twice the
   steps and the standard error of this change. For the change SIMPLE traces
   all lost and unresolved markers and a random fifth of the confined ones
   again, which adds about half of the tracing time. Written for guiding centres
   without collisions, walls, tallies or classification and at least 100
   markers, unless ``check_losses = .false.``.
``loss_error_radial.dat``
   The same columns for runs in Boozer coordinates from an equilibrium file. The
   change is that by tracing in canonical flux coordinates. Not written if the
   radial field component and the radial current of the file change the radial
   drift by less than 0.1 %.
``loss_error_equilibrium.dat``
   The same columns for runs from an equilibrium file. The change is that by
   removing the radial current of the file, which an equilibrium does not have.
   Not written if this current changes the radial drift by less than 0.3 % of the
   grad-B drift.
``unresolved_fraction.dat``
   One row per output time: time, fraction of unresolved markers, ``ntestpart``.
``times_lost.dat``
   One row per marker: index, loss time, trapping parameter :math:`\kappa`,
   start radius, perpendicular invariant :math:`J_\perp`, end state (5
   columns). The loss time is ``trace_time`` for confined markers, ``-1``
   for markers not traced (exit code 3) and ``NaN`` for unresolved ones and
   for markers whose tracing stopped early (exit code 6).
``orbit_exit_code.dat``
   One row per marker: index, exit code, loss time, radial residual and time
   width of the located boundary crossing.
``start.dat``
   Start states, one per row (written by ``start`` = ``'surface'``, ``'volume'``, ``'fusion'``; read by ``'file'``,
   ``'file_integ'``, ``'batch'``).
``avg_inverse_t_lost.dat``
   Mean of :math:`1/t_\text{loss}` over lost markers (0 if none).
``class_parts.dat``
   With classification (``tcut > 0`` or ``class_plot``): index, start
   radius, :math:`J_\perp`, three class codes (:doc:`classification`).
``bminmax.dat``
   With classification and ``num_surf > 1``: :math:`s`,
   :math:`B_\text{min}(s)`, :math:`B_\text{max}(s)` in G.
``alpha_source.dat``
   Source normalisation of ``start = 'fusion'`` (:doc:`/alpha-birth`).
``nbi_birth_trials.dat``
   Neutral beam injection (``start = 'nbi'``). Each row gives the marker index
   in ``nbi_births.dat`` and the 1-based draw ordinal, including rejected
   draws in the count. Match ordinals across runs that use the same random
   stream. The sampled birth positions can differ if the deposition changes.

:math:`\kappa` and :math:`J_\perp` are defined in
:doc:`/model/guiding-centre`.

Exit codes
----------

======  ======================================================================
Code    Meaning
======  ======================================================================
0       traced to ``trace_time``: confined
1       lost through the LCFS (or a chartmap boundary declared ``'lcfs'``)
2       lost to the wall (STL wall or chartmap boundary declared ``'wall'``)
3       not traced (``skip_passing_below``, ``notrace_passing``); counted confined
6       still inside when the weighted losses exceeded ``max_weighted_loss`` and
        the trace stopped; confined until the stop, unresolved afterwards
101     unresolved: left the coordinate domain (``chart_boundary_kind = 'domain'``)
102     unresolved: Newton iteration did not converge
103     unresolved: linear solve failed
104     unresolved: boundary crossing could not be located
105     unresolved: full-orbit step failed
======  ======================================================================

Unresolved markers (101–105) are excluded from the confined fractions and
counted in ``unresolved_fraction.dat`` from their last accepted state on;
markers with exit code 6 likewise after the stop. A large unresolved fraction means a
too large step (``steps_per_turn``), too coarse field splines or a bad equilibrium
near the axis; it is not a physical loss.

NetCDF results
--------------

Every run writes ``results.nc`` (off with ``output_results_netcdf = .false.``)
with dimension
``particle`` (``ntestpart``) and global attributes holding the run settings
(``trace_time``, ``ntestpart``, ``integrator``, ``cart_units``, input files,
...).

======================================  ===============================================
Variable                                Meaning
======================================  ===============================================
``zstart``, ``zend``                    start and end state (``particle``, ``phase``);
                                        shape (n, 5) in Python
``xstart_cart``, ``xend_cart``          Cartesian start and end position (``units``);
                                        NaN for the analytic test field and SPECTRE
``times_lost``, ``orbit_exit_code``     as in the text files
``boundary_event_radial_residual``      column 4 of ``orbit_exit_code.dat``
``boundary_event_time_width``           column 5 of ``orbit_exit_code.dat``
``trap_par``, ``perp_inv``              :math:`\kappa`, :math:`J_\perp`
``iclass``                              three class codes; zero without classification
``class_lost``                          loss flag of the classification run
``particle_stream_id``                  number that selects the random numbers of a
                                        marker
``wall_hit``, ``wall_hit_cart``         STL wall hit flag and intersection point
``wall_hit_triangle``                   hit STL facet, 0-based; only with ``wall_input``
``wall_hit_normal_cart``                facet normal at the hit
``wall_hit_cos_incidence``              incidence cosine; 1 is normal incidence
``wall_hit_angle_rad``                  incidence angle; 0 is normal incidence
======================================  ===============================================

The global attribute ``wall_query_rho_lcfs`` records the effective wall-query
cutoff in chart radius. A positive value skips chords whose accepted endpoint
is at or below that radius. Zero means every accepted chord is queried. The
value is ``-1`` when no wall is configured or the default cutoff has no
``rho_lcfs`` attribute to use.

``equilibrium_radial_current`` is the radial drift by the radial current of the
equilibrium file relative to the grad-B drift (root mean square over the
plasma). An equilibrium has none. ``equilibrium_lambda_solved`` is 1 if the run used
the field without this current on the surfaces of the file (above 0.01), and 0 if it
used the field of the file.

Repeating a run
~~~~~~~~~~~~~~~

The steps or the tolerance that a run chose are the attributes ``steps_per_turn`` and
``relerr`` of ``results.nc``. For a more accurate run of the same markers keep
``start.dat`` and set ``start = 'file'`` and twice this ``steps_per_turn``, or for the adaptive
methods 1/32 of this ``relerr``. The end of the log contains both values.
``step_error`` instead scales the accepted error of the automatic choice.

``results.nc`` holds all a run depends on except the input files themselves:

==========================  ====================================================
Global attribute            Content
==========================  ====================================================
``resolved_config``         ``&config`` with all keys and the values in use.
                            ``ran_seed`` is the seed of this run, also if it was
                            drawn because ``deterministic`` is off
``config_file_text``        the input file as it was read
``profile_configuration``   ``&profiles`` with all keys
``input_files_sha256``      SHA-256 checksum and name of every input file, in the
                            format of ``sha256sum``
``simple_version``,         git revisions, with ``-dirty`` for uncommitted changes
``dependency_versions``
``compiler_version``,       compiler of SIMPLE
``compiler_options``
``tracing_path``            ``vector``, ``scalar``, ``cuda-native`` or ``metal``
``cpu_instruction_set``     ``baseline``, ``avx2`` or ``avx512``
``openmp_threads``,         processors in use
``mpi_ranks``,
``gpu_devices``
==========================  ====================================================

.. code-block:: bash

   python tools/repeat_run.py results.nc repeat --run build/simple.x

writes ``simple.in`` and ``start.dat`` into the directory ``repeat``, checks the
input files, traces the markers again and compares all results. With the same
program and processor type they are identical for any number of threads, with
and without collisions. Exceptions are runs that ``max_weighted_loss`` ended,
because the threads decide which markers were finished by then, and runs that
were continued with ``restart`` without ``deterministic = .true.``.

``output_orbits_macrostep = .true.`` writes ``orbits.nc`` with every
marker's state at every output time: ``time``, ``s``, ``theta``, ``phi``,
``p_abs`` (:math:`v/v_0`), ``v_par`` (:math:`\lambda`) and, when a reference
geometry exists, ``R``, ``Z`` and the cylindrical azimuth ``phi_cyl``, which
differs from ``phi`` on a chartmap. The attribute ``radial_coordinate`` names
the meaning of ``s``.

All text files load with ``numpy.loadtxt``. Plots: :doc:`postprocessing`;
``pysimple.plotting.plot_loss_statistics`` adds energy-resolved loss panels.
