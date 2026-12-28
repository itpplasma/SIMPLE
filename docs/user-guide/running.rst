Running SIMPLE
==============

This page covers the settings of a run. Field inputs are in
:doc:`field-sources`, outputs in :doc:`outputs`.

Method: :doc:`/model/integrators`.

Command line and threads
------------------------

.. code-block:: bash

   OMP_NUM_THREADS=16 simple.x [config_file]

``simple.x`` reads ``simple.in`` or the given file, resolves relative input
paths against the working directory and writes all results there. Markers are
distributed over OpenMP threads. On multi-socket nodes,
``OMP_PROC_BIND=spread OMP_PLACES=cores`` keeps threads on separate cores.
Field setup before tracing is partly serial; the log reports the time of
each phase. GPU runs: :doc:`gpu`; cluster jobs: :doc:`/hpc/index`.

Time and markers
----------------

===============``integrator`` names the method. Left empty, it follows from the orbit model and
``integ_coords``.

================================  ==============================  ==========  =======================================================
``integrator``                    Method                          Order       Notes
================================  ==============================  ==========  =======================================================
``'midpoint'``                    implicit midpoint               2           symplectic, default in ``'flux'``, ``'meiss'``, ``'albert'``
``'rk4'``                         classical Runge-Kutta           4           any ``integ_coords``
``'cash-karp5'``, ``'dopri5'``,   Runge-Kutta, fixed step         5           any ``integ_coords``
``'tsit5'``
``'vern7'``                       Runge-Kutta, fixed step         7           default in ``'boozer'``, ``'vmec'``, ``'refcoords'``
``'dop853'``                      Runge-Kutta, fixed step         8           any ``integ_coords``
``'rk45'``                        Runge-Kutta, adaptive step      5(4)        tolerance ``relerr``, any ``integ_coords``
``'expl_impl_euler'``             explicit-implicit Euler         1           symplectic, cheapest per step
``'impl_expl_euler'``             implicit-explicit Euler         1           symplectic, adjoint of the above
``'gauss1'`` to ``'gauss4'``      Gauss-Legendre, 1 to 4 stages   2, 4, 6, 8  symplectic
``'lobatto3'``                    Lobatto IIIA-IIIB, 3 stages     4           symplectic, partitioned
``'boris'``                       Boris push                      2           ``orbit_model = 'full'`` and ``'pauli'``
================================  ==============================  ==========  =======================================================

The default is symplectic where the coordinates are canonical with the whole field. Elsewhere
``'vern7'`` steps the general equations. In Boozer coordinates the symplectic methods leave out
the radial covariant field component (:doc:`field-sources`).

At equal accuracy ``'vern7'`` is faster than ``'rk4'`` and ``'rk45'``, which steps one marker at a
time. For 512 alpha particles, 1 ms in Boozer coordinates of the ARIES-CS file ``n3are_R7.75B5.7`` on 7
cores:

================================  ==============================  ============
Method                            Median error of :math:`\rho`    Tracing time
================================  ==============================  ============
``'rk45'``, ``relerr = 1d-9``     1.8e-5                          18.8 s
``'rk4'``, 64 steps per turn      5.9e-5                          1.5 s
``'vern7'``, 24 steps per turn    2.4e-5                          0.8 s
================================  ==============================  ============

The symplectic methods need canonical coordinates (``integ_coords`` other than ``'vmec'``
and ``'refcoords'``) and solve every step by Newton iteration to the relative tolerance
``relerr``. ``'rk45'`` integrates the general guiding-centre equations in every coordinate
system, or with ``gc_equations = 'canonical'`` the canonical ones. Errors, steps and
speed: :doc:`/reference/numerical-settings`.

``symplectic_newton_warning_mode = .true.`` (default) accepts bounded Newton
corrections at the iteration limit and retries a failed step with smaller
symplectic steps, then with Runge-Kutta. Markers that still fail get a
numerical exit code (101–105), loss time ``NaN`` and count as unresolved, not
lost. ``.false.`` ends the marker at the first failure. Tolerances:
:doc:`/reference/numerical-settings`.

Collisions
----------

``collisions = .true.`` adds Coulomb collisions with electrons and two ion
species (``am1``, ``am2``, ``Z1``, ``Z2``; default D and T). Density and
temperature profiles :math:`f(s)` come from ``&profiles``, either
``'power_series'`` :math:`f = f_0 \sum_{n=1}^{10} c_n s^{n-1}` or
``'two_power'`` :math:`f = f_0 (1 - s^{p_1})^{p_2}`:

.. code-block:: fortran

   &config
   collisions = .true.
   am1 = 2d0, am2 = 3d0, Z1 = 1d0, Z2 = 1d0     ! D and T
   /
   &profiles
   profile_type = 'two_power'
   Te_scale  = 1.5d4, Te_p1  = 2d0, Te_p2  = 1d0    ! eV
   Ti1_scale = 1.5d4, Ti1_p1 = 2d0, Ti1_p2 = 1d0
   Ti2_scale = 1.5d4, Ti2_p1 = 2d0, Ti2_p2 = 1d0
   ni1_scale = 5d19,  ni1_p1 = 2d0, ni1_p2 = 0.5d0  ! m^-3
   ni2_scale = 5d19,  ni2_p1 = 2d0, ni2_p2 = 0.5d0
   /

Limits that change results:

* Collisions cannot be combined with classification (``tcut > 0``,
  ``class_plot``, ``fast_class``). On the GPU they need
  ``integrator`` = ``'midpoint'`` or a method with fixed steps, full orbits or Pauli
  particles.
* They act every ``collision_interval`` steps, by default 16 times per field
  period (:doc:`/model/collisions`).
* ``trace_time`` must cover the slowing-down time for complete heat loads.
  The marker energy at loss is :math:`(v/v_0)^2 E_0`, from column 4 of the end
  state.

Collision operator: :doc:`/model/collisions`.

Restart and batches
-------------------

``restart = .true.`` reads ``times_lost.dat`` and ``orbit_exit_code.dat``;
markers with exit code 0, 1, 2 or 4 keep their result, the others are traced
again. Classifying runs also read ``class_parts.dat`` and
``class_scores.dat``; a finished marker without a class row for its start
radius is traced again. Results are matched to start points by row, so random
starts (``'surface'``, ``'volume'``, ``'fusion'`` or the TEST field) need
``deterministic = .true.``. ``batch_size`` smaller than ``ntestpart`` traces a random subset of
the start positions, whose indices go to ``batch.dat`` (``reuse_batch =
.true.`` reads them back).
