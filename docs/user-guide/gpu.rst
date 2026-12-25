GPU tracing
===========

SIMPLE traces alpha losses on an NVIDIA GPU with CUDA or on the GPU of a Mac with
Metal, by default with the implicit midpoint rule of the CPU. With
``gpu_landreman = .true.`` it computes the segmented loss objective of
`arXiv:2606.19523 <https://arxiv.org/abs/2606.19523>`_.

Build and run
-------------

Needs the CUDA toolkit, a C++17 compiler and GNU or NVIDIA Fortran.

.. code-block:: bash

   cmake -S . -B build-cuda -G Ninja -DSIMPLE_ENABLE_CUDA=ON
   cmake --build build-cuda -j
   (cd run && ../build-cuda/simple.x simple.in)

On a Mac with macOS 26 or newer replace ``-DSIMPLE_ENABLE_CUDA=ON`` by
``-DSIMPLE_ENABLE_METAL=ON``. The command line tools of Xcode suffice. Metal runs the
midpoint rule, full orbits and Pauli particles, all with and without collisions. It has no
``double``, so the numbers that need it are pairs of ``float`` with 48 bits.

.. code-block:: fortran

   &config
   isw_field_type = 2
   gpu_mode = 'production'
   /

Requirements: a CUDA or Metal build, no wall, no orbit output, no classification. Collisions
need the midpoint rule for guiding centres. Full orbits and Pauli particles run in
Boozer coordinates, with and without collisions. The midpoint rule and RK4 run in all
canonical coordinates (``integ_coords = 0, 2, 3, 4``), RK4 also in reference
coordinates (``5``). Other combinations stop at input validation, before the
field setup.

The methods ``'dopri'`` and ``'cash-karp'`` need ``integ_coords = 2`` and a VMEC
file or a Boozer chartmap carrying the compact RK tables (``rk_Bmod``, ... as written by
libneo's ``booz_xform_to_boozer_chartmap``). For a VMEC file the tables
are sampled from its Boozer splines on 97 x 49 x 97 points in
(:math:`s`, :math:`\vartheta`, :math:`\varphi`). Coil and SPECTRE fields are
not supported.

The tables are single precision. The Runge-Kutta methods therefore use
``relerr`` no smaller than ``1d-6``; a smaller value, such as the default
``1d-13``, is raised to it with a note in the log.

Keys
----

==========================  =================  ==========================================
Key                         Default            Meaning
==========================  =================  ==========================================
``gpu_mode``                ``'off'``          ``'production'`` runs on the GPU
``gpu_backend``             ``'auto'``         ``'cuda-native'`` or ``'metal'``, by default
                                               the one of the build
``gpu_method``              ``'auto'``         ``'midpoint'``, ``'rk4'``,
                                               ``'euler'``, ``'dopri'``
                                               (Dormand-Prince) or ``'cash-karp'``,
                                               both with tolerance ``relerr``;
                                               ``'auto'`` is ``'midpoint'``,
                                               ``'rk4'`` with ``integ_coords = 5``
                                               and ``'dopri'`` with
                                               ``gpu_landreman``
``gpu_landreman``           ``.false.``        segmented loss objective, with
                                               ``'dopri'`` or ``'cash-karp'``
``gpu_t_block``             ``1d-3``           segment length in s, at most ``trace_time``
``gpu_loss_tau``            ``1d-1``           decay time :math:`\tau_L` (s) of the loss
                                               weight :math:`e^{-t/\tau_L}`
``gpu_maxloss``             ``2d-2``           stop threshold, see below
``gpu_min_timestep``        ``1d-10``          smallest Runge-Kutta step in s
``gpu_start_coordinates``   ``'reference'``    ``'boozer'``: ``start.dat`` is in Boozer
                                               coordinates
``gpu_compact_init``        ``.false.``        compact initializer; needs a Boozer chartmap
                                               and ``gpu_start_coordinates = 'boozer'``
``gpu_particle_profile``    ``''``             CSV with start/end state, field evaluations,
                                               loss step and loss time (s) per marker
==========================  =================  ==========================================

Early stop
----------

After each segment SIMPLE evaluates :math:`L = N^{-1}\sum_{\text{lost } i}
e^{-t_i/\tau_L}`. When :math:`L >` ``gpu_maxloss``, tracing stops and the
markers still in the plasma are written as confined to ``trace_time`` (exit
code 0). The log line ``observed until`` gives the time actually traced.
For loss fractions over the full ``trace_time``, set ``gpu_maxloss = 1``,
which :math:`L \le 1` never exceeds. The stop rule is in
``src/simple_cuda_native_rk54.cu``.

The run writes the usual :doc:`outputs`. With ``gpu_maxloss = 1`` it uses
``gpu_num_devices`` GPUs (``0``: all visible), one host thread per GPU, with
the markers dealt to them in turn; the output equals that of one GPU. A
smaller threshold is decided per GPU for its own markers, so such a run uses
one GPU. An MPI build also splits the markers over ranks
(:doc:`/hpc/index`). Tests (with CUDA): ``test_cuda_native_rk54``,
``test_cuda_native_bridge``; with two GPUs: ``test_gpu_two_devices``.

Fixed-step methods
------------------

With ``gpu_landreman = .false.`` every marker runs for the whole
``trace_time`` with ``npoiper2`` steps of the midpoint rule, RK4 or symplectic
Euler on the quintic splines of the CPU field. ``'midpoint'`` and ``'rk4'``
evaluate the field in single precision, ``'euler'`` in double precision.
The vectorised CPU step, CUDA and Metal compile the same source of the midpoint step.
Its equations, their Jacobian, the splines and the collision operator are generated by
``gen/generate_orbit_systems.f90``. With
``gpu_mode = 'benchmark'`` a CUDA build traces the same markers on the CPU,
with OpenACC and with these kernels and reports their differences.

A production run reports the end of the step in which a marker leaves as its loss
time. The CPU locates the crossing within that step.

Their native tests are
``test_cuda_euler_bench``, ``test_gpu_midpoint_*`` and ``test_cuda_rk4_*``.
