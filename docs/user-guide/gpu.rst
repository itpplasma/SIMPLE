GPU tracing
===========

SIMPLE traces collisionless guiding-centre losses in Boozer coordinates on an
NVIDIA GPU with native CUDA kernels. The GPU run computes the segmented loss
objective of `arXiv:2606.19523 <https://arxiv.org/abs/2606.19523>`_, not the full set of CPU options.

Build and run
-------------

Needs the CUDA toolkit, a C++17 compiler and GNU or NVIDIA Fortran.

.. code-block:: bash

   cmake -S . -B build-cuda -G Ninja -DSIMPLE_ENABLE_CUDA=ON
   cmake --build build-cuda -j
   (cd run && ../build-cuda/simple.x simple.in)

.. code-block:: fortran

   &config
   isw_field_type = 2
   gpu_mode = 'production'
   gpu_backend = 'cuda-native'
   gpu_method = 'dopri'
   /

Requirements: a CUDA build, ``integ_coords = 2``, a VMEC file or a Boozer
chartmap carrying the compact RK tables (``rk_Bmod``, ... as written by
libneo's ``booz_xform_to_boozer_chartmap``), no collisions, no wall, no orbit
output, no classification, guiding-centre orbits. For a VMEC file the tables
are sampled from its Boozer splines on 97 x 49 x 97 points in
(:math:`s`, :math:`\vartheta`, :math:`\varphi`). Coil and SPECTRE fields are
not supported. Other combinations stop at input validation, before the field
setup.

The tables are single precision. The Runge-Kutta methods therefore use
``relerr`` no smaller than ``1d-6``; a smaller value, such as the default
``1d-13``, is raised to it with a note in the log.

Keys
----

==========================  =================  ==========================================
Key                         Default            Meaning
==========================  =================  ==========================================
``gpu_mode``                ``'off'``          ``'production'`` runs on the GPU
``gpu_backend``             ``'cuda-native'``  only ``'cuda-native'`` (= ``'auto'``) runs
``gpu_method``              ``'dopri'``        ``'dopri'`` (Dormand-Prince) or
                                               ``'cash-karp'``; tolerance ``relerr``;
                                               ``'midpoint'`` (``'auto'``
                                               without ``gpu_landreman``) or
                                               ``'euler'``, see below
``gpu_landreman``           ``.true.``         segmented loss objective; ``.false.``
                                               only with ``'euler'`` or
                                               ``'midpoint'``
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

Symplectic Euler and midpoint
-----------------------------

With ``gpu_landreman = .false.`` every marker runs for the whole
``trace_time`` with a fixed-step symplectic scheme of the CPU
(``integmode = 1`` for Euler, ``3`` for midpoint), on the quintic splines of the
Boozer field. The midpoint step also runs in canonical flux coordinates
(``integ_coords = 0``) of an equilibrium file, which keep the radial field
component :math:`B_s`. A field evaluation there reads three 3D splines instead of
one. The device code of the field, the guiding-centre quantities, the
Newton residual and Jacobian is generated by ``gen/generate_orbit_systems.f90``.
The Newton driver follows the OpenACC step in ``src/simple_gpu.f90``. With
``gpu_mode = 'benchmark'`` a CUDA build traces the same markers on the CPU,
with OpenACC and with these kernels and reports their differences.

A production run reports the end of the step in which a marker leaves as its loss
time. The CPU locates the crossing within that step.

These kernels use one GPU per process. Their native tests are
``test_cuda_euler_bench``, ``test_cuda_midpoint_bench``,
``test_cuda_midpoint_axis``, ``test_cuda_midpoint_boozer`` and
``test_cuda_midpoint_flux``.
