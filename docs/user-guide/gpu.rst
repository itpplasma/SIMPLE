GPU tracing
===========

SIMPLE traces alpha losses on an NVIDIA GPU with CUDA or on the GPU of a Mac with
Metal, by default with the implicit midpoint rule of the CPU.

Build and run
-------------

Needs the CUDA toolkit, a C++17 compiler and GNU or NVIDIA Fortran.

.. code-block:: bash

   cmake -S . -B build-cuda -G Ninja -DSIMPLE_ENABLE_CUDA=ON
   cmake --build build-cuda -j
   (cd run && ../build-cuda/simple.x simple.in)

On a Mac with macOS 26 or newer replace ``-DSIMPLE_ENABLE_CUDA=ON`` by
``-DSIMPLE_ENABLE_METAL=ON``. The command line tools of Xcode suffice. Metal runs the
midpoint rule, RK4, full orbits and Pauli particles, all with and without collisions. It
has no ``double``, so the numbers that need it are pairs of ``float`` with 48 bits.

The CUDA kernels are compiled for the oldest GPU of the machine that builds them, or for
``-DSIMPLE_CUDA_DEVICE=<arch>``. On another GPU the driver compiles them at the first run,
which takes up to a minute.

.. code-block:: fortran

   &config
   isw_field_type = 2
   gpu_mode = 'production'
   /

Requirements: a CUDA or Metal build, no wall, no orbit output, no classification. Collisions
need the midpoint rule or RK4 for guiding centres. Full orbits and Pauli particles run in
Boozer coordinates, with and without collisions. The midpoint rule and RK4 run in all
canonical coordinates (``integ_coords = 0, 2, 3, 4``), RK4 also in reference
coordinates (``5``). Other combinations stop at input validation, before the
field setup.

Coil and SPECTRE fields are not supported.

Keys
----

==========================  =================  ==========================================
Key                         Default            Meaning
==========================  =================  ==========================================
``gpu_mode``                ``'off'``          ``'production'`` runs on the GPU
``gpu_backend``             ``'auto'``         ``'cuda-native'`` or ``'metal'``, by default
                                               the one of the build
``gpu_method``              ``'auto'``         ``'midpoint'`` or ``'rk4'``; ``'auto'``
                                               is ``'midpoint'``, or ``'rk4'`` with
                                               ``integ_coords = 5``
``gpu_num_devices``         ``1``              GPUs per process, ``0`` for all visible
                                               ones
==========================  =================  ==========================================

Every marker runs with ``npoiper2`` steps on the quintic splines of the CPU field,
evaluated in single precision. The vector registers of the CPU, CUDA and Metal run the
same steps, which ``gen/generate_orbit_systems.f90`` writes for all three from one
program. A trace that serves an optimisation can stop early, see
:doc:`/model/extensions`.

Several GPUs
------------

``gpu_num_devices`` GPUs share the markers of a process, and the output equals that of
one GPU. An MPI build also splits the markers over ranks (:doc:`/hpc/index`).

Tests
-----

The tests ``test_gpu_midpoint_*`` and ``test_gpu_rk4_*`` compare them with the
double-precision step of the CPU.
