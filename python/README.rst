pysimple
========

``pysimple`` is a thin Python layer over SIMPLE's Fortran library interface
(``src/simple_api.f90``). It runs the same code path as ``simple.x``; a Python
run configured from a ``simple.in`` file reproduces ``simple.x`` exactly.

Installation
------------

.. code-block:: bash

    ./setup-venv.sh
    source .venv/bin/activate
    python -c "import pysimple"

Configuration
-------------

A run is configured by the ``&config`` namelist of ``simple.in``. The complete
list of keys, with defaults and meaning, is ``examples/simple_full.in``.
``init`` starts from the defaults, then applies a config file, an equilibrium
file and keyword settings, in this order:

.. code-block:: python

    import pysimple

    pysimple.init(config="simple.in")                      # as simple.x
    pysimple.init("wout.nc", trace_time=1e-3, ntestpart=32)  # no file
    pysimple.init("wout.nc", config="simple.in", particle_mass=2)  # file + overrides

Keyword names are ``&config`` names and are case-insensitive. Unknown names
raise ``ValueError``. The equilibrium argument sets ``equil_input``,
``field_input`` and ``refcoord_input``. A Boozer chartmap needs
``integ_coords='boozer'``, since it has no radial covariant field component. Read derived values from
``pysimple.params``, for example ``pysimple.params.v0``.

Tracing
-------

States are ``(s, theta, phi, v/v0, v_par/v)`` in reference coordinates, with
shape ``(5, n)``. Angles are radians and are not wrapped.

.. code-block:: python

    start = pysimple.sample()                  # as configured by start
    start = pysimple.sample_surface(32, s=0.3)
    start = pysimple.sample_volume(32, s_inner=0.1, s_outer=0.9)
    start = pysimple.load_particles("start.dat")

    result = pysimple.trace_parallel(start)    # integrator="midpoint" overrides the key
    pysimple.write_output()                    # simple.x output files

``loss_times`` is ``trace_time`` for confined particles, ``-1`` for particles
skipped by ``skip_passing_below`` (deep passing; set ``skip_passing_below=-1e10`` to trace them)
and ``NaN`` for numerical failures. ``classify_parallel``, ``classify_fast``
and ``classify_fractal`` add the trapped/passing flag and the J_parallel,
topological and fractal classes.

Single orbits
-------------

``trace_orbit(state, return_trajectory=True)`` returns the ``n_output_times``
samples of one orbit.

``compute_canonical_frequencies(state, n_periods=1)`` returns the
bounce/transit period, the toroidal shift per period and the frequencies
``omega_b`` and ``omega_phi`` in rad/s. A trapped cycle runs between
same-direction ``v_par = 0`` crossings, a passing cycle between signed
``2*pi`` poloidal advances. Check ``status`` against ``FREQ_*``; a lost orbit
reports ``FREQ_ORBIT_LOST``. Species and energy follow ``&config``
(``particle_charge``, ``particle_mass``, ``particle_energy_eV``); the default is a 3.5 MeV alpha.

``trace_to_cut(state, cut="tip")`` traces to the next ``v_par = 0`` point,
``cut="toroidal"`` to the next field-period plane. It needs a symplectic
integrator.

``invariants_from_state(state)`` returns ``h0 = (v/v0)**2``,
``j_perp = h0 * (1 - lambda**2) / B`` and ``p_phi = (c/q) P_phi`` in
magnetic-flux units (zero on axis, outward positive in its flux term; not the
radial label ``s``). ``axis_flux_native`` and ``edge_flux_native`` are
``A_phi`` at the axis and at the LCFS.

``states_from_invariants(h0, j_perp, p_phi)`` inverts this for axisymmetric
fields on the section ``grad(psi) x grad(B) = 0``. It returns all regular
roots on both ``v_par`` branches, ordered by major radius from the high- to the
low-field side (POTATO's ``R_c``). ``states_from_potato_invariants`` first
converts POTATO's ``psi_star`` with the given ``psi_axis``, ``psi_edge`` and
``v0_ratio = v0_POTATO / v0_SIMPLE``.

IMAS IDS workflow
-----------------

``pysimple.imas`` (install ``pysimple[imas]``) reads and writes IMAS IDS; see
the user-guide page *IMAS workflow* (``docs/user-guide/imas.rst``).

IDS orbit benchmarks
--------------------

``examples/imas_benchmark.py`` compares SIMPLE with compiled ASCOT5 through
its IDS equilibrium/marker readers. ``--gorilla /path/to/GORILLA`` adds the
native GORILLA polynomial pusher on the same converted chartmap. Build the
external codes using their own instructions. ASCOT's real DD3/DD4 import
corrections are in https://github.com/ascot4fusion/ascot5/pull/238; the tested
revision is ``0630d19db2abaa72117300ae82c652ea6ecf4898``. The GORILLA checkout
must support ``grid_kind=6`` (tested revision
``2f2d2802011ab895bfad8c188ca652ca5b7222c6``).

The runner generates circular flux surfaces at aspect ratios 10 and 100,
or downloads published, openly licensed example equilibria on first use. Each
input is pinned to an immutable repository revision and verified against the
SHA256 checksum and COCOS in its ``SOURCES`` table:

* ``diii-d``: DIII-D shot 145419 at 2100 ms (EFIT, COCOS 1), OMAS sample
  data, MIT licence. A lower-single-null equilibrium
  (R = 1.68 m, a = 0.59 m, B0 = 1.86 T, 1.5 MA).
* ``iter-hybrid``: ITER hybrid scenario (CRONOS/CHEASE; Citrin et al. 2010,
  Nucl. Fusion 50, 115007), COCOS 17, 11.8 MA, from TORAX's third-party data
  under the MIT ``LICENSE_PINT``.
* ``sparc``: SPARC equilibrium-library case 1300 (COCOS 3), CFS SPARCPublic,
  MIT licence. This scan case has 0.2 MA current and is not the nominal SPARC
  reference discharge.

The ITER case is a published simulation of an ITER scenario, not an ITER
Organization equilibrium release, and its fixed CHEASE boundary has no
X-point. DIII-D is the medium-size single-null tokamak case.

The original files remain in ``~/.cache/simple/imas-benchmarks``. Choose a
new output directory outside the repository for each run; repository-local
download and output directories are rejected. No dataset or generated file
needs to be committed::

    python examples/imas_benchmark.py --suite all --jobs 2 \
        --gorilla /path/to/GORILLA --output /tmp/ids-full-suite

The full suite runs 30 cases plus 10 regime cases, with separate
field/timestep refinements, fast-alpha losses and 1080-marker collision
ensembles. ``suite.json`` records
every exit status, including failures. Individual cases can be run with::

    python examples/imas_benchmark.py --case diii-d --output /tmp/ids-diii-d-r48 \
        --gorilla /path/to/GORILLA
    python examples/imas_benchmark.py --case diii-d --resolution 96 --step 5e-9 \
        --output /tmp/ids-diii-d-r96 --gorilla /path/to/GORILLA

Use ``--case circular``, ``large-aspect``, ``iter-hybrid`` or ``sparc`` for
the other toroidal cases. The default markers are 10 keV deuterium ions, spanning
trapped/passing pitches at three starting radii. ``--species alpha --energy
3500000 --dense --duration 1e-4`` covers 54 fast-alpha starts through the
near-axis, core and edge regions. Repeat with smaller ASCOT timesteps and
larger chartmap/GORILLA meshes before attributing differences to a solver.

Pointwise trajectory agreement is meaningful only up to each orbit's
predictability horizon. ``--regimes`` (``--suite regimes``: 10 keV deuterium
and 3.5 MeV alphas, 100 microseconds, every case) reruns each code with a
1 micrometre start displacement and a different numerical resolution (SIMPLE
``relerr``, ASCOT step halving). It classifies each marker as regular
passing/trapped, incomplete, near-separatrix, sensitive, lost or unresolved.
Pointwise acceptance uses only regular orbits inside the horizon; invariants
and bounce/transit averages provide further diagnostics. A relativistic-equivalent
SIMPLE run (mass gamma*m at ASCOT's speed) separates field differences from the
nonrelativistic model. ``--stat-markers 512`` adds a seeded random cohort for paired loss statistics (Wilson
intervals, exact McNemar, Kolmogorov-Smirnov/Anderson-Darling loss times and
strike points, confined moments). Results are written to ``regimes.json``::

    python examples/imas_benchmark.py --case diii-d --regimes --species alpha \
        --energy 3500000 --dense --resolution 96 --duration 1e-4 --step 5e-9 \
        --stat-markers 512 --output /tmp/ids-regimes-diii-d

Collisional comparisons additionally pass the same flat 10 keV DT
``core_profiles`` IDS through both codes' interfaces::

    python examples/imas_benchmark.py --case circular --collisions \
        --species alpha --energy 3500000 --dense --copies 20 \
        --duration 1e-4 --step 1e-8 --output /tmp/ids-collisions

Copies retain the total source weight and use independent native marker
streams. Reported Monte Carlo errors use variance between copies of each
fixed initial state. Compare population loss fractions, remaining energy and
pitch moments; individual trajectories use independent collision streams.
GORILLA's core collisionless pusher is excluded from that comparison.

``--case cylinder --duration 1e-6 --step 1e-10`` checks ASCOT guiding-centre
translation and full-orbit gyromotion against exact uniform-field solutions.
The cylinder axis is Cartesian X, avoiding ASCOT's documented gyrophase-basis
singularity when B is parallel to Cartesian Z. SIMPLE's IDS converter needs
closed toroidal flux surfaces, so the straight-cylinder entry explicitly
reports this capability limit.

Toroidal output directories contain the real input/output IDS files,
external-code inputs/logs, state CSV and a JSON report. Cylinder directories
contain the analytic-oracle report and ASCOT inputs. Reports preserve code revisions,
end conditions, actual final times, losses, invariants and timing. Trajectory
errors include only markers that completed at the same physical time; lost
and failed markers cannot masquerade as matched trajectories. SIMPLE's time
includes actor initialization; ASCOT reports tracing time alone. GORILLA's time
includes repeated mesh initialization for its single-orbit plotting interface
and must not be treated as a kernel speed comparison.

SIMPLE's nonrelativistic guiding-centre model and legacy physical constants
differ from ASCOT's relativistic model. The benchmark matches marker mass to
SIMPLE's integer proton-mass convention, but retains each solver's native
energy/charge constants. Field interpolation and boundary-conversion errors
also need convergence checks. A completed run supplies comparison evidence;
it does not establish experimental validation or declare every difference
acceptable.

Fortran
-------

Fortran programs use the same interface through ``use simple_api``: set
``params`` variables or call ``simple_read_config``, then ``simple_init``,
``simple_sample``, ``simple_trace`` and ``simple_get_results``. ``simple.x``
itself is the sequence in ``simple_main::main``.
