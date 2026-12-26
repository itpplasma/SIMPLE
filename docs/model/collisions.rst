Collisions
==========

This page derives the Monte Carlo Coulomb collision operator applied with
``swcoll = .true.``: coefficients, discrete kicks, substep bounds and random
streams. On this page only, :math:`p = v/v_0`.
Usage: :doc:`/user-guide/running`.

Scope and splitting
-------------------

A test ion scatters on a Maxwellian background of electrons and
two ion species with densities :math:`n_a` and temperatures :math:`T_a` from
the ``&profiles`` namelist. The test mass is that of the ion with mass number ``n_d``
and its charge number is ``n_e``. Defaults remain alpha particles (4, 2).
For 55 keV hydrogen use ``n_d = 1``, ``n_e = 1`` and
``particle_energy_eV = 55000``; for deuterium use ``n_d = 2``.
In the formulas below :math:`m_\alpha` and :math:`Z_\alpha` denote this
configured test ion, and :math:`E_\alpha` is its reference kinetic energy.
Collisions cannot be combined with classification.

A collision step follows every ``collision_interval`` orbit steps
:math:`\Delta\tau`, at fixed position and over their whole length, and also the
last step of a marker. It changes :math:`p` and :math:`\lambda`; the momenta
:math:`J_\perp`, :math:`\bar v_\parallel`, :math:`\bar p_\varphi`
(:doc:`guiding-centre`) follow from them at the same position. The default
``collision_interval = 0`` is 1/16 of the steps per path length
:math:`2\pi R_0`. A failed collision step rejects the microstep as a numerical failure
(:doc:`integrators`).

Guiding centres in all canonical coordinates, full orbits and Pauli particles
use one kernel, ``src/generated/collisions.h``, in double precision on the
scalar path, in the vector registers of the CPU and on the GPU. For the same
marker and seed all paths draw the same random numbers. ``simple.x`` with
``collision_scheme = 'euler'`` keeps the scalar path. It reflects the pitch at
:math:`|\lambda| = 1`, which shifts the mean pitch there by an amount of the order of the
step, and serves for comparison with ASCOT5 only.

Coefficients
------------

For species :math:`a \in \{1, 2, e\}` let :math:`v_{T,a} = \sqrt{2T_a/m_a}`,
:math:`x_a = p\,v_0/v_{T,a}`, :math:`n_e = Z_1n_1 + Z_2n_2`, :math:`Z_e = 1`,
:math:`E_\alpha = m_\alpha v_0^2/2 = 3.5\,\text{MeV}/\texttt{facE\_al}`, and

.. math::

   \nu_a = \frac{2\pi Z_\alpha^2 Z_a^2 e^4 n_a \ln\Lambda_a}{m_\alpha^2 v_0^3\, v_{T,a}}
   \quad [\text{cm}^{-1}].

With the Chandrasekhar function
:math:`G(x) = [\operatorname{erf}x - x\operatorname{erf}'x]/(2x^2)`,
``onseff`` evaluates (series for :math:`x < 0.01`, asymptotes for
:math:`x > 6`)

.. math::

   d_p = \frac{2G(x)}{x}, \qquad
   d_\lambda = \frac{\operatorname{erf}x - G(x)}{x}, \qquad
   d_F = \frac1x\frac{d(x^2 d_p)}{dx} = \frac{4e^{-x^2}}{\sqrt\pi} - d_p ,

and ``coleff`` sums the species:

.. math::

   D_p = \sum_a \nu_a d_p(x_a), \qquad
   D_\lambda = \frac{1}{p^2}\sum_a \nu_a d_\lambda(x_a), \qquad
   F_p = \sum_a \nu_a\Bigl[\frac{d_F(x_a)}{p} - 2p\frac{E_\alpha}{T_a}d_p(x_a)\Bigr]
       = \frac{1}{p^2}\frac{\partial(p^2 D_p)}{\partial p}
         - 2p\sum_a\frac{E_\alpha}{T_a}\nu_a d_p(x_a).

:math:`F_p` and :math:`D_p` are the Itô drift and diffusion of :math:`p`, and
:math:`D_\lambda` the pitch diffusion, of the Fokker–Planck equation for
:math:`f(p,\lambda)` per unit velocity volume

.. math::

   \frac{\partial f}{\partial\tau} = \sum_a \frac{1}{p^2}\frac{\partial}{\partial p}
     \Bigl[p^2\nu_a d_p(x_a)\Bigl(\frac{\partial f}{\partial p}
       + 2p\frac{E_\alpha}{T_a}f\Bigr)\Bigr]
   + D_\lambda\frac{\partial}{\partial\lambda}\Bigl[(1-\lambda^2)\frac{\partial f}{\partial\lambda}\Bigr],

whose speed flux vanishes for each species on the Maxwellian
:math:`f\propto\exp(-m_\alpha v^2/2T_a)`.

The Coulomb logarithms (``compute_collision_coeffs``; :math:`n` in
cm\ :sup:`-3`, :math:`T`, :math:`E_\alpha` in eV, :math:`A_i` = ``am1``,
``am2``) are the NRL electron–ion form and the NRL mixed ion–ion form with
:math:`m_\alpha = A_\alpha m_p`, :math:`T_\alpha \to E_\alpha` and only the
background-ion density under the root:

.. math::

   \ln\Lambda_e = 24 - \ln\frac{\sqrt{n_e}}{T_e}, \qquad
   \ln\Lambda_i = 23 - \ln\Bigl[\frac{Z_\alpha Z_i(A_\alpha + A_i)}{A_\alpha T_i + A_iE_\alpha}
                  \sqrt{\frac{n_iZ_i^2}{T_i}}\Bigr].

``init_collision_profiles`` tabulates :math:`\nu_a`, :math:`v_0/v_{T,a}` and
:math:`E_\alpha/T_a` on 4097 equidistant points in :math:`[0,1]`, with floors
:math:`T_a \ge 1` eV and :math:`n_a \ge 10^6` m\ :sup:`-3` (both ion
densities zero is vacuum). Each step interpolates linearly at the clamped
normalised toroidal flux :math:`s` of the marker, which ``profile_s``
(``src/profile_radius.f90``) computes from the tracing state:
:math:`z_1` itself for ``integ_coords`` -1, 0, 1 and 2; for 3 and 4 the
radius of the source field after ``integ_to_ref``; for 5 the reference
radius; for 6 the enclosed toroidal flux of the SPECTRE chart
:math:`\rho_g`, normalised to ``tflux(Mvol)``. A ``rho_tor`` chartmap
radius gives :math:`s = \rho^2`, and ``vmec_extended``/``vmec_to_wall``
charts give :math:`s = (\rho/\rho_\mathrm{lcfs})^2`. Radii without
toroidal-flux meaning (geometric or poloidal chartmaps) are accepted only
for radially uniform ``&profiles``, unless ``&config profile_label_file``
supplies the profile radius as a table :math:`s(R,\varphi,Z)`. With
``integ_coords = 5`` (reference coordinates), ``3`` (MEISS) or ``4``
(ALBERT) the label is then interpolated by cubic Lagrange stencils at the
marker's physical position, which the reference coordinates give, and
periodically in :math:`\varphi` modulo :math:`2\pi/N_\mathrm{fp}`. The
netCDF file has dimensions ``R``, ``Z`` and ``phi``, uniform coordinate
variables ``R(R)`` and ``Z(Z)`` with ``units`` ``"m"`` or ``"cm"``,
``phi(phi)`` at :math:`(i-1)\,2\pi/(N_\mathrm{fp} n_\varphi)`, the
variable ``label(phi, Z, R)`` and the integer global attribute ``nfp``.
The table has to cover the whole tracing domain, and a position outside
it stops the run. How the label is constructed, for example a flux label
of a separate equilibrium, is the user's model choice.

Discrete step
-------------

The kick acts on the velocity vector. With
:math:`\hat{\mathbf p} = \mathbf p/p`, two unit vectors
:math:`\mathbf e_1, \mathbf e_2` normal to it and coefficients at the current
:math:`p`, a substep :math:`\delta` is

.. math::

   \mathbf p' = \mathbf p
     + \bigl(K\delta + \sqrt{2D_\parallel\delta}\,\xi_1\bigr)\hat{\mathbf p}
     + \sqrt{2D_\perp\delta}\,(\xi_2\mathbf e_1 + \xi_3\mathbf e_2),
   \qquad \xi_i\sim\mathcal U[-\sqrt3,\sqrt3].

All rates follow from one function of :math:`x_a`, with the relative Coulomb
logarithm :math:`f_a(p) = \ln\Lambda_a(p)/\ln\Lambda_a(1)`:

.. math::

   g(x) = \frac{\operatorname{erf}x}{x^3} - \frac{2e^{-x^2}}{\sqrt\pi\,x^2},
   \qquad D_\parallel = \sum_a \nu_a f_a g(x_a),

.. math::

   D_\perp = \sum_a \nu_a f_a\Bigl[\bigl(x_a^2-\tfrac12\bigr)g(x_a)
             + \frac{2e^{-x_a^2}}{\sqrt\pi}\Bigr], \qquad
   K = \sum_a \nu_a g(x_a)\Bigl[f_a' - 2pf_a\Bigl(\frac{v_0^2}{v_{T,a}^2}
             + \frac{E_\alpha}{T_a}\Bigr)\Bigr].

These are :math:`D_\parallel = D_p`, :math:`D_\perp = p^2D_\lambda` and
:math:`K = F_p - 2D_\perp/p`, since the kicks across :math:`\mathbf p` raise
its length by :math:`2D_\perp\delta/p` on average.
``gen/derive_collision_operator.f90`` proves the identities. For
:math:`x < 1` the kernel evaluates the power series of :math:`g`, where the
closed form cancels.

The substep is bounded by

.. math::

   \delta = \min\Bigl(\text{remaining},\
            \frac{f^2 q^2}{6\max(D_\parallel, D_\perp)},\
            \frac{f\,q}{|K|}\Bigr), \qquad f = 0.1,\quad
   q = \max\bigl(p,\ \min_a v_{T,a}/v_0\bigr),

so that drift and largest noise amplitude stay below :math:`fq`. ``stost`` accepts :math:`0 < f \le 0.25`
(``max_substep_fraction``); ``simple.x`` uses 0.1. A non-finite or negative
coefficient, :math:`p \le 0`, a substep that no longer advances time, or more than 100,000
substeps restores the initial state and returns an error. In vacuum the state
does not change.

Monoenergetic Lorentz mode
--------------------------

``collision_model = 'lorentz_nustar'`` (with ``swcoll = .true.``) replaces the
Coulomb operator by pitch-angle scattering at fixed :math:`p`. The collision
frequency is :math:`\nu = \nu_* |\iota| v_0 / R_0`, with ``nu_star_standard``
:math:`= \nu_*`, ``lorentz_iota`` :math:`= \iota` and
``lorentz_major_radius_cm`` :math:`= R_0`; all three must be set (:math:`\nu_*
\ge 0`, :math:`R_0 > 0`, :math:`\iota \ne 0`). With path length
:math:`\tau = v_0 t`, one call to ``stost_lorentz`` applies the Euler kick
:math:`\Delta\lambda = \sqrt{2 D (1-\lambda^2)\Delta\tau}\,\xi - 2\lambda D \Delta\tau`,
:math:`D = \nu/(2 v_0)`, :math:`\xi = \pm 1`, reflected at :math:`|\lambda| = 1`.
It has no substep control: keep :math:`\nu \Delta t` small. ``p_abs`` is
unchanged. The particle energy can be set directly with ``particle_energy_eV``
(default ``-1``: use :math:`3.5\,\mathrm{MeV}/` ``facE_al``); a nondefault
``facE_al`` that disagrees with an explicit energy is rejected. Mode and energy
are written to ``orbits.nc`` and ``results.nc`` as global attributes.

Random streams
--------------

The three numbers :math:`\xi_i` are a hash of the seed, the marker, the number
of its collision step and the substep. They do not depend on the order of the
markers, the number of threads or the hardware. The seed is ``ran_seed`` with
``deterministic = .true.`` and random otherwise. The marker number is
``particle_index_offset`` + source row.

References
----------

* J. D. Huba, NRL Plasma Formulary, NRL/PU/6790--19-640, Naval Research
  Laboratory (2019)

Tabulated files and exterior plasma
-----------------------------------

Set ``profile_file = 'plasma.dat'`` in ``&profiles`` to read a radial table.
The first line is the row count. Each following line contains
``s Te Ti1 Ti2 ni1 ni2``, with temperatures in eV and ion densities in
m\ :sup:`-3`. Radii must increase strictly from zero to a last radius at
least one; every value must be finite and temperatures/densities nonnegative.
The two ion species are selected by ``am1``, ``Z1``, ``am2``, ``Z2`` in
``&config``. A main ion plus an impurity therefore supplies both ion
backgrounds, with electron density fixed by quasineutrality.

Tables override the analytic profiles. Linear interpolation is used between
rows, with endpoint values held outside the table. Rows beyond ``s = 1``
define an explicit exterior plasma. To model an exterior vacuum, extend the
table to the desired exterior radius and set both ion densities to zero
there. The collision grid has 4097 points across the table's entire radial
range, so resolve steep edge gradients in a radial convergence study.
Without a table, the existing grid over ``[0, 1]`` and held edge coefficients
are preserved. There is no automatic thermalization stop; ``trace_time``
sets the observation window.
