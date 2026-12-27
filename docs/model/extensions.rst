Full orbit, SPECTRE and GPU objective
=====================================

This page states the models that replace or supplement the guiding-centre
system: full-orbit tracing, the per-volume treatment of SPECTRE equilibria,
and the segmented loss objective of the CUDA backend.
Usage: :doc:`/user-guide/running`.

Full-orbit tracing
------------------

``orbit_model = 'full'`` integrates the Lorentz motion in Cartesian position and
velocity,

.. math::

   \frac{d\mathbf x}{d\bar t} = \bar{\mathbf v}, \qquad
   \frac{d\bar{\mathbf v}}{d\bar t} = \frac{1}{\bar\rho_0}\,\bar{\mathbf v}\times\mathbf B(\mathbf x),

in the normalisation of :doc:`guiding-centre` (``src/orbit_fo_boris.f90``).
With ``orbit_coord = 'boozer'``, :math:`\mathbf B(\mathbf x)` comes from the Boozer
chartmap given as ``refcoord_input``. The position is inverted to
:math:`u = (\rho,\vartheta_B,\varphi_B)` by Newton iteration and
:math:`\mathbf B = \nabla\times\mathbf A` is assembled from the Boozer
potentials :math:`A_\vartheta(s)`, :math:`A_\varphi(s)`, so that
:math:`B^s = 0` exactly; a pseudo-Cartesian chart
:math:`(\rho\cos\vartheta,\rho\sin\vartheta,\varphi)` keeps the inversion
regular at the axis. With ``orbit_coord = 'coils'``, :math:`\mathbf B(\mathbf x)` is the
Biot-Savart field of the coils given as ``field_input``, splined in
:math:`(R,\varphi,Z)` over one field period around the last closed surface of the
VMEC file given as ``refcoord_input`` (``src/orbit_fo_coils.f90``). The push then uses no
flux coordinates. The VMEC file places the starts, labels the positions and
decides losses. This mode needs ``integ_coords = 'refcoords'`` and is meant
for vacuum equilibria, because the coil field lacks the plasma currents. The run
stops if the splined field differs from Biot-Savart by more than
:math:`10^{-3}|\mathbf B|` inside the surface.

The step is the Boris drift–rotate–drift scheme with
:math:`\bar{\mathbf t} = \mathbf B\,h/(2\bar\rho_0)`:

.. math::

   \mathbf x^{n+1/2} = \mathbf x^n + \tfrac h2\bar{\mathbf v}^n,\quad
   \bar{\mathbf v}' = \bar{\mathbf v}^n + \bar{\mathbf v}^n\times\bar{\mathbf t},\quad
   \bar{\mathbf v}^{n+1} = \bar{\mathbf v}^n
     + \bar{\mathbf v}'\times\frac{2\bar{\mathbf t}}{1+|\bar{\mathbf t}|^2},\quad
   \mathbf x^{n+1} = \mathbf x^{n+1/2} + \tfrac h2\bar{\mathbf v}^{n+1},

with :math:`\mathbf B` at :math:`\mathbf x^{n+1/2}`. It rotates the velocity
exactly for constant :math:`\mathbf B` and preserves phase-space volume.
The step is the guiding-centre microstep, :math:`h = \Delta\tau/\sqrt2`, so
the gyro-angle per step is :math:`\Delta\tau\,B/\rho_0`: ``steps_per_turn`` must
make :math:`2\pi R_0 B/(\texttt{steps\_per\_turn}\,\rho_0) \ll 1`. The particle
starts one gyroradius from the sampled guiding centre (``init_fo`` in
``src/simple.f90``). A marker is lost when the particle reaches the last
closed surface :math:`\rho = 1`, where the chart ends. Full
orbits therefore also lose markers whose guiding centre stays up to one
gyroradius inside that surface. Full-orbit tracing does not support walls,
collisions or classification.

Classical Pauli particle
------------------------

``orbit_model = 'pauli'`` uses the same pusher for the classical Pauli particle
(Xiao and Qin 2021): the particle starts on the guiding centre with
:math:`\bar{\mathbf v} = \bar v_\parallel\mathbf b`, and the mirror force
enters as two half kicks around the rotation,

.. math::

   \bar{\mathbf v}^- = \bar{\mathbf v}^n - \tfrac h2\,\mu\nabla|B|,\qquad
   \bar{\mathbf v}^{n+1} = R(\bar{\mathbf v}^-) - \tfrac h2\,\mu\nabla|B|,

with :math:`R` the rotation above, :math:`\mu = \bar v_\perp^2/(2|B|)` fixed at the
start and all fields at :math:`\mathbf x^{n+1/2}`. Without the gyration the
step is set by the guiding-centre orbit, not by the gyro-angle, so
``steps_per_turn`` of the guiding-centre runs applies (Hairer, Lubich and Shi 2021;
Lubich and Shi 2023). The conserved energy is
:math:`\tfrac12|\bar{\mathbf v}|^2 + \mu|B|`. Losses, walls, collisions and
classification are as for ``orbit_model = 'full'``.

Coil run with the classical Pauli particle:

.. code-block:: fortran

   equil_input    = 'wout.nc'
   refcoord_input = 'wout.nc'
   field_input  = 'coils.simple'
   integ_coords   = 'refcoords'
   orbit_model    = 'pauli'
   orbit_coord    = 'coils'
   steps_per_turn = 256

SPECTRE equilibria
------------------

A multi-region relaxed MHD equilibrium has :math:`M_\text{vol}` nested
volumes with a smooth field inside each and current sheets on the
interfaces, across which the tangential field jumps. SIMPLE labels position
by :math:`\rho_g \in [0, M_\text{vol}]`, volume :math:`k` covering
:math:`[k-1,k]` (``integ_coords = 'spectre'``), and builds a Meiss canonical chart per
volume (:doc:`coordinates`). Inside a volume the symplectic guiding-centre
integrators run unchanged.

At a sheet the guiding-centre ordering fails, because :math:`\mathbf b`
changes over a distance smaller than the gyroradius. Multi-volume tracing
therefore requires a symplectic ``integrator``: when the
guiding centre comes within ``spectre_fo_entry_larmor`` (default 1.5) radial
gyroradii :math:`\rho_r = \rho_L|\nabla\rho_g|` of an interface or of the
outer boundary, SIMPLE switches to the full Lorentz orbit in the sharp
per-volume field (RK45 with located sheet crossings), and returns beyond
``spectre_fo_entry_larmor`` + 1 radial gyroradii. The algorithm is in
``docs/development/design/spectre-interface-crossing.md``; ``docs/development/design/spectre-rejected-interface-models.md``
derives why fixed-:math:`\mu` guiding-centre maps across a sheet are invalid
(:doc:`/development/design-notes`).

Loss objective
--------------

Optimisations minimise the losses weighted with their time, after Landreman et al. (2026),

.. math::

   W = \frac1N\sum_{i\ \text{lost}} e^{-t_i/\tau}, \qquad
   \tau = \texttt{loss\_tau}.

:math:`W` grows with every loss, so a trace that exceeds ``max_weighted_loss`` can stop
before ``trace_time``: the configuration is worse than the limit whatever the other
markers do. With ``max_weighted_loss < 1`` SIMPLE stops all markers then and prints
:math:`W`, on the CPU and on the GPU, in all coordinates and with all methods.
``max_weighted_loss = 1``, the default, traces every marker to its end.

References
----------

* M. Landreman, M. Czekanski, A. Giuliani, B. Jang, R. Conlin, Bayesian
  optimization of stellarator alpha-particle confinement using data-informed
  parameter spaces and dimensionality reduction, arXiv:2606.19523 (2026),
  https://arxiv.org/abs/2606.19523
