Field sources and coordinates
=============================

This page tells you which files to give SIMPLE for each kind of magnetic
field and which integration coordinates work with it. Keys belong to the
``&config`` namelist of ``simple.in`` (:doc:`/reference/input-parameters`).

Method: :doc:`/model/coordinates`.

Input files
-----------

``field_input`` (default ``''``)
   The magnetic field: an equilibrium of VMEC (``wout``), DESC (HDF5) or GVEC
   (state file), a Boozer chartmap (NetCDF), SPECTRE (HDF5) or a coil file. The
   type is detected from the content.
``refcoord_input`` (default ``''``)
   The reference coordinates in which start points and results are given:
   an equilibrium file or a chartmap. Empty means ``equil_input``, then
   ``field_input``.
``equil_input`` (default ``''``)
   VMEC ``wout``, DESC or GVEC file; default of both keys above. It is needed only
   if neither of them is the equilibrium, as for coils on a chartmap. Where an
   equilibrium is required and all three are empty, ``wout.nc`` is used.

Integration coordinates
-----------------------

``integ_coords`` selects the coordinates in which orbits are integrated. Left empty, it is
``'meiss'`` for coils, ``'spectre'`` for SPECTRE and ``'flux'`` for an equilibrium. A run
of guiding centres in a Boozer chartmap stops unless it sets ``'boozer'``. The symplectic
integrators need canonical coordinates, the explicit ones run in all.

===============  ======================================  ==============================================
Value            Coordinates                             Use
===============  ======================================  ==============================================
``'flux'``       :math:`(s, \vartheta_c, \varphi_c)`     canonical flux coordinates of an equilibrium
                                                         file; exact at any pressure
``'boozer'``     :math:`(s, \vartheta_B, \varphi_B)`     Boozer, from an equilibrium or a Boozer
                                                         chartmap; default for a chartmap
``'meiss'``      :math:`(\rho, \vartheta_c, \varphi_c)`  canonical without flux surfaces, e.g. coils
``'albert'``     :math:`(\psi, \vartheta_c, \varphi_c)`  as Meiss with :math:`\psi \propto A_\vartheta`
``'vmec'``       :math:`(s, \vartheta, \varphi)`         VMEC, not canonical
``'refcoords'``  reference coordinates                   ``field_input`` splined on
                                                         ``refcoord_input``, not canonical
``'spectre'``    :math:`(\rho_g, \vartheta, \zeta)`      Meiss coordinates per SPECTRE volume
``'test'``       :math:`(r, \vartheta, \varphi)`         analytic tokamak for tests
===============  ======================================  ==============================================

``'flux'``, ``'vmec'`` and ``'boozer'`` take the field from the equilibrium. A run stops if ``field_input``
is another field, such as that of coils.

Radial field component in Boozer coordinates
--------------------------------------------

``'boozer'`` steps the full guiding-centre equations with ``'vern7'``. They contain the
radial covariant component :math:`B_s`, which SIMPLE computes from the geometry of the file.

The symplectic methods, such as ``integrator = 'midpoint'``, and ``gc_equations =
'canonical'`` leave out :math:`B_s` in these coordinates. So do runs with a radial electric
field or the torque tally. The component vanishes without pressure gradient. Such a run prints
two bounds of the consequences,
derived from radial force balance on 19 surfaces: the largest relative change of
the radial drift, and the largest relative change of the energy as a function of
position and parallel velocity. Alpha particles of 3.5 MeV in example equilibria
of DESC, on :math:`s` = 0.25, 0.5 and 0.75:

================  ==================  ==============
Equilibrium       Radial drift        Energy
================  ==================  ==============
ARIES-CS          0.2 to 1.1 %        0.1 to 1.2 %
W7-X              1.2 to 1.8 %        0.6 to 1.0 %
NCSX              6 to 50 %           2 to 41 %
HELIOTRON         no bound            no bound
================  ==================  ==============

The missing :math:`B_s` can change the losses by several percent. For a symplectic method use
``'flux'``, the default for equilibrium files, which keeps it.

VMEC, DESC and GVEC equilibria
------------------------------

.. code-block:: fortran

   &config
   equil_input = 'wout.nc'  ! or a DESC or GVEC file
   integ_coords = 'flux'   ! canonical flux coordinates
   /

SIMPLE splines the equilibrium's :math:`R`, :math:`Z` and :math:`\lambda` over :math:`s`
(order ``ns_s``, default 5) and the angles (order ``ns_tp``, default 5, on
:math:`m_\text{max}\,` ``multharm`` :math:`+1` poloidal and
:math:`n_\text{max}\,` ``multharm`` :math:`+1` toroidal points, ``multharm``
default 5), transforms to Boozer or canonical flux coordinates and splines the
canonical field components. ``axis_healing`` selects how the VMEC harmonics
are continued to the axis. The default ``'smooth'`` replaces them below
:math:`8\,` ``s_axis_heal`` :math:`= 0.08` by :math:`\rho^{|m|}` times a fitted
polynomial in :math:`s` and takes :math:`B` of Boozer coordinates there from VMEC's
``bmnc``. With the former default ``'legacy'``, :math:`B` in Boozer coordinates is
wrong by up to 15 % on the first VMEC surface.

``vmec_B_scale`` and ``vmec_RZ_scale`` (default 1) multiply the field and
the device size, for scans without a new equilibrium. The scaled field is an
MHD equilibrium only with consistently scaled pressure.

Start positions (``sbeg``, ``start.dat``) are given in VMEC coordinates
:math:`(s, \vartheta, \varphi)`.

Boozer chartmaps (GVEC, booz_xform)
-----------------------------------

A Boozer chartmap is a NetCDF file with geometry and Boozer field components
on a uniform grid; no VMEC file is needed:

.. literalinclude:: ../../examples/simple_chartmap.in
   :language: fortran
   :caption: examples/simple_chartmap.in

``sbeg`` stays the normalised toroidal flux :math:`s`; positions in
``start.dat`` and the outputs use the chartmap radius :math:`\rho=\sqrt{s}`.
Format, signs and scaling: :doc:`/boozer-chartmap-schema`. Converters:

.. code-block:: bash

   # GVEC (gvec Python package; installed by setup-venv.sh)
   python tools/gvec_to_boozer_chartmap.py parameter_final.ini State_final.dat \
       boozer_chartmap.nc
   # booz_xform
   python tools/booz_xform_to_boozer_chartmap.py boozmn_case.nc boozer_chartmap.nc

Both take ``--nrho``, ``--ntheta`` and ``--nphi`` (GVEC) or ``--nzeta``
(booz_xform). The GVEC converter reverses one angle (``--flip tor``, default,
or ``pol``) for SIMPLE's left-handed convention; its tested workflow is
``test/tests/run_gvec_qa_roundtrip.py``.

IMAS equilibrium IDS
--------------------

``pysimple.imas`` converts an axisymmetric equilibrium IDS through libneo into
a Boozer chartmap and traces IDS markers in it; positions and outputs use the
chartmap radius :math:`\rho`. Setup and conventions: :doc:`imas`.

Coil fields
-----------

Coil fields follow particles outside the last closed flux surface (LCFS).
The coil file is text: the number of points, then :math:`x, y, z` (m) and
current (A) per line. Points :math:`i` and :math:`i+1` are joined by a
straight segment carrying the current of point :math:`i`; a zero current ends
a coil. Convert STELLOPT/MAKEGRID files with

.. code-block:: bash

   python test/tests/convert_coils_stellopt_to_simple.py coils.c09r00 coils.simple

``python -m libneo.convert_coils_to_simple`` drops the zero-current points and
so joins consecutive coils by spurious segments; do not use it for SIMPLE.

Coil fields need ``integ_coords`` = ``'meiss'``, ``'albert'`` or ``'refcoords'``. A VMEC file still provides start positions and reference
coordinates unless ``refcoord_input`` is a chartmap:

.. code-block:: fortran

   &config
   equil_input = 'wout.nc'
   field_input = 'coils.simple'
   integ_coords = 'meiss'
   /

SIMPLE does not check that coils and equilibrium describe the same field.

Chartmaps beyond the LCFS
-------------------------

Wall losses need reference coordinates that continue beyond the LCFS. libneo
writes such a chartmap from a VMEC file:

.. code-block:: bash

   export PYTHONPATH=build/_deps/libneo-src/python
   python -m libneo.chartmap_cli from-vmec-extended wout.nc chartmap_wall.nc \
       --nrho 33 --ntheta 65 --nzeta 33 --boundary-offset 0.15

The global attribute ``rho_lcfs`` records the LCFS radius.
``chart_boundary_kind`` (default ``'auto'``) declares what the outer chartmap
boundary is: ``'lcfs'`` (loss, exit code 1), ``'wall'`` (exit code 2) or
``'domain'`` (numerical exit 101); ``'auto'`` means ``'lcfs'`` if
``rho_lcfs = 1``, else ``'domain'``. The subcommands ``from-stl`` (chartmap
inside an STL boundary) and ``from-vmec-to-wall`` (VMEC extended to an STL
wall) need the Python packages ``map2disc`` and ``shapely``.

SPECTRE equilibria
------------------

SPECTRE/SPEC multi-region relaxed MHD equilibria (HDF5) require
``integ_coords = 'spectre'``. SIMPLE integrates guiding-centre orbits inside each
volume and full orbits near the interfaces, where the field jumps:

.. literalinclude:: ../../examples/simple_spectre.in
   :language: fortran
   :caption: examples/simple_spectre.in

``sbeg`` is the SPECTRE radial label :math:`\rho_g \in [0, M_\text{vol}]`,
or :math:`s` with ``spectre_sbeg_is_toroidal_flux = .true.`` (``start = 'surface'``). The interface
controls ``spectre_fo_entry_larmor``, ``spectre_fo_tolerance`` and
``spectre_fo_grid`` are explained in :doc:`/model/extensions`.
``spectre_outer_loss`` sets the loss at the outer boundary: ``'guiding_centre'``
(default) when the guiding centre crosses it, as for VMEC and GVEC fields,
or ``'particle'`` when the full orbit touches it.
Interfaces whose field jump is below ``spectre_fo_jump_tol`` (default
:math:`10^{-3}`) are crossed by the guiding centre without full orbit.

Each volume builds its own Meiss canonical coordinates on a grid of
``spectre_ncon_r`` (default 48) by ``spectre_ncon_th`` (48) by
``spectre_ncon_phi`` points. With ``spectre_ncon_phi = -1`` (default) SIMPLE
uses 32 points, or 8 for an axisymmetric field (all toroidal mode numbers
zero); a positive value is used as given. Memory scales with
:math:`M_\text{vol}\,n_r n_\vartheta n_\varphi`; the log line
``spectre_construction_grid`` reports the grid in use.
