Changes from v2.0 in simple.in
==============================

v2.1 gives the keys of ``&config`` names that state their meaning, and names instead of
numbers for their values. Input files with the old names run as before. Such a run ends with a list
of what to write instead. v3.0 will stop on the old names.

.. code-block:: fortran

   ! until v2.0                   ! since v2.1
   &config                         &config
   netcdffile = 'wout.nc'          field_input = 'wout.nc'
   integ_coords = 2                integ_coords = 'boozer'
   integmode = 3                   integrator = 'midpoint'
   npoiper2 = 256                  steps_per_turn = 256
   startmode = 5                   start = 'volume'
   contr_pp = -1d10                skip_passing_below = -1d10
   /                               /

An old and the new name of the same setting in one file stop the run.

Keys
----

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Until v2.0
     - Since v2.1
   * - ``npoiper2``
     - ``steps_per_turn``
   * - ``ntimstep``
     - ``n_output_times``
   * - ``coord_input``
     - ``refcoord_input``
   * - ``netcdffile``
     - ``equil_input``
   * - ``contr_pp``
     - ``skip_passing_below``
   * - ``n_e``, ``n_d``
     - ``particle_charge``, ``particle_mass``
   * - ``facE_al``
     - ``particle_energy_eV`` = 3.5e6 divided by ``facE_al``
   * - ``swcoll``
     - ``collisions``
   * - ``nper``, ``npoiper``
     - ``start_line_periods``, ``start_line_points``
   * - ``startmode``
     - ``start``
   * - ``integmode``, ``gpu_method``
     - ``integrator``
   * - ``isw_field_type``
     - ``integ_coords``
   * - ``crossing_level``
     - none, only the value 3 is left

Values
------

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Key
     - Name (number until v2.0)
   * - ``integ_coords``
     - ``'test'`` (-1), ``'flux'`` (0), ``'vmec'`` (1), ``'boozer'`` (2), ``'meiss'`` (3),
       ``'albert'`` (4), ``'refcoords'`` (5), ``'spectre'`` (6)
   * - ``start``
     - ``'surface'`` (1), ``'file'`` (2), ``'ants'`` (3), ``'batch'`` (4), ``'volume'`` (5),
       ``'file_integ'`` (6), ``'fusion'`` (7), ``'nbi'`` (8)
   * - ``orbit_model``
     - ``'gc'`` (0), ``'full'`` (7), ``'pauli'`` (8)
   * - ``orbit_coord``
     - ``'boozer'`` (1), ``'coils'`` (2), ``'cartesian'`` (3)
   * - ``integrator``
     - ``'rk45'`` (0, -1), ``'expl_impl_euler'`` (1), ``'impl_expl_euler'`` (2),
       ``'midpoint'`` (3), ``'gauss1'`` to ``'gauss4'`` (4 to 7), ``'lobatto3'`` (15),
       ``'radau15'`` (20), ``'gbs16'`` (21), ``'rk4'`` (23), ``'tdrk24'`` (24),
       ``'tdrk24a'`` (25). 22 is ``'rk45'`` with ``gc_equations = 'canonical'``

Defaults
--------

- Without ``integrator`` a run takes the midpoint rule in canonical coordinates, as before, and
  RK4 with ``integ_coords`` = ``'vmec'`` or ``'refcoords'``, where v2.0 stopped.
- Without ``integ_coords`` coils are traced in ``'meiss'`` coordinates, where v2.0 ignored them,
  and SPECTRE fields in ``'spectre'`` coordinates, where v2.0 failed.
- ``orbit_model`` = ``'full'`` and ``'pauli'`` always take ``integrator = 'boris'``. Another
  integrator causes a warning, and v3.0 will stop.

Python and Fortran
------------------

``pysimple.init`` and ``pysimple.params`` take the new names. The old ones cause a
``FutureWarning`` and end with v3.0 as well. ``integrator`` takes a name in every function. In
Fortran, ``simple_read_config`` and ``simple_set_config`` read text with both kinds of
names, and return the advice on old ones in ``message`` with ``status = 0``. The variables of
the module ``params`` keep their names.

``results.nc`` has the attributes of v2.0 and those with the new names.
