# Coordinate Systems and Magnetic Fields in SIMPLE

This document describes the coordinate systems and magnetic-field paths used by
SIMPLE. It focuses on what exists in the code and how the main runtime paths
fit together.

Update this file when coordinates or field-loading paths change.

Macrostep trajectories, including the initial sample, are stored in integrator
coordinates. The NetCDF writer converts every sample to reference coordinates;
its time-zero position therefore recovers the reference birth in `start.dat`.

The IMAS actor (`docs/user-guide/imas.rst`) loads an equilibrium IDS as a libneo
Boozer chartmap. Its Cartesian geometry covers the full toroidal period even for
an axisymmetric field; its covariant toroidal field is G, not the transform
normalization G + iota*I; its uniform rho grid and the uniform s abscissa of
A_phi are distinct grids.

`simple_cylindrical_to_reference` and `simple_reference_to_cylindrical` map
`(R [m], phi [rad], Z [m])` to and from the loaded reference coordinates (radius
s for VMEC, rho for chartmaps) with one status per point; TEST and SPECTRE
references are rejected. Integration coordinates are unchanged, and the
tabulated collision-profile abscissa is s for VMEC and Boozer integration.

Fusion birth sampling (`startmode = 7`) uses the VMEC volume Jacobian in
`(s,theta,phi)` for VMEC input, or the field-derived Boozer Jacobian
`torflux*(iota*B_theta+B_zeta)/B^2` in integration `(s,theta_B,zeta_B)` for
Boozer chartmaps. The latter is a physical volume element only when the
chart geometry and field data are Boozer-consistent; this consistency is
not checked at load time. It converts chartmap starts to
reference coordinates only after sampling; profile arguments remain toroidal
flux `s`, not reference `sqrt(s)`. See [alpha births](https://github.com/itpplasma/SIMPLE/blob/main/docs/alpha-birth.md)
for source-grid resolution, units, supported inputs and marker normalization.

Collisions evaluate `&profiles` at `profile_s(z)` (`src/profile_radius.f90`),
which maps the integration radius to toroidal flux `s`: `z(1)` for
`integ_coords` -1, 0, 1, 2; the source-field radius after `integ_to_ref` for
3 and 4 (Meiss `r = sqrt(s)` on VMEC, chartmap `rho` on splined fields; the
Albert radius is a function of `A_theta`, not of `s`); for 5, `s = z(1)^2` on a VMEC
reference and the reference radius on a chartmap; the
enclosed toroidal flux of `rho_g` for 6. Chartmap radii use `s = rho^2`, or
`(rho/rho_lcfs)^2` for `vmec_extended`/`vmec_to_wall` charts.

---

The equations behind canonical, Boozer, Meiss and Albert coordinates are in
{doc}`/model/coordinates`; the module map and the steps to add a field source
are in {doc}`/development/architecture`. This note documents the code paths:
types, routines, grids, units and conventions at each interface.

## 1. Coordinate systems

### 1.1 Interface (libneo)

Reference coordinates are a libneo `coordinate_system_t`
(`libneo_coordinates`). Every implementation provides

| Routine | Result |
|---|---|
| `evaluate_cart(u, x)` | Cartesian position $(x, y, z)$ |
| `evaluate_cyl(u, xcyl)` | cylindrical $(R, \varphi, Z)$ |
| `covariant_basis(u, e_cov)` | $3\times 3$ covariant basis $\partial\mathbf x/\partial u^i$ |
| `metric_tensor(u, g, ginv, sqrtg)` | $g_{ij}$, $g^{ij}$, $\sqrt g$ |
| `from_cyl(xcyl, u, ierr)` | inverse map from cylindrical coordinates |
| `cov_to_cart`, `ctr_to_cart` | vector components to Cartesian |

The run-wide instance is `reference_coordinates::ref_coords`, set by
`init_reference_coordinates(coord_input)` from the file type: a Boozer
chartmap or chartmap file gives `chartmap_coordinate_system_t` wrapped with
`vmec_RZ_scale` (`scaled_chartmap_coordinates`), a VMEC `wout` gives
`vmec_coordinate_system_t`.

### 1.2 VMEC coordinates

`vmec_coordinate_system_t` uses $(s, \vartheta, \varphi)$: normalised
toroidal flux, VMEC poloidal angle and geometric toroidal angle. $R$ and $Z$
come from `splint_vmec_data`; $x = R\cos\varphi$, $y = R\sin\varphi$. The
basis vectors are

$$
\mathbf e_{s,\vartheta} = \partial_{s,\vartheta} R\,\hat{\mathbf R}
  + \partial_{s,\vartheta} Z\,\hat{\mathbf z},\qquad
\mathbf e_\varphi = R\,\hat{\boldsymbol\varphi} + \partial_\varphi R\,\hat{\mathbf R}
  + \partial_\varphi Z\,\hat{\mathbf z}.
$$

`from_cyl` solves $(R, Z)(s, \vartheta) = (R_*, Z_*)$ at fixed $\varphi$ by
Newton iteration from $s \approx (d_\text{axis}/d_\text{boundary})^2$: at most
50 iterations, residual $10^{-10}$, step $10^{-12}$
(`libneo_coordinates_vmec.f90`). It can fail outside the plasma and near the
boundary ([#288](https://github.com/itpplasma/SIMPLE/issues/288)).

The NCSX spline derivative tests (`test_splined_field_derivatives`,
`test_bder_from_splines`, `test_magfie_refcoords_splines` and
`test_hcurl_from_dhcov_splines`) use angular multiplier 1 for their VMEC
coordinate fixture. They retain quintic splines, the 201 radial surfaces,
the field sampling grids and all finite-difference checks and tolerances.
This bounds the three VMEC coordinate spline arrays to 0.43 GiB per process.
CTest reserves memory for these and the full-resolution NCSX consumers with
`RESOURCE_GROUPS` (`mem_gb`, one slot per GiB of measured peak RSS rounded up).
See {doc}`/development/testing` for the generated resource spec
and the memory budget used by local tests and CI.

### 1.3 Chartmap coordinates

`chartmap_coordinate_system_t` reads a NetCDF file with Cartesian geometry
$x, y, z(\zeta, \vartheta, \rho)$ on a uniform grid over one field period,
dimensions `rho`, `theta`, `zeta` and attributes `num_field_periods`,
`zeta_convention`, `rho_convention`:

| `rho_convention` | Meaning of `rho` |
|---|---|
| `rho_tor`, `rho_pol` | $\sqrt{s}$ of toroidal or poloidal flux |
| `psi_tor_norm`, `psi_pol_norm` | normalised flux $s$ itself |
| `unknown` | geometric radius, e.g. from `map2disc` |

Two kinds of chartmap describe the same boundary with different interiors.
`vmec_to_chartmap.x` follows the VMEC flux surfaces (`rho_tor`, magnetic
axis at $\rho = 0$). `generate_chartmap_map2disc.py` fills the interior with a
conformal disc map (`unknown`, geometric centre at $\rho = 0$); it serves as a
smooth reference for Meiss coordinates. At equal nominal
$(\rho, \vartheta, \zeta)$ the two give different points and metrics; a
particle started at the same physical position follows the same orbit.
REFCOORDS/RK also accepts the geometric disk radius for its polar axis map,
without interpreting that radius as normalized flux.

**Extended Boozer chartmap.** A chartmap with `boozer_field = 1` also stores
the field in Boozer coordinates; the format is specified in
{doc}`/boozer-chartmap-schema`. Geometry, `Bmod`, `B_theta` and `B_phi` use
the uniform `rho` grid with $s = \rho^2$; `A_phi` uses a uniform `s` grid
(`radial_abscissa = "s"`); $A_\vartheta = \psi_\text{tor}\, s$ is linear in
$s$. `theta` and `zeta` exclude the periodic endpoint; the reader appends it
for the splines. The major radius is not stored: the reader takes the
$(\vartheta, \zeta)$ average of $\sqrt{x^2 + y^2}$ on the innermost surface
(cm in the file, metres in `new_vmec_stuff_mod::rmajor`). Both consumers use
`boozer_chartmap_io::read_boozer_chartmap`. Writers are
`export_boozer_chartmap` (libneo `boozer_converter.F90`, app
`export_boozer_chartmap.x`), `tools/gvec_to_boozer_chartmap.py` and
`tools/booz_xform_to_boozer_chartmap.py` (from `boozmn*.nc`; recovers
`torflux` from the geometry when `phi_b` is absent).

### 1.4 Cartesian coordinates

`cartesian_coordinate_system_t` (`src/coordinates/cartesian_coordinates.f90`)
is the identity in cm with unit metric. It is the native system of
`coils_field_t`.

### 1.5 Radial scaling

Splines in the integrator radius $r$ resolve the axis better than splines in
$s$. `src/coordinates/coordinate_scaling.f90` provides

| Type | Map | $dr/ds$ |
|---|---|---|
| `sqrt_s_scaling_t` | $r = \sqrt{s}$ | $1/(2r)$ |
| `identity_scaling_t` | $r$ = reference radius | 1 |

`get_default_scaling` (`src/field/field_splined.f90`) selects
`sqrt_s_scaling_t` for VMEC references and for chartmaps with
`psi_tor_norm`/`psi_pol_norm`, and `identity_scaling_t` for chartmaps whose
`rho` is already $\sqrt s$ or geometric. Covariant radial components are
multiplied by $ds/dr = 2r$ under `sqrt_s_scaling_t`
([#291](https://github.com/itpplasma/SIMPLE/issues/291)).

## 2. Field objects

### 2.1 Interface

Fields extend libneo `magnetic_field_t` (module `field_base`) and carry their
native coordinate system in `coords`:

```fortran
subroutine evaluate(self, x, Acov, hcov, Bmod, sqgBctr)
    real(dp), intent(in) :: x(3)                   ! native coordinates
    real(dp), intent(out) :: Acov(3)               ! covariant A_i
    real(dp), intent(out) :: hcov(3)               ! covariant h_i = B_i/B
    real(dp), intent(out) :: Bmod                  ! B
    real(dp), intent(out), optional :: sqgBctr(3)  ! sqrt(g) B^i
end subroutine
```

`field_from_file` (`src/field.F90`) chooses the class from the file content,
never from its name (`src/field/field_file_kind.f90`): an HDF5 file with
`input/physics/Nvol` and `output/Rbc` is a SPECTRE equilibrium; other HDF5 and
NetCDF files must be a field on a chartmap, a Boozer chartmap or a VMEC `wout`,
and an HDF5 file that is none of these stops with its root members listed. A
text file that starts with a point count followed by rows of x, y, z and
current is a coil file. Coil files and fields on a chartmap become a splined
field on `ref_coords`.

| Type | File | Native coordinates | `sqgBctr` |
|---|---|---|---|
| `vmec_field_t` | libneo `field_vmec.f90` | VMEC $(s,\vartheta,\varphi)$ | not implemented |
| `coils_field_t` | `src/field/field_coils.f90` | Cartesian | Cartesian $\mathbf B$ |
| `boozer_chartmap_field_t` | `src/field/field_boozer_chartmap.f90` | $(\rho, \vartheta_B, \varphi_B)$ | not implemented |
| `splined_field_t` | `src/field/field_splined.f90` | reference coordinates | not implemented |
| `spectre_field_t` | libneo `field_spectre.f90` | $(\rho_g, \vartheta, \zeta)$ | exact (section 6) |

`sqgBctr` is inconsistent across types
([#290](https://github.com/itpplasma/SIMPLE/issues/290)).

Chart-reference field splines use the chart's `num_field_periods`, independently
of VMEC initialization. Their default toroidal grid resolves one chart field
period with twice the chart toroidal sampling intervals, so the field need not
share the geometry's bandwidth. Explicit grid sizes and bounds take precedence. Coil inputs supply a
vacuum field only; a chart extending beyond the last closed flux surface does
not add the plasma contribution to that field.

The full field of a finite-pressure equilibrium inside and outside the plasma
comes as a field on a chartmap (libneo `libneo_chartmap_field`, written for a
frozen-current field by `frozen_current_chartmap.x`): the chart plus the
physical cylindrical components of $\mathbf A$ (G cm) and $\mathbf B$ (G) at
its nodes. `coord_input` must be the same chart (the field file is itself a
valid `coord_input`) with a $\rho$ or geometric radius.
`field_chartmap_nodes` forms $A_i = \mathbf A \cdot \mathbf e_i$, $B_R$,
$B^\varphi$, $B_Z$ and $|B|$ at the file's own nodes and splines them there
(`create_splined_field_from_nodes`), without resampling or a Biot-Savart
evaluation at start. The result is an ordinary splined field, so RK45 in
reference coordinates, Meiss and Albert coordinates and the symplectic
integrators all use it.

For RK guiding-centre orbits in reference coordinates (`isw_field_type = 5`,
`integmode <= 0`) on a chartmap `coord_input` whose radius is $\rho$ or
geometric, a coil file or a solved frozen-current HDF5 file (libneo
`frozen_current.x` `field_file`) as `field_input` is not splined as a field.
`init_field` instead builds guiding-centre tables (`field_gc_tables`): $|B|$,
$\sqrt g$, $\partial_j \log|B|$, $h_j$, $\sqrt g\,h^j$ and
$\sqrt g\,(\nabla\times\mathbf h)^j$ from the exact field and its Jacobian
at the chart nodes, as one cubic batch spline, so each `magfie` call is one
spline evaluation. Within two radial cells of the chart's inner edge the
same quantities come from a second table four times finer in $\rho$, and
$\sqrt g$ from the chart basis at the point: at the axis $\sqrt g \to 0$,
the contravariant parts are divided by it, and its interpolant on the chart
grid erred by up to 20 % there and could change sign on a 65-node chart
(#799). The choice follows the file content (`field_file_kind`:
a frozen-current file holds `u`, `kmax` and `coil_points`, a SPECTRE file
`input/physics/Nvol` and `output/Rbc`) and has no input key. In every other
case a solved frozen-current file as `field_input` stops with a pointer to
the converter.

`coils_field_t` evaluates Biot–Savart from libneo `neo_biotsavart`;
`create_coils_field` converts coil positions from m to cm and currents from A
to statA ($\times 2.99792458\times 10^{9}$), using one tenth of the
Gaussian segment kernel's speed of light in cm/s. The absolute field scale
is checked against the exact SI field on the axis of a square loop.

`boozer_chartmap_field_t` needs no VMEC initialisation;
`is_boozer_chartmap` selects this path. On load it scales `Bmod` by
`vmec_B_scale`, `B_theta` and `B_phi` by `vmec_B_scale*vmec_RZ_scale`, and
`A_phi` and `torflux` by `vmec_B_scale*vmec_RZ_scale**2`. GVEC equilibria
enter only through this path after conversion with
`tools/gvec_to_boozer_chartmap.py`; SIMPLE does not link GVEC.

`vmecpp_field` (`src/field/field_vmecpp.f90`) is the direct VMEC++ path. With
`SIMPLE_ENABLE_VMECPP=ON`, `netcdffile` may name a VMEC++ JSON input
(`.json`); `init_field` passes it to the ISO C geometry API
(`src/field/vmecpp_c_api/`), which runs VMEC++ in memory and keeps the
geometry handle. No `wout` is read or written. The API returns $R$, $Z$,
$\lambda$ and both flux profiles as ten-entry jets (value, first derivatives
in $(s,\vartheta,\zeta)$, all second derivatives); `magfie_vmecpp` forms the
covariant basis, metric, $B$, `bder` and `hcurl` from them without finite
differences, in VMEC coordinates and units. `isw_field_type` is set to
`VMECPP`. The handle is created once and destroyed on close.

VMEC++ upstream installs no C++ headers and exports no CMake package, so the
option fetches the sources with `FetchContent` at `VMECPP_GIT_TAG` and builds
them with SIMPLE. The option is off by default; an ordinary build never
fetches VMEC++. `VMECPP_TEST_DATA_DIR` defaults to the test data of the
fetched sources (matching input and `wout` pair for the parity tests):

```
cmake -S . -B build -GNinja -DCMAKE_BUILD_TYPE=Fast -DSIMPLE_ENABLE_VMECPP=ON
cmake --build build
ctest --test-dir build/test -R test_vmecpp
```

### 2.2 Splined field

`splined_field_t` resamples any field on the reference coordinates and then
forgets the source. `create_splined_field` (`src/field/field_splined.f90`):

1. `configure_spline_grid`: $62 \times 63 \times 64$ points in
   $(r, \vartheta, \varphi)$ over $r \in [10^{-12}, 1]$,
   $\vartheta \in [0, 2\pi]$, $\varphi \in [0, 2\pi/N_\text{fp}]$. For a
   chartmap reference it takes the chartmap grid size and $\rho$ range,
   pulled $0.1\,\Delta\rho$ inside the outermost surface, where the VMEC
   inversion can fail.
2. `get_default_scaling` (section 1.5).
3. `sample_spline_arrays` evaluates $A_i$, $h_i$ and $B$ at every node
   (OpenMP over $\varphi$), see section 4.
4. Gauge: subtract the value at the first node from each $A_i$.
5. `construct_batch_splines_3d`: quintic in all directions, periodic in the
   angles. Seven quantities: $A_r, A_\vartheta, A_\varphi, h_r, h_\vartheta,
   h_\varphi, B$.

At run time `evaluate_with_der` returns the seven values and their first
derivatives; `magfie_refcoords` adds the metric from `ref_coords`.

## 3. The `magfie` interface

`magfie_sub` (`src/magfie.f90`) evaluates the non-canonical field for RK45,
sampling, classification and diagnostics through a procedure pointer:

```fortran
subroutine magfie_base(x, bmod, sqrtg, bder, hcovar, hctrvr, hcurl)
    real(dp), intent(in) :: x(3)
    real(dp), intent(out) :: bmod, sqrtg
    real(dp), intent(out) :: bder(3), hcovar(3), hctrvr(3), hcurl(3)
end subroutine
```

| Output | Meaning |
|---|---|
| `bmod` | $B$ (G) |
| `sqrtg` | signed Jacobian $\sqrt g$ |
| `bder` | $\partial_i \ln B$ |
| `hcovar`, `hctrvr` | $h_i$, $h^i$ |
| `hcurl` | $(\nabla\times\mathbf h)^i$ |

`init_magfie(id)` sets the pointer; the ids `TEST = -1` to `SPECTRE = 6` are
the `integ_coords` values ({doc}`/user-guide/field-sources`). The pointer is
global ([#292](https://github.com/itpplasma/SIMPLE/issues/292)).

`magfie_refcoords` (id `REFCOORDS = 5`) works with any field installed by
`set_magfie_refcoords_field`:

1. `evaluate_with_der` gives $A_i$, $h_i$, $B$ and $\partial_j h_k$,
   $\partial_j B$ in scaled coordinates $x$.
2. `scaled_to_ref_coords` maps $x$ to reference $u$ with Jacobian
   $J = du/dx$.
3. `metric_tensor` and `covariant_basis` at $u$ give $g^{ij}$ and the
   orientation; $\sqrt g_x = \operatorname{sign}(\det \mathbf e)\,
   \sqrt{|g_u|}\, J$ (`signed_jacobian`).
4. $h^i = g_x^{ij} h_j$ with the scaled inverse metric
   (`inverse_metric_scaled`).
5. `compute_hcurl`: $(\nabla\times\mathbf h)^i = \epsilon^{ijk}\partial_j
   h_k/\sqrt g$, from `dh(j, k)` $= \partial h_k/\partial x_j$ (derivative
   index first). Fields without analytic derivatives go through
   `magfie_generic_refcoords`, which builds the same array by central
   differences.

On a VMEC reference the REFCOORDS state therefore carries $x_1 = \sqrt s$:
`set_refcoords_transform` points `ref_to_integ`/`integ_to_ref` at the
$s \leftrightarrow \sqrt s$ map, so `start.dat`, `sbeg` and all output keep
VMEC $s$. On a chartmap reference both maps are the identity.

## 4. Sampling a field on reference coordinates

`sample_spline_arrays` covers three cases.

- **VMEC source, VMEC reference**: evaluate at $(s, \vartheta, \varphi)$
  directly; apply the radial scaling to the covariant $r$ components.
- **VMEC source, other reference** (e.g. chartmap): $u_\text{ref} \to
  \mathbf x$ (`evaluate_cart`), then `find_vmec_coords_for_cart_point`
  converts $\mathbf x$ to cylindrical coordinates and calls the VMEC
  `from_cyl`; evaluate there, convert $A$ and $h$ to Cartesian vectors
  (`cov_to_cart`) and project on the reference basis,
  $A_i = \mathbf A\cdot\mathbf e_i$.
- **Cartesian source** (coils): evaluate at $\mathbf x$ and project the
  potential in the gauge that vanishes on the axis
  $\mathbf X_0(\varphi) = \mathbf x(r = 0, \varphi)$,

  $$
  A_i = \mathbf A\cdot\mathbf e_i - \partial_i\Phi, \qquad
  \Phi = \mathbf A(\mathbf X_0)\cdot(\mathbf x - \mathbf X_0).
  $$

  Without $\Phi$ the large vacuum potential multiplies every radial ripple of
  the chart, and the curl of the spline loses the field. `field_from_file`
  prints the largest relative error of $\nabla\times\mathbf A$ against
  Biot–Savart at 4096 points and warns above $10^{-2}$. On NCSX coils with the
  default grid it is $4.5\cdot10^{-3}$ for `axis_healing = 'legacy'` and
  $5\cdot10^{-2}$ for `'polyfit'`, which needs `canonical_grid_nr = 124`.

With a chartmap reference, symplectic and RK45 orbits can differ already in
$(\rho, \vartheta, \zeta)$; a difference seen in $(R, Z)$ is not
necessarily caused by the chartmap inversion.

## 5. Canonical coordinates

Canonical fields fill `field_can_t` (`src/field/field_can_base.f90`) with
$A_\vartheta, A_\varphi, h_\vartheta, h_\varphi, B$ and their first and
second derivatives in $(r, \vartheta, \varphi)$; the radial components of
$\mathbf A$ and $\mathbf h$ vanish by construction. The constructions are
module-level singletons: one canonical field per process
([#293](https://github.com/itpplasma/SIMPLE/issues/293)). They are written
during initialisation and read-only during tracing.

For a canonical guiding-centre state `(r, theta, phi, p_phi)`, the radial
rate includes the toroidal derivative of the poloidal canonical momentum.
Writing that momentum as `P` and the Hamiltonian as `H`, with subscripts
denoting partial derivatives at fixed other state variables, the rate is
`dr/dtau = -(H_theta + P_phi H_p_phi - P_p_phi H_phi)/P_r`.
The explicit and two-derivative integrators share this expression and its
symbolic Jacobian. In the Boozer special case, `P_phi` vanishes.

Gauss collocation reports endpoint field values by Hermite extrapolation of
its stage values and rates. After the final Newton correction, the geometric
field gradients are transported with their existing Hessians to the same
corrected stage coordinates before forming those rates; no additional field
evaluation is needed.

| Coordinates | File | $r$ | Construction |
|---|---|---|---|
| canonical flux | `src/field/field_can_flux.f90` | $s$ | libneo `vmec_to_can`, `can_to_vmec`, `splint_can_coord` |
| Boozer | `src/field/field_can_boozer.f90` | $s$ | libneo `splint_boozer_coord`, `vmec_to_boozer`, `boozer_to_vmec` |
| Meiss | `src/field/field_can_meiss.f90` | reference radius after scaling | radial ODE on a grid |
| Albert | `src/field/field_can_albert.f90` | $\rho = \sqrt{(A_\vartheta - A_0)/A_\text{norm}}$ | Meiss, then regrid |
| SPECTRE | `src/field/field_can_spectre.f90` | $\rho_g$ | Meiss per volume (section 6) |
| test | `src/field/field_can_test.f90` | $r$ | analytic circular tokamak |

libneo checks a VMEC file before it builds Boozer coordinates (radial force
balance and resolution) and stops when the file fails. `allow_poor_equilibrium
= .true.` with a non-empty `poor_equilibrium_reason` turns the stop into a
logged override, passed as `sfl_quality_config_t` to `get_boozer_coordinates`.

Canonical-flux construction and conversion share the selected, read-only field
object across OpenMP threads. The construction/conversion phase flag is also
shared and changes only outside the parallel regions; coordinate scratch
values remain thread-local. Workers therefore use the same field dispatch and
Newton stopping threshold as the calling thread. Field initialization must
finish before concurrent conversions begin.

`vmec_to_boozer` returns $\varphi_B$ in the first field period;
`ref_to_integ_boozer` adds back the whole periods of the reference angle, so a
start keeps its toroidal sector in the integrator and in every output derived
from it.

For Boozer chartmaps the Boozer splines come from the chartmap
(`load_boozer_from_chartmap`) and `integ_to_ref_boozer_chartmap` maps
$s \to \rho = \sqrt s$. The RK45 GPU path evaluates the same Boozer splines
on the device; `test_gpu_orbit_bench` compares it with the host.

**Radial component in Boozer coordinates.** The canonical form of Boozer coordinates needs $B_s = 0$.
SIMPLE leaves $B_s$ out, which is exact in vacuum fields and does not change the losses of an exactly
quasisymmetric field. Canonical flux (the default for equilibrium files), Meiss and Albert coordinates keep
it. At start SIMPLE prints a bound of the effect or a warning that none exists. The effect can be large:
in a two-period quasi-isodynamic configuration at 0.5 % beta, 1024 alpha particles (3.5 MeV,
start at $s = 0.3$) lose within 20 ms

| Integration coordinates | lost |
|---|---|
| canonical flux | 41 |
| Meiss | 41 |
| Boozer | 57 |

A Boozer chartmap holds no $B_s$, so finite-beta loss studies should start from the equilibrium file.

**Regular near-axis Boozer field.** With `field_can_mod`
`set_regular_axis_field(.true.)` before `init_field_can`, the libneo Boozer
builders (internal VMEC conversion and `load_boozer_from_chartmap`) also
construct `boozer_regular`: the same field in $X = \sqrt s\cos\vartheta_B$,
$Y = \sqrt s\sin\vartheta_B$, $\varphi_B$ with a $\vartheta$-independent axis
value, $A_\vartheta = \psi_\text{tor}\, s$ and $B_\vartheta = s\, i(\rho)$, $C^2$
through the axis (libneo#437). `evaluate_boozer_regular(x, y, phi, mode, rf)`
in `field_can_boozer` returns values and first/second derivatives in
$(X, Y, \varphi)$ and counts as one field evaluation. The switch is off by
default and only the Cartesian canonical chart uses it;
`test_boozer_regular_axis_field_{vmec,chartmap}` compare it with the polar
splines away from the axis.

**Meiss.** The construction needs only a toroidal covariant field component
that does not vanish, not flux surfaces, so VMEC, chartmap and coil fields on
any reference work. Phase 1 integrates the transformation ODE radially on the
`canonical_grid_*` grid (tolerance `canonical_ode_relerr`) and stores
$\lambda_\varphi$ and the gauge $\chi$ in batch splines; phase 2 samples
$A_\vartheta, A_\varphi, h_\vartheta, h_\varphi, B$ on the canonical grid.
The transforms are

$$
r = \text{scaled reference radius},\qquad \vartheta = \vartheta_c,\qquad
\varphi = \varphi_c + \lambda_\varphi(r, \vartheta_c, \varphi_c),
$$

`integ_to_ref_meiss` evaluates this directly; `ref_to_integ_meiss` solves
for $\varphi_c$ by Newton iteration (tolerance $10^{-12}$, at most 16
iterations). `diag_meiss.x` plots the stored components.

**Albert.** `init_albert` builds Meiss coordinates, maps $r \to \rho =
\sqrt{(A_\vartheta(r) - A_0)/A_\text{norm}}$ with the value $A_0$ on the axis and
$A_\text{norm} = \pm\max|A_\vartheta - A_0|$
(`src/field/psi_transform.f90`) and regrids all components to $\rho$. Then
$A_\vartheta = A_\text{norm}\rho^2$ is exact, where the constant $A_0$, a gauge, is
left out. The components vary like $\rho$ next to the axis, so a uniform grid in $\rho$
resolves them there, unlike one in $\rho^2$.
$A_\vartheta$ is not a flux function, so the $\rho$ grid runs up to
the largest edge value over all angles, with at most the spacing of the range
that every angle covers (up to $4 n_r$ points); it contains the whole plasma,
and at angles whose edge $\rho$ is smaller the components continue linearly beyond
the edge. `diag_albert.x` plots the four stored components at three radii
with fortplot (disabled without fortplot).

## 6. SPECTRE

SPECTRE/SPEC MRxMHD equilibria (HDF5) are read by libneo `spectre_reader`
(`load_spectre`); `field_input` is recognised by its groups `input/physics`
and `output` (`field::is_spectre_file`) and loaded by `create_spectre_field`,
which builds the stacked chart $\rho_g \in [0, M_\text{vol}]$, volume
$l = \min(\lfloor\rho_g\rfloor + 1, M_\text{vol})$. libneo `spectre_basis`
returns $(A_\vartheta, A_\zeta)$ and derivatives in the local coordinate
$s_l \in [-1, 1]$; the polynomial basis is valid beyond $|s_l| = 1$. The run
does not initialise VMEC. `init_spectre_field` (`src/simple_main.f90`) sets
$N_\text{fp}$, `fper` $= 2\pi/N_\text{fp}$ and `rmajor`, the $m = n = 0$
harmonic of $R$ on the outermost interface (m), so that `params_init` derives
$\Delta\tau$ as for VMEC.

The canonical Gauss-2 full-orbit evaluator in
`concept/fo_symplectic_proof/spectre_fo_gauss2.f90` retains the same smooth
embedding and vector potential. It caches field-constant angular factors and
shares radial profiles between Fourier modes. Preparation packs the nonzero
potential coefficient tuples without changing their mode/degree order; an
identically zero interface gauge is skipped as a whole. FortSym emits the fixed
geometry contractions and the two-component potential accumulation. The field-jet
call passes geometry's Fourier phases to the potential at the same point,
avoiding a second trigonometric evaluation. The internal metric path constructs
integer Fourier harmonics by complex-product recurrence from two fundamental
phases; FortSym proves the addition identities and emitted expressions. Sparse
high harmonics retain direct trigonometric evaluation. The public geometry
helper retains direct phases for the bitwise frozen-provider oracle; the hot
path also has an independent phase roundoff check and the Hamiltonian/map
oracles. Predictor and residual-only
stage evaluations request first-order field jets and a FortSym-generated
Hamiltonian leaf without Hessian outputs, including first-order radial-metric
and monitor leaves without unused second derivatives; Newton corrections and tangent maps
use the complete jets. The full Hessian uses the factored inverse-metric
identity generated and checked by FortSym; energy and force retain the original
first-order expressions. The generated array interface binds the scalar DAG
directly to arrays. Small stage evaluations run serially. Energy tests reuse
H at the next step's start and evaluate the final endpoint explicitly, retaining
the energy envelope and drift diagnostics at every accepted step.

### 6.1 Field lines

`src/field_line_spectre.f90` traces field lines inside one volume as a
one-degree-of-freedom Hamiltonian flow with time $\zeta$, coordinate
$\vartheta$ and momentum $\psi = A_\vartheta$; $s$ follows implicitly from
$\psi$:

$$
\frac{d\vartheta}{d\zeta} = -\frac{\partial_s A_\zeta}{\partial_s A_\vartheta},
\qquad
\frac{d\psi}{d\zeta} = \partial_\vartheta A_\zeta
 - \partial_\vartheta A_\vartheta\,\frac{\partial_s A_\zeta}{\partial_s A_\vartheta}.
$$

The map is semi-implicit symplectic Euler: Newton on $s$ for the momentum
update (analytic Jacobian, $|F| < 10^{-13}$), then explicit $\vartheta$ and
$\zeta$ updates. `spectre_poincare.x` (`app/spectre_poincare.f90`) reads
`spectre_poincare.in` and writes `poincare_vol<N>.dat` (seed, section, $s$,
$\vartheta$, $R$, $Z$) and `iota_vol<N>.dat` (least-squares rotational
transform) at $\zeta_0 + 2\pi k/N_\text{fp}$. $R, Z$ come from the interface
Fourier blend `spectre_rz`: linear in $s$ between interfaces, $\bar s^{m}$
in the axis volume.

### 6.2 Guiding centre, RK45 (`integmode = 0`)

`magfie_spectre` (`src/magfie.f90`) evaluates on $(\rho_g, \vartheta,
\zeta)$. One call of libneo `spectre_evaluate_der` gives $B$, $h_i$, the exact
$\sqrt g\,B^i$ and the derivatives of $B$ and $h_i$; the chart supplies
$g_{ij}$ and $\partial_k g_{ij}$. `bder` and `hcurl` follow analytically;
libneo returns $\partial h_i/\partial x_j$ with the component index first,
so `magfie_spectre` transposes it for `compute_hcurl`. Derivatives are taken
inside volume $l$, so the jump of $B$ at an interface never enters a drift.

The field is SI; the conversion to Gaussian units is in one block:

| Quantity | Factor | Reason |
|---|---|---|
| `bmod` | $10^4$ | T to G |
| `sqrtg` | $10^6$ | $L^3$, m to cm |
| `hcovar` | $10^2$ | $L$ |
| `hctrvr` | $10^{-2}$ | $1/L$ |
| `bder` | 1 | chart is dimensionless |

`sample_spectre_surface` (`startmode = 1`) samples the surface
$\rho_g$ = `sbeg(1)` with probability $\propto |\mathbf e_\vartheta \times
\mathbf e_\zeta|$ on the $(\vartheta, \zeta)$ nodes, uniform speed and random
pitch; `start.dat` holds $(\rho_g, \vartheta, \zeta)$ directly. It also sets
`bmin`, `bmax`, `bmod00`. The single-volume RK45 path (`src/spectre_orbit.f90`)
clamps evaluation at the boundary, reflects at the axis and absorbs at
$\rho_g = 1$. Multi-volume fields require `integmode > 0`.

### 6.3 Guiding centre, symplectic per volume (`integmode > 0`)

In SPECTRE coordinates the gauge $A_s = 0$ holds, but $h_s \neq 0$ (the
metric is not diagonal), so the guiding-centre one-form keeps a
$\rho_\parallel B_s\,ds$ term. The Meiss angle $\zeta_c$ with
$\partial_s\lambda = -B_s/B_\zeta$ and the gauge $\chi$ with
$\partial_s\chi = (\partial_s\lambda) A_\zeta$ remove both $A'_s$ and $B'_s$,
so the flow is canonical in $(\rho_g, \vartheta_c, \zeta_c)$.

`construct_spectre_coordinates` runs `init_meiss` and
`get_meiss_coordinates` once per volume on the smooth slab
$r \in [l-1, l]$ (volume 1 from $r = 10^{-3}$, avoiding the axis) with
identity radial scaling, on the grid `spectre_ncon_r` $\times$
`spectre_ncon_th` $\times n_\varphi$ (default $48 \times 48$).
`harvest_meiss_volume` moves the splines (`move_alloc`) into a
`meiss_volume_t` slot. `spectre_ncon_phi = -1` (default) uses
$n_\varphi = 32$ for fields with toroidal harmonics and `AXISYM_NPHI` $= 8$
for axisymmetric fields; a positive value is used as given. The quintic
coefficients take $n_q \cdot 6^3 \cdot n_r n_\vartheta n_\varphi$ doubles per
volume, which dominates peak memory; the axisymmetric clamp saves about a
factor 4. `set_spectre_construction_grid` passes the grid because
`field_can_*` cannot use `params` without a dependency cycle.

The construction stays in SI; `evaluate_spectre_can` converts values and
derivatives: $B$ by $10^4$, $h_\vartheta, h_\varphi$ by $10^2$,
$A_\vartheta, A_\varphi$ by $10^8$ (T m$^2$ to G cm$^2$), so that
$\sqrt g = (h_\varphi A_\vartheta' - h_\vartheta A_\varphi')/B$ is in
cm$^3$ as in `magfie_spectre`. It evaluates volume $l$; `integ_to_ref` and
`ref_to_integ` apply that volume's $\lambda_\varphi$ with identity radius.
Field evaluation keeps a $C^1$ radial extension past each volume edge for
Newton trials (bound $\rho_g = M_\text{vol} + 1$); this is not a crossing
model. Loss is located at $\rho_g = M_\text{vol}$.

### 6.4 Full orbit near interfaces

With `crossing_level = 3` (default), multi-volume tracing switches to full
orbit near interior interfaces and the outer boundary; the switch rules are
in {doc}`/development/design/spectre-interface-crossing`. A launch whose
gyro-offset places the particle outside is an immediate loss at zero time.

`src/spectre_fo_field.f90` splines $R$, $Z$, $A_\vartheta$ and $A_\zeta$ per
volume on `spectre_fo_grid` (default $32 \times 64 \times 32$ in
$\rho, \vartheta, \zeta$ per period; seven $\zeta$ planes for axisymmetric
fields). Basis vectors and $\mathbf B$ follow from the spline derivatives
with libneo's positive metric Jacobian. The orbit advances logical position
by $d\mathbf u/dt = \mathbf E^{-1}\mathbf v$ and Cartesian velocity by the
Lorentz force, so RK stages need no coordinate inversion. Near the volume-1
axis a regular table in $(\xi, \eta) = \rho_g(\cos\vartheta, \sin\vartheta)$
of $R$, $Z$ and three potential components, with
$2\max(3, n_\rho/4) + 1$ points per transverse direction, replaces the polar
splines; the two join over $0.05 < \rho_g < 0.1$, including the derivative of
the blending weight. The tables are built before the parallel region, shared
read-only and released on reinitialisation. Results must be converged in
the spline grid as well as in the time step.

## 7. libneo entry points

| Routine | Use |
|---|---|
| `spline_vmec_data`, `splint_vmec_data` | VMEC splines and their evaluation |
| `vmec_to_boozer`, `boozer_to_vmec`, `splint_boozer_coord` | Boozer coordinates |
| `set_boozer_regular_enabled`, `eval_boozer_regular` | regular near-axis Boozer field |
| `vmec_to_can`, `can_to_vmec`, `splint_can_coord` | canonical flux coordinates |
| `make_vmec_coordinate_system`, `make_chartmap_coordinate_system`, `detect_refcoords_file_type` | reference coordinates |
| `create_spectre_field`, `spectre_evaluate_der` | SPECTRE fields |

`init_vmec` (`src/simple.f90`) calls `spline_vmec_data`, then `stevvo` for
$R_0$ and $N_\text{fp}$ (`fper` $= 2\pi/N_\text{fp}$), then
`volume_and_B00`.

## 8. Orbit-level interfaces

### 8.1 Canonical frequencies

`orbit_frequencies::compute_canonical_frequencies(tracer, initial_state,
options, result)` takes an initialised `tracer_t` (`dtaumin`, `v0`, `relerr`,
`integmode` set) and a state $(s, \vartheta, \varphi, v/v_0, \lambda)$ in
integration coordinates. It copies the tracer, so the caller's orbit state
does not advance. The result holds the bounce or transit frequency
$\omega_b = 2\pi/T > 0$ and the mean toroidal frequency
$\omega_\varphi = \Delta\varphi/T$ (rad/s, period in s). The flat wrapper
`compute_canonical_frequencies_flat` in `simple_main` takes a reference
state and is what f90wrap and `pysimple.compute_canonical_frequencies` call.

### 8.2 Initial states from invariants

`src/orbit_invariants.f90` maps the axisymmetric guiding-centre invariants
$(H_0, J_\perp, p_\varphi)$ to starting states and back, outside the
tracing loop. With $p = v/v_0$ and $\lambda = v_\parallel/v$,

$$
H_0 = p^2,\qquad J_\perp = \frac{p^2(1-\lambda^2)}{B},\qquad
\psi_*^\text{native} = A_\varphi + \rho_0\, p\lambda\, h_\varphi
 = \frac{c}{q} P_\varphi .
$$

No electrostatic potential enters. $\psi_*$ has magnetic-flux units; for VMEC
$A_\vartheta$ is the toroidal and $-A_\varphi$ the poloidal flux. The public
$p_\varphi$ uses a portable gauge,

$$
p_\varphi = \epsilon_\psi\,(\psi_*^\text{native} - A_{\varphi,\text{axis}}),
\qquad \epsilon_\psi = \operatorname{sign}(A_{\varphi,\text{edge}} - A_{\varphi,\text{axis}}),
$$

so its flux part is zero on axis and grows outward. `axis_flux_native` and
`edge_flux_native` are $A_\varphi$ on the axis and at the LCFS (for an
extended chartmap at `rho_lcfs`). POTATO values convert as
$p_\varphi = \operatorname{sign}(\psi_\text{edge} - \psi_\text{axis})
(\psi_*^\text{POTATO} - \psi_\text{axis})$; with $a = v_0^\text{POTATO} /
v_0^\text{SIMPLE}$, $H_0^\text{SIMPLE} = a^2 H_0^\text{POTATO}$ and
$J_\perp^\text{SIMPLE} = a^2 J_\perp^\text{POTATO}$. The symplectic state is
encoded by `encode_symplectic_state` ({doc}`/model/guiding-centre`).

The inverse searches the section $\nabla\psi \times \nabla B = 0$ (the $B$
extrema on each flux surface in axisymmetry) on both branches
$\sigma = \operatorname{sign} v_\parallel$ and returns every regular root,
ordered by major radius from the high- to the low-field side (POTATO's
$R_c$), with branch, sign and minimum/maximum metadata. No root is singled
out: several section points can belong to one orbit, and "inner"/"outer"
are topological classes, not field sides (Buchholz et al., J. Phys.: Conf.
Ser. 2397, 012012 (2022),
[doi:10.1088/1742-6596/2397/1/012012](https://doi.org/10.1088/1742-6596/2397/1/012012)).
Entry points: `invariants_from_state`, `states_from_invariants`,
`potato_to_simple_invariants`; the flat wrappers in `simple_main` convert
coordinates and add $R_c$ for Python.
