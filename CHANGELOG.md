# Changelog

Changes of results, defaults and stop conditions, newest first. The numbers come from
running every commit since v1.7.0 on 54 configurations of 128 particles (1 ms, four
integration coordinates, coils, chart maps, SPECTRE, full and Pauli orbits, collisions)
and comparing it with the commit before. Commits that are not listed gave identical
results or differ by rounding, below 1e-10 in s for orbits that do not amplify it.

## Unreleased, since v2.0.0

| Commit | Change | Effect | Previous behaviour |
|---|---|---|---|
| (this change) | A VMEC file whose radial current exceeds 1 % of the grad-B drift is traced without this current. libneo solves lambda again with more modes on the same surfaces and keeps the field of the file where surfaces cross | **Losses change for such files.** In the published Landreman-Paul QA file 112 instead of 151 of 2048 alphas are lost in 10 ms, and 113 if the equilibrium is solved with more modes. Files below 1 % give identical results | `remove_radial_current = .false.` |
| (this change) | RK45 (`integmode = 0`) with automatic steps starts anew 4 to 20 times per turn instead of 256 times, unless collisions, a wall or orbit output need the short intervals | Tracing takes 1/28 of the time in the Landreman-Paul QA file, 512 alphas for 1 ms. The tolerance now sets the steps. Loss times change within it | `npoiper2 = 256` |
| (this change) | `loss_error.dat` also for RK45, by a tolerance 32 times smaller, which halves its steps. An automatic tolerance falls if the losses change by more than the accepted error | One more comparison. RK45 had none | `check_losses = .false.` |
| (this change) | A warning for `rk_table = 'vern6'` beyond 10 ms | By rounding it loses 15 more of 2048 alphas in ARIES-CS within 1 s | no warning |
| [8175d30c](https://github.com/itpplasma/SIMPLE/commit/8175d30c) (#934) | A radial current of the equilibrium file, which no equilibrium has, always causes a warning, at the start by libneo and at the end of the run | Files with too few Fourier modes lose the wrong number of alphas in all coordinates. The published Landreman-Paul QA file loses 151 of 2048 in 10 ms, and 113 if it is solved with 8 instead of 5 poloidal modes | no warning, defect |
| [8175d30c](https://github.com/itpplasma/SIMPLE/commit/8175d30c) (#934) | `loss_error_equilibrium.dat` contains the change of the losses without this current on the same flux surfaces | One more comparison, which adds about half of the tracing time above a radial drift of 0.3 % of the grad-B drift. The losses of the run stay the same | not applicable |
| [8175d30c](https://github.com/itpplasma/SIMPLE/commit/8175d30c) (#934) | `loss_error_radial.dat` is also written if the file has a radial current above 0.1 %, and its description names canonical flux coordinates as the cause | It contained this effect already and attributed it to the radial field component | attribution, defect |
| [217e702f](https://github.com/itpplasma/SIMPLE/commit/217e702f) (#933) | `rk_table` selects the explicit method of `integmode = 23`: orders 3 to 8, among them Cash-Karp, Dormand-Prince and DOP853 | New option. The default is RK4 as before | not applicable |
| [217e702f](https://github.com/itpplasma/SIMPLE/commit/217e702f) (#933) | `npoiper2 = 0` with `integmode = 23` takes as many steps as a pilot without energy correction needs, from 4 upwards | RK4 takes fewer steps in smooth fields and more in W7-X. The pilot could not see its errors before | `npoiper2` |
| [217e702f](https://github.com/itpplasma/SIMPLE/commit/217e702f) (#933) | `relerr = 0`, the new default, is 1e-13 for the Newton solves and for RK45 (`integmode = 0`) the largest tolerance that the trace time allows | RK45 took 1e-13 too, which only cost time | `relerr = 1d-13` |

## v2.0.0, since v1.7.0

| Commit | Change | Effect | Previous behaviour |
|---|---|---|---|
| [4e15bf1a](https://github.com/itpplasma/SIMPLE/commit/4e15bf1a) (#923) | `simple_main.f90` is split into 12 modules | Results are identical | not applicable |
| [44cdfbc2](https://github.com/itpplasma/SIMPLE/commit/44cdfbc2) (#922) | 17 keys of `&config` are removed. A run that sets one stops and names the replacement | `isw_field_type` is `integ_coords`, with the same values. The other keys had no effect or a newer replacement ([list](docs/input-reference.rst)) | the replacement in the message |
| [44cdfbc2](https://github.com/itpplasma/SIMPLE/commit/44cdfbc2) (#922) | `tools/check_input.py` accepts RK4, `startmode = 8` and the collision models `pitch_only` and `full_no_pitch` | It rejected valid inputs | none, defect |
| [44cdfbc2](https://github.com/itpplasma/SIMPLE/commit/44cdfbc2) (#922) | The slowing-down curve of `pysimple` has 1001 instead of 100000 points | The energy differs by at most 8e-5 of the birth energy | none |
| [246a4182](https://github.com/itpplasma/SIMPLE/commit/246a4182) (#925) | `tools/gvec_to_boozer_chartmap.py` evaluates GVEC at rho = 1e-3 and writes the poloidal mean on the axis | Since d268d040 the tool stopped with an error | none, defect |
| [51fde13a](https://github.com/itpplasma/SIMPLE/commit/51fde13a) (#921) | The error bands in `loss_error.dat` contain the lost fraction | Rounding. On an M3 Ultra the lower limit was 1e-19 while no marker was lost | none, defect |
| [50ff2fa5](https://github.com/itpplasma/SIMPLE/commit/50ff2fa5) (#919) | An adaptive Runge-Kutta step that replaces a failed symplectic step uses the field of the edge outside of it. The splines grow without bound there | Such steps failed next to the edge, and the marker was held there instead of leaving. With 16 steps per turn 63.0 % instead of 51.8 % of 2048 alphas from s = 0.6 are lost in NCSX in 1 ms, as with 256 steps. Few markers were held at default settings, and `meiss_coils` changes by 1e-6 for one of them | none, defect |
| [50ff2fa5](https://github.com/itpplasma/SIMPLE/commit/50ff2fa5) (#919) | RK4 with collisions changes the energy of a marker by the collision itself, not by the rounded field at the new position | The canonical momentum after 0.1 ms differs from double precision by 3e-8 instead of 5e-7, relative | none |
| [50ff2fa5](https://github.com/itpplasma/SIMPLE/commit/50ff2fa5) (#919) | `collision_model = 'pitch_only'` scatters at the rate of the current speed also with coarse collision steps | The scattering was too fast if the particle would slow down within a collision step, at most by a factor of about 2. Default steps are much shorter | none, defect |
| [50ff2fa5](https://github.com/itpplasma/SIMPLE/commit/50ff2fa5) (#919) | The Lobatto scheme (`integmode = 15`) returns the radius that belongs to its other coordinates | The radius had an error of second order, 5e-6 instead of 8e-9 after one step of 1/48 turn. The orbit is the same | none, defect |
| [2eec1e17](https://github.com/itpplasma/SIMPLE/commit/2eec1e17) (#918) | The grid of the flux and Boozer angles is refined until the radial drift is resolved ([libneo 1ca4007b](https://github.com/itpplasma/libneo/commit/1ca4007b), [f0101255](https://github.com/itpplasma/libneo/commit/f0101255), [c1e7aa85](https://github.com/itpplasma/libneo/commit/c1e7aa85)) | At high beta these angles are compressed. In four public equilibria of 3 to 5 % beta the losses of 2048 alphas in 20 ms change by up to 8 percentage points and then agree with Meiss coordinates and with VMEC coordinates without tables, for example 795 to 962 lost where these give 946 and 955. Equilibria with a resolved table keep their results. The golden record `canonical` changes, because its `multharm = 3` is refined | none. Meiss coordinates were not affected |
| [2eec1e17](https://github.com/itpplasma/SIMPLE/commit/2eec1e17) (#918) | `npoiper2 = 0`, the new default, chooses the steps from the trace time and the accepted error `step_error` | Runs take fewer steps, for example 84 in W7-X for 1 s. Of 1024 alphas in each of 211 equilibria 11.17 % instead of 11.11 % are lost after 1 s, because the steps are coarser. A smaller `step_error` removes this | `npoiper2 = 256` |
| [2eec1e17](https://github.com/itpplasma/SIMPLE/commit/2eec1e17) (#918) | Runs without collisions trace some markers again and write the effect of the steps and of the radial field component to `loss_error.dat`, `loss_error_radial.dat` and `results.nc` | Such runs take about 1.7 times as long on a CPU and 2.7 times on a GPU, and up to about 4 and 8 times after a repetition with finer steps. The comparison in flux coordinates adds to this. They warn, or take finer steps, if the losses change | `check_losses = .false.` |
| [2eec1e17](https://github.com/itpplasma/SIMPLE/commit/2eec1e17) (#918) | At the start of a run from a VMEC file the field table is compared with the file | A warning if its error exceeds the accepted one | none |
| [2eec1e17](https://github.com/itpplasma/SIMPLE/commit/2eec1e17) (#918) | A full orbit beyond the edge is always found on the edge ([libneo bca6a6ad](https://github.com/itpplasma/libneo/commit/bca6a6ad)) | It is lost in the step in which it leaves. Before, 24 of 800 positions just beyond the edge were found inside, and the orbit could end some steps later | none, defect |
| [2eec1e17](https://github.com/itpplasma/SIMPLE/commit/2eec1e17) (#918) | A restarted run with collisions counts thermalized markers as confined until its end | The confined fraction after a restart was too low by the markers that had thermalized before it | none |
| [77263504](https://github.com/itpplasma/SIMPLE/commit/77263504) (#917) | `results.nc` is written by default and holds all settings, checksums and revisions. `tools/repeat_run.py` repeats a run from it | Without `deterministic` the run draws one seed for all random streams, so collisions do not depend on the threads. With it nothing changes | `output_results_netcdf = .false.` |
| [06b2d8dd](https://github.com/itpplasma/SIMPLE/commit/06b2d8dd) (#916) | GPU runs start CUDA beside the set-up and count the confined markers once at the end | Results are identical. A run takes about 0.3 s less | not applicable |
| [550bd916](https://github.com/itpplasma/SIMPLE/commit/550bd916) (#915) | Derivatives of the Meiss coordinates come from differential equations of their own. The tables of flux and Meiss coordinates are exactly periodic | The differences used before were less accurate in strongly shaped devices. Where the first and last line of a table differed by rounding, runs fell back to the slower scalar steps. Goldens of Meiss, Albert and SPECTRE change. The Meiss set-up takes about twice as long | none |
| [7d96758b](https://github.com/itpplasma/SIMPLE/commit/7d96758b) (#913) | New libneo with Boozer tables from the inverted angle map ([libneo 36d538dc](https://github.com/itpplasma/libneo/commit/36d538dcbbdfce89a52aa6b1e7e8923c16b02ff2)) | \|B\| in Boozer coordinates was wrong next to the edge of strongly shaped devices. Weakly shaped devices change by the error of the tables | none, defect |
| [227745d9](https://github.com/itpplasma/SIMPLE/commit/227745d9) (#912) | The derivatives of the canonical flux coordinates come from differential equations of their own instead of differences over the grid | Differences left a parallel current that does not exist. In two finite-beta stellarators 577 instead of 530 and 707 instead of 657 of 1024 alphas stay confined after 1 ms | none, defect |
| [c4a36980](https://github.com/itpplasma/SIMPLE/commit/c4a36980) (#911) | The poloidal angle of the canonical flux coordinates is found where the VMEC angle is steep | Affects v1.6.0 to v1.7.0. In one strongly shaped device 653 instead of 684 of 2048 alphas are lost after 1 ms | none, defect |
| [46e78e4e](https://github.com/itpplasma/SIMPLE/commit/46e78e4e) (#909) | The guiding-centre tables of coil fields on a chart are finite on the axis | Since d268d040 every marker with `integ_coords = 5` in such a field stopped at its first step with exit code 104 | none, defect |
| [a7487624](https://github.com/itpplasma/SIMPLE/commit/a7487624) (#908) | Measured masses for `n_d = 2, 3, 4` instead of whole multiples of the proton mass | The 3.5 MeV alpha was 0.69 % too heavy, its step in gyroradius 0.34 % too large. Of 1024 alphas, 27 had another fate in W7-X after 1 ms than in ESSOS, now 6 | `n_d = 4.0001` |
| [5770b686](https://github.com/itpplasma/SIMPLE/commit/5770b686) (#905) | All kernels are generated with one FortSym revision | Rounding. The scalar path is up to 8 % faster | none |
| [b4d3cfd9](https://github.com/itpplasma/SIMPLE/commit/b4d3cfd9) (#907) | New libneo with a faster set-up of Boozer coordinates | Rounding. The set-up for W7-X takes half the time | none |
| [ab7d2398](https://github.com/itpplasma/SIMPLE/commit/ab7d2398) (#904) | Procedures and switches without a caller are removed | Results do not change | not applicable |
| [d268d040](https://github.com/itpplasma/SIMPLE/commit/d268d040) (#903) | Radial grids start on the axis, \|B\| has one value there, and one routine takes the steps across the axis | Alphas born at s < 1e-6 in canonical flux coordinates stopped moving next to the axis. \|B\| on the axis varied by 2e-4 with the poloidal angle in Boozer coordinates. Elsewhere loss times move by up to 8e-5 of the trace. Exit code 4 no longer occurs | none, defect |
| [7e6ca6bb](https://github.com/itpplasma/SIMPLE/commit/7e6ca6bb) (#902) | The CPU takes the steps in double precision for the GPU, and Newton stops at the rounding level | Losses agree within the statistical error. 100 ms traces on the GPU are 2 to 5 times faster | none |
| [8e963468](https://github.com/itpplasma/SIMPLE/commit/8e963468) (#901) | `loss_tau` and `max_weighted_loss` work with every method on every device. `gpu_method = 'dopri'` and `'cash-karp'` and ten `gpu_*` keys are removed | The weighted loss agrees within the statistical error, 0.0556 instead of 0.0564 | `gpu_method = 'midpoint'`, `loss_tau` replaces `gpu_loss_tau` and `max_weighted_loss` replaces `gpu_maxloss` |
| [1177d8d7](https://github.com/itpplasma/SIMPLE/commit/1177d8d7) (#900) | Midpoint steps next to the axis that change the energy are rejected | Alphas born at s < 0.01 in Meiss coordinates: 50 of 2048 had a wrong speed, by up to 83 %. 2 of 4096 markers from s = 0.3 ended unresolved after 1 s | none, defect |
| [aea8fa9b](https://github.com/itpplasma/SIMPLE/commit/aea8fa9b) (#899) | The weights of the splines in single precision sum to exactly 0 and 1 | Midpoint runs in single precision lost speed, 0.3 % per second in NCSX, which added about 2 % to the losses after 1 s. Now below 2e-4 per second | none, defect |
| [3755f785](https://github.com/itpplasma/SIMPLE/commit/3755f785) (#898) | RK4 is generated for the CPU, CUDA and Metal. `gpu_method = 'euler'`, `gpu_mode = 'benchmark'` and `SIMPLE_ENABLE_OPENACC` are removed | RK4 is up to 2.2 times faster on the GPU. Single RK4 orbits outside Boozer and canonical flux coordinates change, because the limit on the squared pitch for the energy correction is 0.005 instead of 0.01 | `gpu_method = 'midpoint'` replaces `'euler'` |
| [2b9a80f3](https://github.com/itpplasma/SIMPLE/commit/2b9a80f3) (#897) | A C++ compiler is needed only for CUDA, Metal, CGAL and VMEC++ | Results do not change | not applicable |
| [3fd5dc81](https://github.com/itpplasma/SIMPLE/commit/3fd5dc81) (#896) | A run with collisions stops if `densi1`, `densi2`, `tempi1`, `tempi2` or `tempe` is set in `&config` | These keys never had an effect. The plasma was that of `&profiles` | set the plasma in `&profiles` |
| [ae5528e4](https://github.com/itpplasma/SIMPLE/commit/ae5528e4) (#895) | The steps of the CPU, CUDA and Metal are generated from one program. On Metal the CPU takes the steps that need double precision | Same orbits and losses within the rounding of single precision, 1.4 to 2.3 times faster per step | not applicable |
| [47ccefb9](https://github.com/itpplasma/SIMPLE/commit/47ccefb9) (#894) | New build option `SIMPLE_ENABLE_METAL` for the GPU of a Mac. `gpu_backend` defaults to `'auto'` instead of `'cuda-native'` | CUDA runs do not change | not applicable |
| [86b2b339](https://github.com/itpplasma/SIMPLE/commit/86b2b339) (#893) | Collisions run in the vector registers and on the GPU. They act `npoiper2/collision_interval` times per field period, 16 by default, instead of after every step. Random numbers are a hash of seed, marker and step. The background is tabulated on 4097 instead of 101 radii | Single markers follow other random paths with the same statistics. W7-X, 1024 alphas, 100 ms: 358 instead of 364 lost in flux coordinates, 368 instead of 366 in Boozer coordinates, error 15 | `cpu_method = 'midpoint64'` and `collision_interval = 1` for one kick per step |
| [fb74092d](https://github.com/itpplasma/SIMPLE/commit/fb74092d) (#892) | Full orbits and Pauli particles run on the GPU. The midpoint kernel in double precision is removed there | Losses do not change | `cpu_method = 'midpoint64'` on the CPU |
| [94407c23](https://github.com/itpplasma/SIMPLE/commit/94407c23) (#891) | Full orbits and Pauli particles in Boozer coordinates run in the vector registers of the CPU | W7-X, 256 alphas, 1 ms: 22 instead of 21 lost full orbits, 19 instead of 25 lost Pauli particles, error 5 | `cpu_method = 'midpoint64'` |
| [13055701](https://github.com/itpplasma/SIMPLE/commit/13055701) (#890) | The step limit of full orbits and Pauli particles is checked for all markers before the tracing starts | The run stops earlier and names a step count that suffices for all markers | raise `npoiper2` |
| [0aef7674](https://github.com/itpplasma/SIMPLE/commit/0aef7674) (#888) | RK4 no longer restores the energy that collisions take from a marker, in canonical flux and Boozer coordinates | W7-X, 1024 alphas, 100 ms: 231 lost before, 364 to 366 with the midpoint rule | none, defect |
| [ec5ce7fd](https://github.com/itpplasma/SIMPLE/commit/ec5ce7fd) (#885) | Warning for symplectic Euler with too few steps | Results do not change | not applicable |
| [ef50e3db](https://github.com/itpplasma/SIMPLE/commit/ef50e3db) (#884) | Midpoint and Euler runs in Meiss and Albert coordinates stop when the step does not resolve the field lines of these coordinates | 212 instead of 180 of 2048 alphas were lost at 24 steps | raise `npoiper2` |
| [50b5cbee](https://github.com/itpplasma/SIMPLE/commit/50b5cbee) (#883) | Plain loss runs with the midpoint rule on the CPU trace 4 to 16 markers at once in single precision. `gpu_method = 'auto'` selects the midpoint rule instead of RK4 in Meiss and Albert coordinates | 6 to 8 times faster. Same lost particles in 4 x 4096 alphas after 10 ms. End points differ by 1.2e-7 sqrt(n) in s after n steps, and by more for orbits that amplify rounding | `cpu_method = 'midpoint64'`, bit for bit in all 54 configurations |
| [d3d70ba3](https://github.com/itpplasma/SIMPLE/commit/d3d70ba3) (#880) | GPU loss runs use the midpoint rule in single precision by default instead of double precision | Same losses within the statistical error up to 1 s, 7 to 8 times faster | `gpu_method = 'midpoint64'` |
| [2adb1c52](https://github.com/itpplasma/SIMPLE/commit/2adb1c52) (#879) | `integ_coords = 5` on a VMEC file uses a flux-aligned splined field | Particles were carried across flux surfaces before. RK45 in reference coordinates changes by 2e-5 in s | none, defect |
| [e5caf5bd](https://github.com/itpplasma/SIMPLE/commit/e5caf5bd) (#878) | RK45 keeps markers whose rejected trial step crossed the axis, and stops when `relerr` is too loose for the trace time | RK45 only | lower `relerr` |
| [a4620fe5](https://github.com/itpplasma/SIMPLE/commit/a4620fe5) (#877) | New `integmode = 23` and `gpu_method = 'rk4'`, stopped above the step limit for the trace time | New option | not applicable |
| [e45816d4](https://github.com/itpplasma/SIMPLE/commit/e45816d4) (#875) | Symplectic guiding-centre runs stop when the step does not resolve the wells of B | NCSX confined 46 % instead of 74 % at 12 steps | raise `npoiper2` |
| [33525fd4](https://github.com/itpplasma/SIMPLE/commit/33525fd4) (#874) | Full orbits stop when the step does not resolve the gyration | Reactor-size devices need about 3000 steps, not the default 256 | raise `npoiper2` |
| [0af69285](https://github.com/itpplasma/SIMPLE/commit/0af69285) (#873) | Pauli runs stop when the step makes the gyration unstable, and markers with regular gyration are no longer restarted | `orbit_model = 8` | change `npoiper2` |
| [4c86c561](https://github.com/itpplasma/SIMPLE/commit/4c86c561) (#872) | Albert field tables continue linearly beyond the edge | Albert coordinates lost particles that never reach the edge. Loss times change by up to 7 % of the trace time, for half of the particles by less than 1e-7 | none, defect |
| [810d28f7](https://github.com/itpplasma/SIMPLE/commit/810d28f7) (#869) | Pauli particles that begin to gyrate restart on their guiding centre instead of ending with exit code 105 | `orbit_model = 8` | none |
| [ab2427e3](https://github.com/itpplasma/SIMPLE/commit/ab2427e3) (#867) | Random markers and collisions with nvfortran equal those with gfortran | nvfortran builds only | none, defect |
| [cd640cb8](https://github.com/itpplasma/SIMPLE/commit/cd640cb8) (#864) | The midpoint step solves 4 instead of 5 equations | Rounding, 1e-11 in s, 28 % less time. SPECTRE orbits, which were converged less, move by 1.5e-3 in s | none |
| [5d87d8d2](https://github.com/itpplasma/SIMPLE/commit/5d87d8d2) (#862) | The trapping parameter uses the B extrema of the start surface | The trapping parameter in the output of Meiss, Albert, chart map and reference coordinates. Orbits are identical | none, defect |
| [92c94aa2](https://github.com/itpplasma/SIMPLE/commit/92c94aa2) (#861) | New libneo with \|B\| corrected next to the magnetic axis, where Boozer fields were wrong by up to 15 % ([libneo 8fbaa715](https://github.com/itpplasma/libneo/commit/8fbaa7151d6e68c362e44b4c8692927e076a0bd1)). Pauli orbits with parasitic motion get exit code 105 | Every VMEC field for orbits that pass s < 0.08. Mid-radius B changes by 1e-8 only, yet such orbits end elsewhere: for NCSX alphas started at s = 0.5 half of the end radii move by more than 3e-3 after 1 ms. No significant change of the losses | libneo with `axis_healing = 'legacy'`, bit for bit |
| [1914b546](https://github.com/itpplasma/SIMPLE/commit/1914b546) (#860) | The coil potential is splined in a gauge that vanishes on the axis | NCSX coils: B was wrong by up to 8 %, 1e-2 in s after 1 ms. With `axis_healing = 'polyfit'` B was wrong by 120 %, which lost 87 % instead of 65 % of the alphas | none, defect |
| [9d285f79](https://github.com/itpplasma/SIMPLE/commit/9d285f79) (#859) | `integmode` defaults to 3 (implicit midpoint) instead of 1 (symplectic Euler) | Euler reports spurious losses at 256 steps | `integmode = 1` |
| [dca04d5d](https://github.com/itpplasma/SIMPLE/commit/dca04d5d) (#858) | Pauli runs stop at steps that resonate with the field period | Such runs ended with spurious losses | raise `npoiper2` |
| [2ff9211a](https://github.com/itpplasma/SIMPLE/commit/2ff9211a) (#856) | `orbit_model = 8` applies the mirror force | Lost Pauli particles in the test case: 0 instead of 11 of 128. All `orbit_model = 8` results of commit 67b1758f are wrong | none, defect |
| [0a94f518](https://github.com/itpplasma/SIMPLE/commit/0a94f518) (#848) | Collisions read the momentum at the carried position | Collisions with symplectic Euler heated thermal markers up (5e-2 in s after 1 ms). With the midpoint rule the change is 1e-5 in s | none, defect |
| [196dc148](https://github.com/itpplasma/SIMPLE/commit/196dc148) (#824) | Neutral beamlets end at a supplied material hit | The source counted plasma beyond the hit | none, defect |
| [dd15b27b](https://github.com/itpplasma/SIMPLE/commit/dd15b27b) (#844) | `gpu_mode = 'production'` accepts VMEC files | New option | not applicable |
| [5efd32e6](https://github.com/itpplasma/SIMPLE/commit/5efd32e6) (#846) | simple.x selects the Boozer field for a Boozer chartmap | It crashed unless the coordinates were set | set `integ_coords = 2` |
| [5887b0d7](https://github.com/itpplasma/SIMPLE/commit/5887b0d7) (#845) | The guiding centre of a full orbit is found next to the edge, and `coord_input` must be a Boozer chartmap | Loss times of full orbits change by up to 26 % of the trace time. Deeply passing alphas were lost by mistake | none, defect |
| [66c65905](https://github.com/itpplasma/SIMPLE/commit/66c65905) (#839) | `orbits.nc` stores the cylindrical azimuth `phi_cyl` | Additional variable | none |
| [6492b7d1](https://github.com/itpplasma/SIMPLE/commit/6492b7d1) (#841) | The OpenACC midpoint step carries p_theta as the CPU does | `gpu_mode = 'benchmark'`, differences of order 1 next to the axis | none, defect |

## Commit IDs of the tags

The history was rewritten twice since v1.7.0. On 2026-12-25 commit messages were cleaned. On
2026-12-27 test data and run output were removed from the commits since 2025-12-11, so
v1.5.0 to v1.7.0 lack these files, and their slowing-down curve has 1001 points. The
[Zenodo archives](https://doi.org/10.5281/zenodo.3666820) are complete and carry the
first ID. A clone made before 2026-12-27 has to be replaced by a new one. The release
v2.0.0 has the old and new IDs of all commits in `commit-ids.tsv`.

| Tag | Commit | Before 2026-12-27 | Before 2026-12-25 |
|---|---|---|---|
| thesis/egger-feiel-2026 | 380e2d09 | same | same |
| v1.7.0 | 52e72deb | 1544807a | 146b574c |
| v1.6.1 | cb771418 | 4ab684a6 | 7e9f73e2 |
| v1.6.0 | 25c031a0 | dc0ea95f | c2fbec10 |
| runs/s1b-a-20261120 | 69b531db | 776d229b | ae0ee379 |
| v1.4.2 | 976ffce0 | same | 8988abf2 |
| v1.5.1 | 0d292c7a | 56d5fd57 | 9c2d6ad6 |
| v1.5.0 | 7bc4fd9b | 176cec46 | 4517338e |
| neat-compat-20251219-fastmath | 811e3b30 | same | same |
| v1.1.2 | d615f280 | same | same |
| v1.4.1 | 32e06cce | same | 71b712da |
| v1.4.0 | eec832d2 | same | 493afe3a |
| v1.3.1 | ac3ba6b9 | same | same |
| v1.3.0 | 48de2c96 | same | same |
| v1.2 | 472ea7be | same | same |
| v0.5.3 | 6b133375 | same | same |
| v1.1.1 | 3ff8030c | same | same |
| v1.1 | c2877a7d | same | same |
| v1.0 | 366f2ac5 | same | same |
| 0.9 | 78e26ddd | same | same |
| v0.5.2 | 9acabe70 | same | same |
| v0.5.1 | 5c8e7c76 | same | same |
| v0.5.0 | 621818ec | same | same |
| v0.3 | cc17bc67 | same | same |
