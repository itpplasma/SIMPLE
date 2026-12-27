# Comparison with other codes

`compare_codes.py` measures the tracing time and the losses of 3.5 MeV alphas without collisions in SIMPLE,
[FIRM3D](https://github.com/ColumbiaStellaratorTheory/firm3d), [ESSOS](https://github.com/uwplasma/ESSOS),
[ASCOT5](https://github.com/ascot4fusion/ascot5) and
[BEAMS3D](https://github.com/PrincetonUniversity/STELLOPT). All trace the same births in the same public equilibria,
at reactor size: a quasi-axisymmetric stellarator (QA), ARIES-CS and W7-X. The equilibria are downloaded and checked, not
stored here.

Every code needs its own Python environment:

| Code | Python packages | `--executable` |
|---|---|---|
| ESSOS, also for `prepare` and SIMPLE | `essos booz_xform_jax netCDF4`, for the GPU `jax[cuda12]` | `simple.x` for SIMPLE |
| FIRM3D | `firm3d mpi4py netCDF4`, built with `nvcc` for the GPU | |
| ASCOT5 | `a5py` with its dependencies, `netCDF4 scipy` | `ascot5_main`, for the GPU built with `GPU=1 ACC=1 CC=nvc` |
| BEAMS3D | as ASCOT5 | `xbeams3d` |

```bash
python compare_codes.py prepare DIR
python compare_codes.py run simple DIR --executable build/simple.x --time 1e-2 --cores 16 > simple.log
python compare_codes.py run firm3d DIR --time 1e-2 --cores 16 > firm3d.log
python compare_codes.py run ascot5 DIR --executable ascot5_main --time 1e-2 --cores 16 > ascot5.log
python compare_codes.py run beams3d DIR --executable xbeams3d --time 1e-2 --cores 16 > beams3d.log
python compare_codes.py summary simple.log firm3d.log ascot5.log beams3d.log
```

`--gpu` with `--markers 8192` runs SIMPLE, FIRM3D, ESSOS and ASCOT5 on the GPU. The tracing time leaves out the
set-up of the field and the compilation. ASCOT5 and BEAMS3D interpolate the field on cylindrical grids with
120 × 72 points in R and the toroidal angle of a field period. `cylindrical_field.py` makes the grid of ASCOT5, because
the VMEC import of `a5py` interpolates B linearly.

## Results

Tracing time, the same relative to the midpoint rule of SIMPLE in Boozer coordinates, and lost alphas.
SIMPLE is v2.0.0 and chooses the steps automatically, without its check of the losses with more steps. The CPU is an
AMD EPYC 7452 with 1024 alphas on 16 cores, the GPU an NVIDIA RTX 5060 Ti with 8192 alphas. A `!` marks losses that
differ systematically from those of SIMPLE with 1024 steps, by more than three standard deviations for the same births.
A dash marks cases without a result.

- The tolerance 1e-6 is too loose for long traces. After 100 ms FIRM3D loses 45 % instead of 29 % in W7-X, and
  BEAMS3D loses 18 % instead of 7 % in QA. After 1 s FIRM3D, ESSOS and ASCOT5 lose 10 to 14 % instead of 8 % in QA.
- All codes agree with SIMPLE at tighter tolerances up to 100 ms.

### Speed-up since v1.7.0

Default method and steps of both versions on the same 1024 births and 16 cores. The losses agree within the
statistical error. The check of the losses, new in v2.0.0 and on by default, is not included. With it a run takes about
1.7 times as long.
Flux means canonical flux coordinates, the default.
v1.7.0 does not accept this W7-X equilibrium in Boozer coordinates.

| Trace time | Coordinates | QA | ARIES-CS | W7-X |
|---|---|---|---|---|
| 1 ms | Boozer | 5.0 → 0.16 s (31×) | 7.3 → 0.31 s (24×) | – |
| 1 ms | flux | 8.2 → 0.34 s (24×) | 10.8 → 0.78 s (14×) | 6.1 → 0.46 s (13×) |
| 10 ms | Boozer | 38 → 1.06 s (36×) | 54 → 1.65 s (33×) | – |
| 10 ms | flux | 64 → 2.35 s (27×) | 84 → 3.60 s (23×) | 39 → 3.46 s (11×) |
| 100 ms | Boozer | 387 → 11 s (36×) | 495 → 14 s (35×) | – |
| 100 ms | flux | 675 → 23 s (29×) | 815 → 41 s (20×) | 380 → 29 s (13×) |
| 1 s | Boozer | 3812 → 100 s (38×) | 4760 → 149 s (32×) | – |
| 1 s | flux | 6116 → 217 s (28×) | 7405 → 462 s (16×) | 3406 → 326 s (10×) |

### All codes

1 ms, 16 cores

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 0.16 s (1.0×), 5.4 ± 0.7 % | 0.31 s (1.0×), 9.3 ± 0.9 % | 0.47 s (1.0×), 18.1 ± 1.2 % |
| SIMPLE, midpoint, flux | 0.34 s (2.1×), 5.4 ± 0.7 % | 0.78 s (2.5×), 8.2 ± 0.9 % | 0.46 s (1.0×), 17.2 ± 1.2 % |
| SIMPLE, RK4, Boozer | 0.27 s (1.7×), 5.3 ± 0.7 % | 0.35 s (1.1×), 8.6 ± 0.9 % | 0.51 s (1.1×), 17.9 ± 1.2 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 1.89 s (12×), 5.4 ± 0.7 % | 2.66 s (8.7×), 8.8 ± 0.9 % | 1.31 s (2.8×), 17.9 ± 1.2 % |
| FIRM3D, tolerance 1e-6 | 1.14 s (7.2×), 5.4 ± 0.7 % | 3.13 s (10×), 9.9 ± 0.9 % | 5.74 s (12×), 17.0 ± 1.2 % |
| FIRM3D, tolerance 1e-8 | 3.00 s (19×), 5.4 ± 0.7 % | 11 s (37×), 9.7 ± 0.9 % | 24 s (50×), 17.5 ± 1.2 % |
| FIRM3D, tolerance 1e-9 | 6.29 s (40×), 5.4 ± 0.7 % | 23 s (76×), 8.8 ± 0.9 % | 40 s (85×), 17.3 ± 1.2 % |
| ESSOS, adaptive, tolerance 1e-6 | 3.64 s (23×), 5.3 ± 0.7 % | 12 s (39×), 10.4 ± 1.0 % | 17 s (36×), 18.0 ± 1.2 % |
| ESSOS, Dormand-Prince 8 | 5.03 s (32×), 5.4 ± 0.7 % | 10 s (34×), 10.0 ± 0.9 % | 8.52 s (18×), 17.8 ± 1.2 % |
| ASCOT5, tolerance 1e-6 | 2.68 s (17×), 5.4 ± 0.7 % | 4.62 s (15×), 9.4 ± 0.9 % | 4.89 s (10×), 17.7 ± 1.2 % |
| ASCOT5, tolerance 1e-8 | 12 s (75×), 5.4 ± 0.7 % | 20 s (66×), 9.5 ± 0.9 % | 17 s (37×), 17.7 ± 1.2 % |
| BEAMS3D, tolerance 1e-6 | 47 s (296×), 5.7 ± 0.7 % | 55 s (180×), 9.3 ± 0.9 % | 55 s (116×), 17.5 ± 1.2 % |
| BEAMS3D, tolerance 1e-8 | 74 s (465×), 5.8 ± 0.7 % | 105 s (342×), 9.8 ± 0.9 % | 92 s (193×), 17.2 ± 1.2 % |

1 ms, GPU

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 0.38 s (1.0×), 6.2 ± 0.5 % | 0.65 s (1.0×), 10.2 ± 0.7 % | 0.99 s (1.0×), 18.8 ± 0.9 % |
| SIMPLE, midpoint, flux | 0.69 s (1.8×), 6.4 ± 0.5 % | 1.40 s (2.2×), 9.6 ± 0.7 % | 1.07 s (1.1×), 18.3 ± 0.9 % |
| SIMPLE, RK4, Boozer | 0.52 s (1.4×), 6.2 ± 0.5 % | 0.82 s (1.3×), 9.8 ± 0.7 % | 0.75 s (0.8×), 19.3 ± 0.9 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 3.63 s (9.6×), 6.2 ± 0.5 % | 5.37 s (8.3×), 9.4 ± 0.6 % | 2.85 s (2.9×), 19.3 ± 0.9 % |
| FIRM3D, single, tolerance 1e-6 | 0.35 s (0.9×), 6.2 ± 0.5 % | 0.79 s (1.2×), 9.6 ± 0.7 % | 1.26 s (1.3×), 18.8 ± 0.9 % |
| FIRM3D, double, tolerance 1e-6 | 1.46 s (3.9×), 6.2 ± 0.5 % | 4.42 s (6.8×), 10.0 ± 0.7 % | 8.49 s (8.6×), 18.4 ± 0.9 % |
| FIRM3D, double, tolerance 1e-9 | 9.15 s (24×), 6.3 ± 0.5 % | 35 s (54×), 9.7 ± 0.7 % | 61 s (62×), 18.9 ± 0.9 % |
| ESSOS, adaptive, tolerance 1e-6 | 3.89 s (10×), 6.3 ± 0.5 % | 8.73 s (14×), 10.3 ± 0.7 % | 12 s (12×), 18.9 ± 0.9 % |
| ESSOS, Dormand-Prince 8 | 19 s (50×), 6.3 ± 0.5 % | 24 s (37×), 10.2 ± 0.7 % | 18 s (18×), 18.9 ± 0.9 % |
| ASCOT5, tolerance 1e-6 | 5.41 s (14×), 6.4 ± 0.5 % | 9.94 s (15×), 9.3 ± 0.6 % | 10 s (10×), 19.3 ± 0.9 % |
| ASCOT5, tolerance 1e-8 | 32 s (84×), 6.4 ± 0.5 % | 47 s (73×), 9.7 ± 0.7 % | 35 s (35×), 19.2 ± 0.9 % |

10 ms, 16 cores

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 1.06 s (1.0×), 6.2 ± 0.8 % | 1.65 s (1.0×), 20.5 ± 1.3 % | 1.90 s (1.0×), 23.5 ± 1.3 % |
| SIMPLE, midpoint, flux | 2.35 s (2.2×), 6.4 ± 0.8 % | 3.60 s (2.2×), 20.9 ± 1.3 % | 3.46 s (1.8×), 23.5 ± 1.3 % |
| SIMPLE, RK4, Boozer | 1.54 s (1.5×), 6.6 ± 0.8 % | 2.08 s (1.3×), 20.5 ± 1.3 % | 2.27 s (1.2×), 24.4 ± 1.3 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 18 s (17×), 6.6 ± 0.8 % | 22 s (14×), 20.5 ± 1.3 % | 10 s (5.4×), 24.8 ± 1.3 % |
| FIRM3D, tolerance 1e-6 | 9.42 s (8.9×), 6.3 ± 0.8 % | 27 s (16×), 22.2 ± 1.3 % | 50 s (26×), 31.2 ± 1.4 % ! |
| FIRM3D, tolerance 1e-8 | 28 s (27×), 6.0 ± 0.7 % | 103 s (62×), 20.4 ± 1.3 % | 221 s (116×), 24.3 ± 1.3 % |
| FIRM3D, tolerance 1e-9 | 60 s (57×), 6.0 ± 0.7 % | 217 s (132×), 20.6 ± 1.3 % | 380 s (200×), 24.2 ± 1.3 % |
| ESSOS, adaptive, tolerance 1e-6 | 30 s (28×), 6.2 ± 0.8 % | 88 s (53×), 20.7 ± 1.3 % | 125 s (66×), 24.4 ± 1.3 % |
| ESSOS, Dormand-Prince 8 | 41 s (38×), 6.2 ± 0.8 % | 81 s (49×), 21.6 ± 1.3 % | 63 s (33×), 24.2 ± 1.3 % |
| ASCOT5, tolerance 1e-6 | 30 s (28×), 7.1 ± 0.8 % | 48 s (29×), 21.0 ± 1.3 % | 49 s (26×), 24.9 ± 1.4 % |
| ASCOT5, tolerance 1e-8 | 130 s (122×), 6.6 ± 0.8 % | 207 s (126×), 20.6 ± 1.3 % | 173 s (91×), 24.1 ± 1.3 % |
| BEAMS3D, tolerance 1e-6 | 453 s (426×), 7.4 ± 0.8 % | 501 s (304×), 20.6 ± 1.3 % | 490 s (258×), 24.5 ± 1.3 % |
| BEAMS3D, tolerance 1e-8 | 706 s (664×), 7.0 ± 0.8 % | 958 s (581×), 21.4 ± 1.3 % | 852 s (448×), 23.8 ± 1.3 % |

10 ms, GPU

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 1.30 s (1.0×), 7.5 ± 0.6 % | 4.25 s (1.0×), 21.6 ± 0.9 % | 4.06 s (1.0×), 26.0 ± 1.0 % |
| SIMPLE, midpoint, flux | 3.28 s (2.5×), 7.6 ± 0.6 % | 7.41 s (1.7×), 20.9 ± 0.9 % | 5.64 s (1.4×), 25.3 ± 1.0 % |
| SIMPLE, RK4, Boozer | 2.48 s (1.9×), 7.6 ± 0.6 % | 4.78 s (1.1×), 22.1 ± 0.9 % | 4.54 s (1.1×), 26.1 ± 1.0 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 27 s (20×), 7.3 ± 0.6 % | 51 s (12×), 21.8 ± 0.9 % | 19 s (4.6×), 25.7 ± 1.0 % |
| FIRM3D, single, tolerance 1e-6 | 2.48 s (1.9×), 7.4 ± 0.6 % | 6.40 s (1.5×), 21.5 ± 0.9 % | 11 s (2.7×), 31.7 ± 1.0 % ! |
| FIRM3D, double, tolerance 1e-6 | 14 s (10×), 7.6 ± 0.6 % | 40 s (9.5×), 21.8 ± 0.9 % | 73 s (18×), 32.2 ± 1.0 % ! |
| FIRM3D, double, tolerance 1e-9 | 91 s (70×), 7.5 ± 0.6 % | 327 s (77×), 21.7 ± 0.9 % | 575 s (142×), 25.8 ± 1.0 % |
| ESSOS, adaptive, tolerance 1e-6 | 36 s (28×), 7.4 ± 0.6 % | 70 s (17×), 22.4 ± 0.9 % | 100 s (25×), 25.9 ± 1.0 % |
| ESSOS, Dormand-Prince 8 | 118 s (91×), 7.6 ± 0.6 % | 224 s (53×), 22.0 ± 0.9 % | 165 s (41×), 25.9 ± 1.0 % |
| ASCOT5, tolerance 1e-6 | 59 s (45×), 8.5 ± 0.6 % ! | 121 s (29×), 22.0 ± 0.9 % | 100 s (25×), 26.2 ± 1.0 % |
| ASCOT5, tolerance 1e-8 | 369 s (283×), 7.7 ± 0.6 % | 609 s (143×), 22.6 ± 0.9 % | 415 s (102×), 25.9 ± 1.0 % |

100 ms, 16 cores

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 11 s (1.0×), 7.7 ± 0.8 % | 14 s (1.0×), 25.7 ± 1.4 % | 15 s (1.0×), 28.3 ± 1.4 % |
| SIMPLE, midpoint, flux | 23 s (2.2×), 7.1 ± 0.8 % | 41 s (2.9×), 25.6 ± 1.4 % | 29 s (1.9×), 28.8 ± 1.4 % |
| SIMPLE, RK4, Boozer | 15 s (1.4×), 7.7 ± 0.8 % | 21 s (1.5×), 25.3 ± 1.4 % | 26 s (1.7×), 29.0 ± 1.4 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 192 s (18×), 7.4 ± 0.8 % | 218 s (15×), 25.5 ± 1.4 % | 92 s (6.2×), 29.2 ± 1.4 % |
| FIRM3D, tolerance 1e-6 | 92 s (8.6×), 7.6 ± 0.8 % | 250 s (18×), 29.4 ± 1.4 % ! | 471 s (31×), 45.2 ± 1.6 % ! |
| FIRM3D, tolerance 1e-8 | 277 s (26×), 7.1 ± 0.8 % | 959 s (68×), 26.1 ± 1.4 % | 2153 s (144×), 28.5 ± 1.4 % |
| FIRM3D, tolerance 1e-9 | 594 s (56×), 7.1 ± 0.8 % | 2040 s (145×), 25.9 ± 1.4 % | 3641 s (243×), 28.6 ± 1.4 % |
| ESSOS, adaptive, tolerance 1e-6 | 294 s (28×), 7.3 ± 0.8 % | 494 s (35×), 26.0 ± 1.4 % | 1164 s (78×), 26.5 ± 1.4 % ! |
| ESSOS, Dormand-Prince 8 | 408 s (38×), 7.0 ± 0.8 % | 736 s (52×), 26.2 ± 1.4 % | 557 s (37×), 28.8 ± 1.4 % |
| ASCOT5, tolerance 1e-6 | 296 s (28×), 8.8 ± 0.9 % ! | 462 s (33×), 26.6 ± 1.4 % | 461 s (31×), 28.6 ± 1.4 % |
| ASCOT5, tolerance 1e-8 | 1299 s (122×), 8.2 ± 0.9 % | 1983 s (141×), 25.7 ± 1.4 % | 1648 s (110×), 28.6 ± 1.4 % |
| BEAMS3D, tolerance 1e-6 | 4640 s (435×), 18.1 ± 1.2 % ! | 4642 s (329×), 41.4 ± 1.5 % ! | 4370 s (292×), 31.7 ± 1.5 % ! |
| BEAMS3D, tolerance 1e-8 | 7046 s (661×), 8.7 ± 0.9 % | 9433 s (669×), 26.0 ± 1.4 % | – |

100 ms, GPU

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 12 s (1.0×), 8.5 ± 0.6 % | 33 s (1.0×), 26.6 ± 1.0 % | 30 s (1.0×), 30.1 ± 1.0 % |
| SIMPLE, midpoint, flux | 29 s (2.5×), 8.5 ± 0.6 % | 70 s (2.2×), 26.7 ± 1.0 % | 54 s (1.8×), 30.4 ± 1.0 % |
| SIMPLE, RK4, Boozer | 22 s (1.9×), 8.5 ± 0.6 % | 45 s (1.4×), 26.5 ± 1.0 % | 58 s (1.9×), 30.6 ± 1.0 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 269 s (23×), 8.3 ± 0.6 % | 448 s (14×), 26.6 ± 1.0 % | 167 s (5.6×), 30.5 ± 1.0 % |
| FIRM3D, single, tolerance 1e-6 | 24 s (2.1×), 8.6 ± 0.6 % | 63 s (1.9×), 30.2 ± 1.0 % ! | 92 s (3.1×), 45.7 ± 1.1 % ! |
| FIRM3D, double, tolerance 1e-6 | 132 s (11×), 8.5 ± 0.6 % | 354 s (11×), 30.2 ± 1.0 % ! | 769 s (26×), 45.8 ± 1.1 % ! |
| FIRM3D, double, tolerance 1e-9 | 881 s (76×), 8.2 ± 0.6 % | 3114 s (96×), 26.8 ± 1.0 % | 5600 s (187×), 29.9 ± 1.0 % |
| ASCOT5, tolerance 1e-6 | 523 s (45×), 11.8 ± 0.7 % ! | 981 s (30×), 27.2 ± 1.0 % | 1089 s (36×), 36.9 ± 1.1 % ! |

1 s, 16 cores

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 100 s (1.0×), 8.1 ± 0.9 % | 149 s (1.0×), 26.0 ± 1.4 % | 169 s (1.0×), 32.3 ± 1.5 % |
| SIMPLE, midpoint, flux | 217 s (2.2×), 7.8 ± 0.8 % | 462 s (3.1×), 26.0 ± 1.4 % | 326 s (1.9×), 32.5 ± 1.5 % |
| SIMPLE, RK4, Boozer | 141 s (1.4×), 7.9 ± 0.8 % | 274 s (1.8×), 26.0 ± 1.4 % | 390 s (2.3×), 32.3 ± 1.5 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 1831 s (18×), 8.3 ± 0.9 % | 1851 s (12×), 26.0 ± 1.4 % | 895 s (5.3×), 31.8 ± 1.5 % |
| FIRM3D, tolerance 1e-6 | 936 s (9.4×), 12.1 ± 1.0 % ! | 2356 s (16×), 37.6 ± 1.5 % ! | – |
| FIRM3D, tolerance 1e-8 | 2732 s (27×), 7.7 ± 0.8 % | 9385 s (63×), 27.1 ± 1.4 % ! | – |
| FIRM3D, tolerance 1e-9 | 5865 s (59×), 7.6 ± 0.8 % | – | – |
| ESSOS, adaptive, tolerance 1e-6 | 2976 s (30×), 10.4 ± 1.0 % ! | – | – |
| ESSOS, Dormand-Prince 8 | 4124 s (41×), 7.5 ± 0.8 % | – | – |
| ASCOT5, tolerance 1e-6 | 2985 s (30×), 14.2 ± 1.1 % ! | 5770 s (39×), 29.5 ± 1.4 % ! | – |
| ASCOT5, tolerance 1e-8 | 13411 s (135×), 9.8 ± 0.9 % ! | – | – |

1 s, GPU

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 119 s (1.0×), 9.1 ± 0.6 % | 329 s (1.0×), 26.9 ± 1.0 % | 266 s (1.0×), 33.6 ± 1.0 % |
| SIMPLE, midpoint, flux | 282 s (2.4×), 8.8 ± 0.6 % | 709 s (2.2×), 26.9 ± 1.0 % | 492 s (1.9×), 34.0 ± 1.0 % |
| SIMPLE, RK4, Boozer | 214 s (1.8×), 9.0 ± 0.6 % | 667 s (2.0×), 26.9 ± 1.0 % | 858 s (3.2×), 33.3 ± 1.0 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 2607 s (22×), 9.1 ± 0.6 % | 3790 s (12×), 26.9 ± 1.0 % | 1527 s (5.7×), 33.7 ± 1.0 % |
