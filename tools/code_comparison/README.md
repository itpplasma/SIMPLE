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
SIMPLE is a development version (b818fdce) that chooses the steps automatically. The CPU is an AMD EPYC 7452 with
1024 alphas on 16 cores, the GPU an NVIDIA RTX 5060 Ti with 8192 alphas. A `!` marks losses that differ
systematically from those of SIMPLE with 1024 steps, by more than three standard deviations for the same births.

- FIRM3D with the tolerance 1e-6 loses 31 to 32 % in W7-X after 10 ms, the other codes and FIRM3D with 1e-9 lose 24 to 26 %.
- ASCOT5 with the tolerance 1e-6 loses 8.5 % in QA after 10 ms on the GPU, 7.7 % with 1e-8. The other codes lose 7.3 to 7.6 %.


1 ms, 16 cores

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 0.14 s (1.0×), 5.4 ± 0.7 % | 0.44 s (1.0×), 10.2 ± 0.9 % | 0.28 s (1.0×), 18.2 ± 1.2 % |
| SIMPLE, midpoint, flux | 0.27 s (1.9×), 5.3 ± 0.7 % | 0.77 s (1.8×), 9.1 ± 0.9 % | 0.74 s (2.6×), 17.2 ± 1.2 % |
| SIMPLE, RK4, Boozer | 0.25 s (1.7×), 5.4 ± 0.7 % | 0.32 s (0.7×), 8.2 ± 0.9 % | 0.33 s (1.2×), 17.9 ± 1.2 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 2.02 s (14×), 5.4 ± 0.7 % | 2.76 s (6.3×), 9.0 ± 0.9 % | 1.43 s (5.0×), 17.9 ± 1.2 % |
| FIRM3D, tolerance 1e-6 | 1.14 s (8.1×), 5.4 ± 0.7 % | 3.13 s (7.1×), 9.9 ± 0.9 % | 5.74 s (20×), 17.0 ± 1.2 % |
| FIRM3D, tolerance 1e-9 | 6.29 s (45×), 5.4 ± 0.7 % | 23 s (53×), 8.8 ± 0.9 % | 40 s (142×), 17.3 ± 1.2 % |
| ESSOS, adaptive, tolerance 1e-6 | 3.64 s (26×), 5.3 ± 0.7 % | 12 s (27×), 10.4 ± 1.0 % | 17 s (61×), 18.0 ± 1.2 % |
| ESSOS, Dormand-Prince 8 | 5.03 s (36×), 5.4 ± 0.7 % | 10 s (24×), 10.0 ± 0.9 % | 8.52 s (30×), 17.8 ± 1.2 % |
| ASCOT5, tolerance 1e-6 | 2.68 s (19×), 5.4 ± 0.7 % | 4.62 s (11×), 9.4 ± 0.9 % | 4.89 s (17×), 17.7 ± 1.2 % |
| ASCOT5, tolerance 1e-8 | 12 s (85×), 5.4 ± 0.7 % | 20 s (46×), 9.5 ± 0.9 % | 17 s (61×), 17.7 ± 1.2 % |
| BEAMS3D, tolerance 1e-6 | 47 s (334×), 5.7 ± 0.7 % | 55 s (126×), 9.3 ± 0.9 % | 55 s (194×), 17.5 ± 1.2 % |
| BEAMS3D, tolerance 1e-8 | 74 s (525×), 5.8 ± 0.7 % | 105 s (239×), 9.8 ± 0.9 % | 92 s (323×), 17.2 ± 1.2 % |

1 ms, GPU

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 0.53 s (1.0×), 6.2 ± 0.5 % | 0.95 s (1.0×), 9.9 ± 0.7 % | 1.12 s (1.0×), 18.8 ± 0.9 % |
| SIMPLE, midpoint, flux | 0.74 s (1.4×), 6.2 ± 0.5 % | 1.39 s (1.5×), 9.3 ± 0.6 % | 1.45 s (1.3×), 18.1 ± 0.9 % |
| SIMPLE, RK4, Boozer | 0.78 s (1.5×), 6.2 ± 0.5 % | 0.95 s (1.0×), 9.4 ± 0.6 % | 1.04 s (0.9×), 19.2 ± 0.9 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 2.96 s (5.6×), 6.2 ± 0.5 % | 5.69 s (6.0×), 9.0 ± 0.6 % | 3.21 s (2.9×), 19.4 ± 0.9 % |
| FIRM3D, single, tolerance 1e-6 | 0.35 s (0.7×), 6.2 ± 0.5 % | 0.79 s (0.8×), 9.6 ± 0.7 % | 1.26 s (1.1×), 18.8 ± 0.9 % |
| FIRM3D, double, tolerance 1e-6 | 1.46 s (2.8×), 6.2 ± 0.5 % | 4.42 s (4.7×), 10.0 ± 0.7 % | 8.49 s (7.6×), 18.4 ± 0.9 % |
| FIRM3D, double, tolerance 1e-9 | 9.15 s (17×), 6.3 ± 0.5 % | 35 s (37×), 9.7 ± 0.7 % | 61 s (54×), 18.9 ± 0.9 % |
| ESSOS, adaptive, tolerance 1e-6 | 3.89 s (7.4×), 6.3 ± 0.5 % | 8.73 s (9.2×), 10.3 ± 0.7 % | 12 s (11×), 18.9 ± 0.9 % |
| ESSOS, Dormand-Prince 8 | 19 s (36×), 6.3 ± 0.5 % | 24 s (25×), 10.2 ± 0.7 % | 18 s (16×), 18.9 ± 0.9 % |
| ASCOT5, tolerance 1e-6 | 5.41 s (10×), 6.4 ± 0.5 % | 9.94 s (10×), 9.3 ± 0.6 % | 10 s (9.1×), 19.3 ± 0.9 % |
| ASCOT5, tolerance 1e-8 | 32 s (60×), 6.4 ± 0.5 % | 47 s (49×), 9.7 ± 0.7 % | 35 s (31×), 19.2 ± 0.9 % |

10 ms, 16 cores

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 1.11 s (1.0×), 6.3 ± 0.8 % | 2.08 s (1.0×), 21.2 ± 1.3 % | 2.21 s (1.0×), 24.0 ± 1.3 % |
| SIMPLE, midpoint, flux | 2.34 s (2.1×), 6.3 ± 0.8 % | 4.46 s (2.1×), 21.2 ± 1.3 % | 4.92 s (2.2×), 23.8 ± 1.3 % |
| SIMPLE, RK4, Boozer | 1.64 s (1.5×), 6.6 ± 0.8 % | 2.16 s (1.0×), 21.0 ± 1.3 % | 2.37 s (1.1×), 24.2 ± 1.3 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 19 s (17×), 6.8 ± 0.8 % | 24 s (12×), 21.1 ± 1.3 % | 11 s (5.1×), 24.3 ± 1.3 % |
| FIRM3D, tolerance 1e-6 | 9.42 s (8.5×), 6.3 ± 0.8 % | 27 s (13×), 22.2 ± 1.3 % | 50 s (23×), 31.2 ± 1.4 % ! |
| FIRM3D, tolerance 1e-9 | 60 s (54×), 6.0 ± 0.7 % | 217 s (104×), 20.6 ± 1.3 % | 380 s (172×), 24.2 ± 1.3 % |
| ESSOS, adaptive, tolerance 1e-6 | 30 s (27×), 6.2 ± 0.8 % | 88 s (42×), 20.7 ± 1.3 % | 125 s (56×), 24.4 ± 1.3 % |
| ESSOS, Dormand-Prince 8 | 41 s (37×), 6.2 ± 0.8 % | 81 s (39×), 21.6 ± 1.3 % | 63 s (28×), 24.2 ± 1.3 % |
| ASCOT5, tolerance 1e-6 | 30 s (27×), 7.1 ± 0.8 % | 48 s (23×), 21.0 ± 1.3 % | 49 s (22×), 24.9 ± 1.4 % |
| ASCOT5, tolerance 1e-8 | 130 s (117×), 6.6 ± 0.8 % | 207 s (100×), 20.6 ± 1.3 % | 173 s (78×), 24.1 ± 1.3 % |
| BEAMS3D, tolerance 1e-6 | 453 s (407×), 7.4 ± 0.8 % | 501 s (241×), 20.6 ± 1.3 % | 490 s (221×), 24.5 ± 1.3 % |
| BEAMS3D, tolerance 1e-8 | 706 s (635×), 7.0 ± 0.8 % | 958 s (461×), 21.4 ± 1.3 % | 852 s (385×), 23.8 ± 1.3 % |

10 ms, GPU

| Code | QA | ARIES-CS | W7-X |
|---|---|---|---|
| SIMPLE, midpoint, Boozer | 1.65 s (1.0×), 7.4 ± 0.6 % | 4.76 s (1.0×), 21.1 ± 0.9 % | 4.86 s (1.0×), 25.8 ± 1.0 % |
| SIMPLE, midpoint, flux | 3.00 s (1.8×), 7.5 ± 0.6 % | 9.21 s (1.9×), 21.4 ± 0.9 % | 12 s (2.5×), 26.2 ± 1.0 % |
| SIMPLE, RK4, Boozer | 3.85 s (2.3×), 7.3 ± 0.6 % | 6.41 s (1.3×), 21.8 ± 0.9 % | 6.47 s (1.3×), 25.8 ± 1.0 % |
| SIMPLE, midpoint, 1024 steps, Boozer | 29 s (17×), 7.5 ± 0.6 % | 58 s (12×), 22.1 ± 0.9 % | 22 s (4.5×), 25.6 ± 1.0 % |
| FIRM3D, single, tolerance 1e-6 | 2.48 s (1.5×), 7.4 ± 0.6 % | 6.40 s (1.3×), 21.5 ± 0.9 % | 11 s (2.2×), 31.7 ± 1.0 % ! |
| FIRM3D, double, tolerance 1e-6 | 14 s (8.2×), 7.6 ± 0.6 % | 40 s (8.5×), 21.8 ± 0.9 % | 73 s (15×), 32.2 ± 1.0 % ! |
| FIRM3D, double, tolerance 1e-9 | 91 s (55×), 7.5 ± 0.6 % | 327 s (69×), 21.7 ± 0.9 % | 575 s (118×), 25.8 ± 1.0 % |
| ESSOS, adaptive, tolerance 1e-6 | 36 s (22×), 7.4 ± 0.6 % | 70 s (15×), 22.4 ± 0.9 % | 100 s (21×), 25.9 ± 1.0 % |
| ESSOS, Dormand-Prince 8 | 118 s (72×), 7.6 ± 0.6 % | 224 s (47×), 22.0 ± 0.9 % | 165 s (34×), 25.9 ± 1.0 % |
| ASCOT5, tolerance 1e-6 | 59 s (36×), 8.5 ± 0.6 % ! | 121 s (25×), 22.0 ± 0.9 % | 100 s (21×), 26.2 ± 1.0 % |
| ASCOT5, tolerance 1e-8 | 369 s (225×), 7.7 ± 0.6 % | 609 s (128×), 22.6 ± 0.9 % | 415 s (85×), 25.9 ± 1.0 % |
