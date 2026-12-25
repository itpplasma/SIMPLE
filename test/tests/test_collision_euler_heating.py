#!/usr/bin/env python3
"""Collisions change the energy alike under the Euler, midpoint and RK4 schemes.

usage: test_collision_euler_heating.py SIMPLE_X CHARTMAP WOUT

Deuterium markers from a Maxwellian at T = 1.5 keV on the analytic tokamak
chartmap collide with a deuterium background at the same temperature. The
explicit-implicit Euler scheme (integmode 1) and the implicit midpoint scheme
(integmode 3) share the collision random streams, so the paired difference of
their final E/T isolates the integrator. Reading p and lambda from the Euler
field cache at its intermediate point heated the markers by 0.24 T in 3 ms.

Alphas of 3.5 MeV slow down and drift in a cold dense plasma alike under every scheme.
RK4 (integmode 23) holds the energy between collisions and undid their energy loss as
long as it held the energy at birth. Euler 2 (integmode 2) lost its radial drift as long
as the kick took p_theta from the radius before the step. The radius of Euler 1
(integmode 1) belongs to the angles before the step. In Meiss coordinates, where A_theta
depends on the angles, the kick there made a false drift twice as large as the true one.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import netCDF4
import numpy as np

N = 384
RHO = np.sqrt(0.58)
CONFIG = """&config
field_input = 'chartmap.nc'
coord_input = 'chartmap.nc'
isw_field_type = 2
integmode = {integmode}
startmode = 2
ntestpart = {n}
trace_time = 3d-3
npoiper2 = 2048
contr_pp = -1d10
particle_energy_eV = 1500d0
n_d = 2
n_e = 1
deterministic = .true.
swcoll = .true.
collision_model = 'full'
output_results_netcdf = .true.
/
&profiles
profile_type = 'power_series'
Te_scale = 1.5d3
Ti1_scale = 1.5d3
Ti2_scale = 1.5d3
ni1_scale = 2d19
ni2_scale = 0d0
/
"""
ALPHAS = [("1500d0\nn_d = 2\nn_e = 1", "3.5d6"), ("3d-3", "3d-4"), ("2048", "256"),
          ("1.5d3", "1d3"), ("ni1_scale = 2d19", "ni1_scale = 2d21")]
MEISS = ALPHAS + [("field_input = 'chartmap.nc'\ncoord_input = 'chartmap.nc'\n"
                   "isw_field_type = 2", "netcdffile = 'wout.nc'\nisw_field_type = 3"),
                  ("ni1_scale = 2d21", "ni1_scale = 2d22")]


def final_state(simple_x, chartmap, start, integmode, root, changes=()):
    work = root / f"integmode{integmode}_{len(changes)}"
    work.mkdir()
    (work / ("wout.nc" if changes is MEISS else "chartmap.nc")).symlink_to(chartmap)
    np.savetxt(work / "start.dat", start, fmt="%.17e")
    config = CONFIG.format(integmode=integmode, n=len(start))
    for old, new in changes:
        assert old in config
        config = config.replace(old, new)
    (work / "simple.in").write_text(config)
    proc = subprocess.run([simple_x, "simple.in"], cwd=work,
                          capture_output=True, text=True, timeout=900)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-1500:]
    with netCDF4.Dataset(work / "results.nc") as results:
        zend = np.asarray(results["zend"][:])
    zend = zend.T if zend.shape[0] == 5 else zend
    return zend[:, 0], zend[:, 3] ** 2


def compare(reference, start_radius, schemes, max_drift_gap):
    """Print the differences of the schemes from the midpoint. True if one is too large."""
    radius, energy = reference
    drift = np.sqrt(np.mean((radius - start_radius) ** 2))
    print(f"alphas, midpoint: <E/E_birth> {energy.mean():.4f}, rms drift {drift:.4f}")
    assert energy.mean() < 0.95, "the alphas do not slow down"
    failed = False
    for mode, (radius_mode, energy_mode) in schemes.items():
        # The kicks are the same, so only the errors of the schemes differ.
        energy_gap = abs(energy_mode.mean() - energy.mean()) / (1.0 - energy.mean())
        drift_gap = np.sqrt(np.mean((radius_mode - radius) ** 2)) / drift
        print(f"integmode {mode}: energy loss differs by {energy_gap:.2e}, "
              f"radius by {drift_gap:.2e} of the drift")
        failed |= energy_gap > 0.02 or drift_gap > max_drift_gap
    return failed


def main():
    simple_x = str(Path(sys.argv[1]).resolve())
    chartmap = Path(sys.argv[2]).resolve()
    wout = Path(sys.argv[3]).resolve()
    rng = np.random.default_rng(7)
    start = np.column_stack([
        np.full(N, RHO), rng.uniform(0, 2 * np.pi, N),
        rng.uniform(0, np.pi, N), np.sqrt(rng.gamma(1.5, 1.0, N)),
        rng.uniform(-1, 1, N)])
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        euler = final_state(simple_x, chartmap, start, 1, root)[1]
        midpoint = final_state(simple_x, chartmap, start, 3, root)[1]
        alphas = start[:32].copy()
        alphas[:, 3] = 1.0
        boozer = {mode: final_state(simple_x, chartmap, alphas, mode, root, ALPHAS)
                  for mode in (3, 1, 2, 5, 23)}
        alphas[:, 0] = 0.3
        meiss = {mode: final_state(simple_x, wout, alphas, mode, root, MEISS)
                 for mode in (3, 1, 2)}
    traced = (euler > 0) & (midpoint > 0)
    gap = euler[traced] - midpoint[traced]
    error = gap.std() / np.sqrt(traced.sum())
    print(f"<E/T> Euler {euler[traced].mean():.3f}, midpoint "
          f"{midpoint[traced].mean():.3f}, paired gap {gap.mean():.3f} "
          f"+- {error:.3f}")
    assert abs(gap.mean()) < 0.1, "Euler heats thermal markers with collisions"
    failed = compare(boozer.pop(3), RHO, boozer, 0.2)
    failed |= compare(meiss.pop(3), 0.3, meiss, 0.5)
    assert not failed, "collisions change energy or radius differently"
    print("collision energy PASS")


if __name__ == "__main__":
    main()
