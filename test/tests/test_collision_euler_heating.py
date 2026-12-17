#!/usr/bin/env python3
"""Thermal markers with collisions keep their energy under the Euler scheme.

usage: test_collision_euler_heating.py SIMPLE_X CHARTMAP

Deuterium markers from a Maxwellian at T = 1.5 keV on the analytic tokamak
chartmap collide with a deuterium background at the same temperature. The
explicit-implicit Euler scheme (integmode 1) and the implicit midpoint scheme
(integmode 3) share the collision random streams, so the paired difference of
their final E/T isolates the integrator. Reading p and lambda from the Euler
field cache at its intermediate point heated the markers by 0.24 T in 3 ms.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import netCDF4
import numpy as np

N = 1024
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


def final_energy(simple_x, chartmap, start, integmode, root):
    work = root / f"integmode{integmode}"
    work.mkdir()
    (work / "chartmap.nc").symlink_to(chartmap)
    np.savetxt(work / "start.dat", start, fmt="%.17e")
    (work / "simple.in").write_text(CONFIG.format(integmode=integmode, n=N))
    proc = subprocess.run([simple_x, "simple.in"], cwd=work,
                          capture_output=True, text=True, timeout=900)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-1500:]
    with netCDF4.Dataset(work / "results.nc") as results:
        zend = np.asarray(results["zend"][:])
    zend = zend.T if zend.shape[0] == 5 else zend
    return zend[:, 3] ** 2


def main():
    simple_x = str(Path(sys.argv[1]).resolve())
    chartmap = Path(sys.argv[2]).resolve()
    rng = np.random.default_rng(7)
    start = np.column_stack([
        np.full(N, np.sqrt(0.58)), rng.uniform(0, 2 * np.pi, N),
        rng.uniform(0, np.pi, N), np.sqrt(rng.gamma(1.5, 1.0, N)),
        rng.uniform(-1, 1, N)])
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        euler = final_energy(simple_x, chartmap, start, 1, root)
        midpoint = final_energy(simple_x, chartmap, start, 3, root)
    traced = (euler > 0) & (midpoint > 0)
    gap = euler[traced] - midpoint[traced]
    error = gap.std() / np.sqrt(traced.sum())
    print(f"<E/T> Euler {euler[traced].mean():.3f}, midpoint "
          f"{midpoint[traced].mean():.3f}, paired gap {gap.mean():.3f} "
          f"+- {error:.3f}")
    assert abs(gap.mean()) < 0.1, "Euler heats thermal markers with collisions"
    print("collision Euler heating PASS")


if __name__ == "__main__":
    main()
