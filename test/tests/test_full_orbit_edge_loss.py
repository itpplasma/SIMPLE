#!/usr/bin/env python3
"""Full-orbit loss when the particle reaches the last closed surface, and step limit.

usage: test_full_orbit_edge_loss.py SIMPLE_X CHARTMAP

The chartmap is the analytic circular tokamak of generate_test_boozer_chartmap
(minor radius a = 50 cm, |B| = B0/(1 + rho eps cos theta)). Guiding centres start
1.2 cm inside the edge and are traced for 1.2 gyroperiods at 35 keV, where the
guiding centre drifts by less than 0.1 cm. A particle then reaches the edge
exactly when its Larmor radius exceeds the gap, which predicts each loss.

A Boris step of gyration angle x takes the field on a circle larger by sqrt(1 + x**2/4).
SIMPLE allows 10 %, x < 0.917, which is N = 2 pi R0/(0.917 rho_L) steps per 2 pi R0.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

A, R0, B0 = 50.0, 150.0, 2.0e4
RHO_GC = 0.976
ENERGY_EV = 35.0e3
M_ALPHA = 4 * 1.6726e-24
Q_ALPHA = 2 * 4.8032e-10
C = 2.9979e10
GYRO_PERIOD = 2 * np.pi * M_ALPHA * C / (Q_ALPHA * B0)

CONFIG = f"""&config
field_input = 'chartmap.nc'
coord_input = 'chartmap.nc'
integ_coords = 2
orbit_model = 7
orbit_coord = 1
sbeg = {RHO_GC**2:.6f}d0
ntestpart = 64
particle_energy_eV = {ENERGY_EV:.1f}d0
trace_time = {{time:.4e}}
ntimstep = {{ntimstep}}
npoiper2 = {{steps}}
deterministic = .True.
contr_pp = -1d10
/
"""


def check_step_limit(simple_x, chartmap):
    v = np.sqrt(2 * ENERGY_EV * 1.6022e-12 / M_ALPHA)
    limit = 2 * np.pi * R0 * Q_ALPHA * B0 / (0.9165 * M_ALPHA * v * C)
    span = RHO_GC * A / R0
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "chartmap.nc").symlink_to(chartmap)
        (work / "simple.in").write_text(CONFIG.format(
            steps=256, time=1e-4, ntimstep=2))
        proc = subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=600,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    named = re.search(r"orbit_model = 'full'.*set steps_per_turn >= (\d+)", proc.stdout)
    assert proc.returncode != 0 and named, proc.stdout[-3000:]
    # One limit for all 64 markers, that of the one next to the inboard side.
    highest = limit / (1 - span)
    assert 0.99 * highest < int(named.group(1)) < 1.01 * highest + 1, \
        f"{named.group(0)}, expected {highest:.0f}"


def main():
    simple_x, chartmap = str(Path(sys.argv[1]).resolve()), Path(sys.argv[2]).resolve()
    check_step_limit(simple_x, chartmap)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "chartmap.nc").symlink_to(chartmap)
        (work / "simple.in").write_text(CONFIG.format(
            steps=16384, time=1.2 * GYRO_PERIOD, ntimstep=10000))
        proc = subprocess.run([simple_x, "simple.in"], cwd=work,
                              capture_output=True, text=True, timeout=600)
        assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-1500:]
        start = np.loadtxt(work / "start.dat")
        lost = np.loadtxt(work / "orbit_exit_code.dat")[:, 1] == 1

    theta, lam = start[:, 1], start[:, 4]
    bmod = B0 / (1 + RHO_GC * (A / R0) * np.cos(theta))
    v = np.sqrt(2 * ENERGY_EV * 1.6022e-12 / M_ALPHA)
    larmor = M_ALPHA * v * np.sqrt(1 - lam**2) * C / (Q_ALPHA * bmod)
    gap = A * (1 - RHO_GC)
    must_lose = larmor > 1.1 * gap
    must_keep = larmor < 0.9 * gap
    print(f"lost {int(lost.sum())} of {lost.size}, predicted lost "
          f"{int(must_lose.sum())}, kept {int(must_keep.sum())}")
    assert must_lose.any() and must_keep.any(), "case does not test both sides"
    assert lost[must_lose].all(), "particle reached the edge but was kept"
    assert not lost[must_keep].any(), "particle stayed inside but was lost"
    print("full-orbit edge loss PASS")


if __name__ == "__main__":
    main()
