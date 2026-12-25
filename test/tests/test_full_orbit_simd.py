#!/usr/bin/env python3
"""Vectorised full orbits and Pauli particles against the double-precision step.

usage: test_full_orbit_simd.py SIMPLE_X EXPORT_BOOZER_CHARTMAP_X WOUT

Both paths solve the same scheme, so they may differ by the error of the step and by that
of the cubic interpolation of |B| on the grid of the chart. It is 4e-6 in s here, 10 times
less on a grid with half the spacing. Some markers start next to the axis and some at the
edge, where they are lost.
"""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

MARKERS, NEAR_AXIS, NEAR_EDGE, TIME = 48, 6, 12, 2e-5
INTERPOLATION = 1e-5
CONFIG = """&config
field_input = 'chartmap.nc'
coord_input = 'chartmap.nc'
isw_field_type = 2
integmode = 3
orbit_model = {model}
orbit_coord = 1
startmode = 2
ntestpart = {markers}
trace_time = {time}
ntimstep = 11
npoiper2 = {steps}
cpu_method = '{method}'
contr_pp = -1d10
/
"""


def trace(simple_x, work, model, steps, method, threads):
    (work / "simple.in").write_text(CONFIG.format(
        model=model, steps=steps, method=method, markers=MARKERS, time=TIME))
    proc = subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=600,
                          capture_output=True,
                          env=dict(os.environ, OMP_NUM_THREADS=str(threads)))
    assert proc.returncode == 0, (proc.stdout + proc.stderr)[-3000:]
    assert ("markers per thread at once" in proc.stdout) == (method == "midpoint")
    lost = np.loadtxt(work / "times_lost.dat")
    code = np.loadtxt(work / "orbit_exit_code.dat", usecols=1)
    confined = np.loadtxt(work / "confined_fraction.dat")
    return lost[:, 1], lost[:, 5], code, confined


def difference(a, b):
    """Median difference in loss time or in the final flux label."""
    lost = (a[2] == 1) & (b[2] == 1)
    return np.median(np.where(lost, abs(a[0] - b[0]) / TIME, abs(a[1] - b[1])))


def main():
    simple_x, export, wout = (str(Path(a).resolve()) for a in sys.argv[1:4])
    i = np.arange(1, MARKERS + 1)
    s = np.full(MARKERS, 0.5)
    s[:NEAR_AXIS] = 2e-3
    s[-NEAR_EDGE:] = 0.97
    pitch = -0.97 + 1.94 * ((0.618034 * i) % 1)
    start = np.column_stack([s, 2.399963 * i % 6.28, 1.1 * i % 6.28, np.ones(MARKERS), pitch])
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "simple.in").write_text(
            f"&config\nnetcdffile = '{wout}'\nisw_field_type = 2\n/\n")
        subprocess.run([export, "chartmap.nc"], cwd=work, check=True, timeout=300,
                       stdout=subprocess.DEVNULL)
        np.savetxt(work / "start.dat", start, fmt="%.17e")
        for model, steps in ((7, 4096), (8, 1024)):
            vector = trace(simple_x, work, model, steps, "midpoint", 3)
            single = trace(simple_x, work, model, steps, "midpoint", 1)
            double = trace(simple_x, work, model, steps, "midpoint64", 3)
            finer = trace(simple_x, work, model, 2 * steps, "midpoint64", 3)
            path, step = difference(vector, double), difference(double, finer)
            print(f"orbit_model {model}: lost {np.sum(double[2] == 1)}, "
                  f"difference {path:.1e}, step error {step:.1e}")
            assert np.sum(double[2] == 1) >= 3
            assert np.array_equal(vector[2], double[2]), (vector[2], double[2])
            assert np.array_equal(vector[3], double[3])
            assert path < step + INTERPOLATION
            for a, b in zip(vector, single):
                assert np.array_equal(a, b), "the result depends on the number of threads"


if __name__ == "__main__":
    main()
