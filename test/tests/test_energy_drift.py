#!/usr/bin/env python3
"""The energy of the midpoint steps without collisions.

usage: test_energy_drift.py SIMPLE_X WOUT vector|gpu|double

The energy of a symplectic step oscillates but has no trend. Derivatives of the field that
are not those of its values, such as those of spline weights with rounded coefficients,
let every marker lose energy at a rate that does not depend on the step size: here
1.5e-4 to 4e-4 of the speed per second, against at most 1.3e-5 with consistent ones and
the scatter of the oscillation. These two checks take 256 steps per turn, because the
oscillation grows with the square of the step.

With the automatic step passing markers gained 1.5e-3 of the speed in 0.1 s when the
solve of a step expanded the field too far from its first iterate.

SIMPLE reports the mean energy change of all markers itself.

Next to the axis the equations of a step have several solutions. Without a check of the
energy some markers took a wrong one, which changed their speed by up to 19 % here.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

MARKERS, TIME, BOUND = 256, 0.02, 5e-5
COARSE_MARKERS, COARSE_TIME, COARSE_BOUND = 64, 0.1, 5e-4
AXIS_MARKERS, AXIS_TIME, AXIS_BOUND = 2048, 1e-4, 1e-4
CONFIG = """&config
netcdffile = '{wout}'
multharm = 5
isw_field_type = {kind}
integmode = 3
startmode = 2
ntestpart = {markers}
trace_time = {time}
ntimstep = 2
npoiper2 = {steps}
contr_pp = -1d10
deterministic = .true.
{path}
/
"""
PATHS = {"vector": "cpu_method = 'midpoint'",
         "gpu": "gpu_mode = 'production'\ngpu_method = 'midpoint'",
         "double": "cpu_method = 'midpoint64'"}
FIELDS = {"canonical flux": 0, "Boozer": 2, "Meiss": 3, "Albert": 4}


def trace(simple_x, wout, kind, path, s, time, steps=256, pitch=None):
    """Speed of the markers that start at the radii s and are confined until `time`."""
    with tempfile.TemporaryDirectory() as name:
        work = Path(name)
        n = len(s)
        i = np.arange(1, n + 1)
        if pitch is None:
            pitch = -0.97 + 1.94*((0.618034*i) % 1)
        np.savetxt(work / "start.dat", np.column_stack(
            [s, 2.399963*i % 6.28, 1.1*i % 6.28, np.ones(n), pitch]),
            fmt="%.17e")
        (work / "simple.in").write_text(CONFIG.format(
            wout=wout, kind=kind, markers=n, time=time, steps=steps, path=PATHS[path]))
        proc = subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=600,
                              capture_output=True)
        assert proc.returncode == 0, (proc.stdout + proc.stderr)[-3000:]
        end = np.loadtxt(work / "times_lost.dat")
        reported = re.search(r"by the steps, mean: +(\S+)", proc.stdout)
    assert not np.isnan(end[:, 1]).any(), "unresolved markers"
    kept = end[:, 1] >= 0.99999*time
    assert kept.sum() > n//2
    change = np.mean(np.minimum(np.abs(end[:, 8]**2 - 1), 1))
    assert abs(float(reported.group(1))/change - 1) < 0.06, (reported.group(1), change)
    # The accepted error is 1/(4 sqrt(n)).
    assert ("exceeds the accepted" in proc.stdout) == (change > 0.25/np.sqrt(n)), change
    return end[kept, 8]


def main():
    simple_x, wout, path = sys.argv[1:4]
    failed = False
    axis = 10.0**(-12 + 10*((0.7548776662*np.arange(1, AXIS_MARKERS + 1)) % 1))
    for name, kind in FIELDS.items():
        speed = trace(simple_x, wout, kind, path, axis, AXIS_TIME)
        lost = AXIS_MARKERS - len(speed)
        error = np.max(np.abs(speed - 1))
        print(f"{name}: next to the axis {error:.1e}, {lost} lost")
        failed |= error > AXIS_BOUND or lost > 0
        if path != "double":
            speed = trace(simple_x, wout, kind, path, np.full(MARKERS, 0.3), TIME)
            rate = np.median(speed - 1)/TIME
            print(f"{name}: drift {rate:.2e} per s")
            failed |= abs(rate) > BOUND
    if path != "double":
        passing = 0.87 + 0.1*((0.618034*np.arange(1, COARSE_MARKERS + 1)) % 1)
        speed = trace(simple_x, wout, 0, path, np.full(COARSE_MARKERS, 0.3), COARSE_TIME,
                      steps=0, pitch=passing)
        gain = np.mean(speed - 1)
        print(f"canonical flux, automatic step: passing markers gain {gain:.1e}")
        failed |= abs(gain) > COARSE_BOUND
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
