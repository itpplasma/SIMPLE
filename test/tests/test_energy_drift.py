#!/usr/bin/env python3
"""No drift of the energy in the single-precision steps without collisions.

usage: test_energy_drift.py SIMPLE_X WOUT vector|gpu

The energy of a symplectic step oscillates but has no trend. Derivatives of the field that
are not those of its values, such as those of spline weights with rounded coefficients,
let every marker lose energy at a rate that does not depend on the step size: here
1.5e-4 to 4e-4 of the speed per second, against at most 1.3e-5 with consistent ones and
the scatter of the oscillation.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

MARKERS, TIME, BOUND = 256, 0.02, 5e-5
CONFIG = """&config
netcdffile = '{wout}'
multharm = 5
isw_field_type = {kind}
integmode = 3
startmode = 2
ntestpart = {markers}
trace_time = {time}
ntimstep = 2
contr_pp = -1d10
deterministic = .true.
{path}
/
"""
PATHS = {"vector": "cpu_method = 'midpoint'",
         "gpu": "gpu_mode = 'production'\ngpu_method = 'midpoint'"}
FIELDS = {"canonical flux": 0, "Boozer": 2, "Meiss": 3, "Albert": 4}


def drift(simple_x, wout, kind, path):
    """Median relative change of the speed of the confined markers per second."""
    with tempfile.TemporaryDirectory() as name:
        work = Path(name)
        i = np.arange(1, MARKERS + 1)
        np.savetxt(work / "start.dat", np.column_stack(
            [np.full(MARKERS, 0.3), 2.399963*i % 6.28, 1.1*i % 6.28, np.ones(MARKERS),
             -0.97 + 1.94*((0.618034*i) % 1)]), fmt="%.17e")
        (work / "simple.in").write_text(CONFIG.format(
            wout=wout, kind=kind, markers=MARKERS, time=TIME, path=PATHS[path]))
        proc = subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=600,
                              capture_output=True)
        assert proc.returncode == 0, (proc.stdout + proc.stderr)[-3000:]
        end = np.loadtxt(work / "times_lost.dat")
    kept = end[:, 1] >= 0.99999*TIME
    assert kept.sum() > MARKERS//2
    return np.median(end[kept, 8] - 1)/TIME


def main():
    simple_x, wout, path = sys.argv[1:4]
    failed = False
    for name, kind in FIELDS.items():
        rate = drift(simple_x, wout, kind, path)
        print(f"{name}: {rate:.2e} per s")
        failed |= abs(rate) > BOUND
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
