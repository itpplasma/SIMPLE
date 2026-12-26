#!/usr/bin/env python3
"""loss_error.dat against two complete runs, with N and with 2N steps.

The change in loss_error.dat comes from the lost markers and a fifth of the confined ones.
It has to agree with the difference of the complete runs within its own standard error, and
exactly in the lost markers, which are all traced again.

Usage: test_loss_error.py SIMPLE_X WOUT_NC
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

STEPS = 16
MARKERS = 1024
CONFIG = """&config
netcdffile = '{wout}'
isw_field_type = 2
ntestpart = {markers}
sbeg = 0.6d0
trace_time = 1d-3
ntimstep = 50
npoiper2 = {steps}
deterministic = .true.
allow_poor_equilibrium = .true.
poor_equilibrium_reason = 'coarse steps are the test'
check_step_effect = {check}
/
"""


def lost_over_time(simple_x, wout, steps, check):
    """Loss table, confined fraction at the end and loss times."""
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        (work / "simple.in").write_text(CONFIG.format(
            wout=wout, steps=steps, check=check, markers=MARKERS))
        proc = subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=300,
                              capture_output=True)
        assert proc.returncode == 0, (proc.stdout + proc.stderr)[-3000:]
        assert (work / "loss_error.dat").exists() == (check == ".true.")
        table = np.loadtxt(work / "loss_error.dat") if check == ".true." else None
        confined = np.loadtxt(work / "confined_fraction.dat")
        return table, confined[:, 1] + confined[:, 2], proc.stdout


def main():
    simple_x, wout = (str(Path(a).resolve()) for a in sys.argv[1:3])
    table, coarse, output = lost_over_time(simple_x, wout, STEPS, ".true.")
    _, fine, _ = lost_over_time(simple_x, wout, 2*STEPS, ".false.")
    time, lost, low, high, change, error = table.T
    expected = coarse - fine
    print(f"lost {1 - coarse[-1]:.4f} and {1 - fine[-1]:.4f}, change {expected[-1]:+.4f}, "
          f"loss_error.dat {change[-1]:+.4f} +- {error[-1]:.4f}")
    # A run does not count the macrostep in which a marker is lost as confined.
    assert abs(lost[-1] - (1 - coarse[-1])) < 1e-6
    assert np.all((low <= lost) & (lost <= high) & (low >= 0) & (high <= 1))
    assert np.all(abs(change - expected) <= 4*error)
    # The steps are so coarse that the change is not zero within its error.
    assert abs(expected[-1]) > 3*error[-1]
    assert "WARNING: the steps change the losses" in output


if __name__ == "__main__":
    main()
