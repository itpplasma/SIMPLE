#!/usr/bin/env python3
"""The trace ends once the weighted losses exceed max_weighted_loss.

usage: test_loss_limit.py SIMPLE_X WOUT vector|gpu|double

The losses of a complete run give the weighted sum independently. A run with half of it as
limit must stop above the limit, with the losses it found at the times of the complete run
and with the other markers reported as stopped (exit code 6), not as confined.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

TIME, TAU = 1e-3, 1e-3
MARKERS = {"vector": 4096, "gpu": 4096, "double": 512}
CONFIG = """&config
netcdffile = '{wout}'
multharm = 5
isw_field_type = 2
sbeg = 0.6
ntestpart = {markers}
trace_time = {time}
ntimstep = 21
contr_pp = -1d10
deterministic = .true.
loss_tau = {tau}
{extra}
/
"""
PATHS = {"vector": "cpu_method = 'midpoint'",
         "gpu": "gpu_mode = 'production'",
         "double": "cpu_method = 'midpoint64'"}
LOST, STOPPED = 1, 6


def trace(simple_x, wout, path, extra=""):
    with tempfile.TemporaryDirectory() as name:
        work = Path(name)
        (work / "simple.in").write_text(CONFIG.format(
            wout=wout, markers=MARKERS[path], time=TIME, tau=TAU,
            extra=f"{PATHS[path]}\n{extra}"))
        proc = subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=600,
                              capture_output=True)
        assert proc.returncode == 0, (proc.stdout + proc.stderr)[-3000:]
        code = np.loadtxt(work / "orbit_exit_code.dat")[:, 1].astype(int)
        time = np.loadtxt(work / "times_lost.dat")[:, 1]
        unresolved = np.loadtxt(work / "unresolved_fraction.dat")
    return code, time, unresolved


def weighted(code, time):
    return np.sum(np.exp(-time[code == LOST]/TAU))/len(code)


def main():
    simple_x, wout, path = sys.argv[1:4]
    code, time, _ = trace(simple_x, wout, path)
    full = weighted(code, time)
    assert not (code == STOPPED).any(), "a run without a limit stopped"
    limit = 0.5*full
    part, part_time, unresolved = trace(
        simple_x, wout, path, f"max_weighted_loss = {limit:.6e}")
    found = part == LOST
    print(f"weighted losses {full:.3e}, with the limit {limit:.3e}: "
          f"{weighted(part, part_time):.3e}, {found.sum()} of {(code == LOST).sum()} "
          f"losses, {(part == STOPPED).sum()} markers stopped")
    assert weighted(part, part_time) > limit, "stopped below the limit"
    assert (part == STOPPED).sum() > 0, "no marker stopped"
    assert (code[found] == LOST).all(), "a loss that the complete run does not have"
    assert np.allclose(part_time[found], time[found], rtol=1e-12), "other loss times"
    assert np.isnan(part_time[part == STOPPED]).all(), "stopped markers have a loss time"
    last = np.atleast_2d(unresolved)[-1, 1]
    assert np.isclose(last, np.mean(part == STOPPED), atol=0.5/len(part)), "unresolved"


if __name__ == "__main__":
    main()
