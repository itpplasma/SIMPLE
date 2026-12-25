#!/usr/bin/env python3
"""The fixed-step CUDA tracers on a Boozer chartmap without RK tables against the CPU.

usage: test_cuda_chartmap.py SIMPLE_X CHARTMAP

The chartmap is the small tokamak of generate_test_boozer_chartmap.f90, in which a part of
the alpha particles is lost.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

CONFIG = """&config
field_input = 'chartmap.nc'
coord_input = 'chartmap.nc'
isw_field_type = 2
integmode = {integmode}
sbeg = 0.5d0
ntestpart = 256
trace_time = 1d-4
ntimstep = 101
npoiper2 = 64
contr_pp = -1d10
deterministic = .True.
{extra}/
"""
STEP = 2 * np.pi * 1.5 / 64 / np.sqrt(2 * 3.5e6 * 1.602176634e-19 / 6.6446573e-27)  # s
GPU = "gpu_mode = 'production'\ngpu_method = '{method}'\ngpu_landreman = .False.\n"


def run(simple_x, chartmap, work, integmode, extra=""):
    work.mkdir()
    (work / "chartmap.nc").symlink_to(chartmap)
    (work / "simple.in").write_text(CONFIG.format(integmode=integmode, extra=extra))
    proc = subprocess.run(
        [simple_x, "simple.in"], cwd=work, capture_output=True, text=True, timeout=100
    )
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-1500:]
    code = np.loadtxt(work / "orbit_exit_code.dat")[:, 1].astype(int)
    return code, np.loadtxt(work / "times_lost.dat")[:, 1]


def main():
    simple_x, chartmap = (str(Path(a).resolve()) for a in sys.argv[1:3])
    for method, integmode in (("midpoint", 3), ("rk4", 23)):
        with tempfile.TemporaryDirectory() as tmp:
            cpu, t_cpu = run(simple_x, chartmap, Path(tmp) / "cpu", integmode)
            extra = GPU.format(method=method)
            gpu, t_gpu = run(simple_x, chartmap, Path(tmp) / "gpu", 3, extra)
        lost = cpu == 1
        steps = (t_gpu[lost] - t_cpu[lost]) / STEP
        print(
            f"{method}: lost {lost.sum()} of {lost.size}, "
            f"GPU loss times later by {steps.min():.3f} to {steps.max():.3f} steps"
        )
        assert 0 < lost.sum() < lost.size, "the case does not test losses"
        assert np.array_equal(cpu, gpu), "exit codes differ"
        # The CPU finds the crossing within the step, the GPU reports the end of the step.
        assert -0.01 < steps.min() and steps.max() < 1.01, "loss times differ"


if __name__ == "__main__":
    main()
