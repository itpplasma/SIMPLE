#!/usr/bin/env python3
"""Native CUDA RK on a VMEC field against the CPU on the same markers.

usage: test_cuda_native_vmec.py SIMPLE_X WOUT

The GPU path reads compact tables built from the Boozer splines of the VMEC
file. With the default relerr, the run uses the table resolution 1d-6.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

CONFIG = """&config
trace_time = 1d-3
sbeg = 0.5d0
ntestpart = 64
netcdffile = 'wout.nc'
isw_field_type = 2
deterministic = .true.
ran_seed = 12345
contr_pp = -1d10
{extra}/
"""
GPU = """gpu_mode = 'production'
gpu_backend = 'cuda-native'
gpu_method = 'dopri'
gpu_landreman = .true.
gpu_maxloss = 1d0
"""


def run(simple_x, wout, workdir, extra):
    workdir.mkdir()
    (workdir / "wout.nc").symlink_to(wout)
    (workdir / "simple.in").write_text(CONFIG.format(extra=extra))
    proc = subprocess.run([simple_x, "simple.in"], cwd=workdir,
                          capture_output=True, text=True, timeout=600)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-1500:]
    code = np.loadtxt(workdir / "orbit_exit_code.dat")[:, 1].astype(int)
    t_lost = np.loadtxt(workdir / "times_lost.dat")[:, 1]
    return code, t_lost, proc.stdout


def main():
    simple_x, wout = sys.argv[1], str(Path(sys.argv[2]).resolve())
    with tempfile.TemporaryDirectory() as tmp:
        cpu, t_cpu, _ = run(simple_x, wout, Path(tmp) / "cpu", "")
        gpu, t_gpu, out = run(simple_x, wout, Path(tmp) / "gpu", GPU)
    assert "using  1.00E-06" in out, "default relerr not raised to the tables"
    lost = (cpu == 1) & (gpu == 1)
    print(f"lost CPU {int((cpu == 1).sum())}, GPU {int((gpu == 1).sum())}, "
          f"differing exit codes {int((cpu != gpu).sum())}, largest relative "
          f"loss-time difference "
          f"{np.max(np.abs(t_gpu[lost] - t_cpu[lost]) / t_cpu[lost], initial=0):.1e}")
    assert lost.any(), "no marker lost, the case does not test losses"
    assert np.array_equal(cpu, gpu), "GPU and CPU exit codes differ"
    assert np.allclose(t_gpu[lost], t_cpu[lost], rtol=5e-4), "loss times differ"
    print("native CUDA VMEC PASS")


if __name__ == "__main__":
    main()
