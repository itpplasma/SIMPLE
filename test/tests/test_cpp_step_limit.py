#!/usr/bin/env python3
"""The Pauli particle stops at a step above its stability limit and runs below it.

usage: test_cpp_step_limit.py SIMPLE_X CHARTMAP

The chartmap is the axisymmetric tokamak of generate_test_boozer_chartmap
(R0 = 150 cm, B0 = 2 T, declared with 2 field periods). For 35 keV alphas the Larmor
radius is rho_L = 1.345 cm at B0, so the limit pi sqrt(2 R0/rho_L) is 46.9 steps per
2 pi R0. At the start surface |B|/B0 = 1/(1 + cos(theta)/6) gives 43.4 to 51.4.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

CONFIG = """&config
field_input = 'chartmap.nc'
coord_input = 'chartmap.nc'
isw_field_type = 2
orbit_model = 8
orbit_coord = 1
sbeg = 0.25d0
ntestpart = 4
particle_energy_eV = 35d3
trace_time = 1d-4
ntimstep = 2
npoiper2 = {steps}
deterministic = .True.
contr_pp = -1d10
/
"""


def run(simple_x, chartmap, steps):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "chartmap.nc").symlink_to(chartmap)
        (work / "simple.in").write_text(CONFIG.format(steps=steps))
        return subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=300,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


def main():
    simple_x, chartmap = str(Path(sys.argv[1]).resolve()), Path(sys.argv[2]).resolve()
    coarse = run(simple_x, chartmap, 36)
    limit = re.search(r"set npoiper2 >= (\d+)", coarse.stdout)
    assert coarse.returncode != 0 and limit, coarse.stdout[-3000:]
    assert 43 <= int(limit.group(1)) <= 52, limit.group(0)
    fine = run(simple_x, chartmap, 64)
    assert fine.returncode == 0, fine.stdout[-3000:]


if __name__ == "__main__":
    main()
