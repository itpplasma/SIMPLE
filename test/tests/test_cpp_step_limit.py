#!/usr/bin/env python3
"""The Pauli particle stops at an unstable step and runs at the step that SIMPLE names.

usage: test_cpp_step_limit.py SIMPLE_X CHARTMAP

The chartmap is the axisymmetric tokamak of generate_test_boozer_chartmap
(R0 = 150 cm, B0 = 2 T, declared with 2 field periods). For 35 keV alphas the Larmor
radius is rho_L = 1.345 cm at B0, so the limit pi sqrt(2 R0/rho_L) is 46.9 steps per
2 pi R0. At the start surface |B|/B0 = 1/(1 + cos(theta)/6) gives 43.4 to 51.4.

For 350 keV alphas that limit is 27, but the gyration is unstable above it. A separate
Boris integrator in the field R0/R (e_phi + r/(2 R0) e_theta), with 40 markers started at
r = 25 cm and v_perp = 0.02 v added, finds 7 markers above 0.1 v at 48 steps, 1 at 64
steps and none at 128 steps.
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
ntestpart = {markers}
particle_energy_eV = {energy}
trace_time = 1d-4
ntimstep = 2
npoiper2 = {steps}
deterministic = .True.
contr_pp = -1d10
/
"""


def run(simple_x, chartmap, steps, energy, markers):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "chartmap.nc").symlink_to(chartmap)
        (work / "simple.in").write_text(CONFIG.format(
            steps=steps, energy=energy, markers=markers))
        return subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=300,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT)


def main():
    simple_x, chartmap = str(Path(sys.argv[1]).resolve()), Path(sys.argv[2]).resolve()
    coarse = run(simple_x, chartmap, 36, 35e3, 4)
    limit = re.search(r"set npoiper2 >= (\d+)", coarse.stdout)
    assert coarse.returncode != 0 and limit, coarse.stdout[-3000:]
    assert 43 <= int(limit.group(1)) <= 52, limit.group(0)

    unstable = run(simple_x, chartmap, 48, 350e3, 128)
    advice = re.search(r"test particles, set npoiper2 >= (\d+)", unstable.stdout)
    assert unstable.returncode != 0 and advice, unstable.stdout[-3000:]
    assert 48 < int(advice.group(1)) <= 128, advice.group(0)
    stable = run(simple_x, chartmap, int(advice.group(1)), 350e3, 128)
    assert stable.returncode == 0, stable.stdout[-3000:]
    assert "cpp_restart" not in stable.stdout, stable.stdout[-3000:]


if __name__ == "__main__":
    main()
