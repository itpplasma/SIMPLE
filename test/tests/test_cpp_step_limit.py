#!/usr/bin/env python3
"""The Pauli particle stops at an unstable step and runs at the step that SIMPLE names.

usage: test_cpp_step_limit.py SIMPLE_X EXPORT_CHARTMAP_X TOKAMAK_CHARTMAP ITER_WOUT

The chartmap is the analytic tokamak of generate_test_boozer_chartmap.f90
(R0 = 150 cm, B0 = 2 T, declared with 2 field periods). For 35 keV alphas the Larmor
radius is rho_L = 1.345 cm at B0, so the limit pi sqrt(2 R0/rho_L) is 46.9 steps per
2 pi R0. At the start surface |B|/B0 = 1/(1 + cos(theta)/6) gives 43.4 to 51.4.

For 350 keV alphas that limit is 27. The linearised envelope of the gyration, integrated
along 40 guiding-centre orbits in the field R0/R (e_phi + r/(2 R0) e_theta), grows by
less than 1.3 for 20 to 128 steps, so 48 steps are stable.

The elongated ITER model is unstable above the limit, which is 47 for 1.5 MeV alphas.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

CONFIG = """&config
field_input = 'chartmap.nc'
coord_input = 'chartmap.nc'
integ_coords = 2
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


def export_chartmap(export_x, wout, out):
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / "wout.nc").symlink_to(wout)
        (Path(tmp) / "simple.in").write_text(
            "&config\nnetcdffile = 'wout.nc'\ninteg_coords = 2\n/\n")
        subprocess.run([export_x, out], cwd=tmp, check=True, timeout=300,
                       stdout=subprocess.DEVNULL)


def main():
    simple_x, export_x, chartmap, wout = (str(Path(a).resolve()) for a in sys.argv[1:5])
    coarse = run(simple_x, chartmap, 36, 35e3, 4)
    limit = re.search(r"set steps_per_turn >= (\d+)", coarse.stdout)
    assert coarse.returncode != 0 and limit, coarse.stdout[-3000:]
    assert 43 <= int(limit.group(1)) <= 52, limit.group(0)

    stable = run(simple_x, chartmap, 48, 350e3, 128)
    assert stable.returncode == 0, stable.stdout[-3000:]
    assert "cpp_restart" not in stable.stdout, stable.stdout[-3000:]

    with tempfile.TemporaryDirectory() as tmp:
        iter_map = str(Path(tmp) / "iter.nc")
        export_chartmap(export_x, wout, iter_map)
        unstable = run(simple_x, iter_map, 50, 1.5e6, 128)
        advice = re.search(r"unstable at this step, set steps_per_turn >= (\d+)", unstable.stdout)
        assert unstable.returncode != 0 and advice, unstable.stdout[-3000:]
        assert 50 < int(advice.group(1)) <= 81, advice.group(0)
        stable = run(simple_x, iter_map, int(advice.group(1)), 1.5e6, 128)
        assert stable.returncode == 0, stable.stdout[-3000:]
        assert "cpp_restart" not in stable.stdout, stable.stdout[-3000:]


if __name__ == "__main__":
    main()
