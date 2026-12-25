#!/usr/bin/env python3
"""Collisions on the vector and CUDA paths against the double-precision path.

usage: test_collision_paths.py SIMPLE_X EXPORT_BOOZER_CHARTMAP_X WOUT [gpu]

All paths draw the same random numbers for a marker, so its energy, pitch and flux label
agree up to the difference of the orbits, which a run without collisions measures. The
kick adds its rounding in single precision for guiding centres. For the other two, the
vector path takes |B| from the cubic interpolation on the grid of the chart, and the kick
moves the gyrophase and with it the orbit.
"""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

MARKERS, TIME = 32, 1e-4
CONFIG = """&config
{field}
integmode = 3
startmode = 2
ntestpart = {markers}
trace_time = {time}
ntimstep = 11
npoiper2 = {steps}
contr_pp = -1d10
deterministic = .true.
swcoll = {collisions}
{path}
/
"""
PATHS = {"double": "cpu_method = 'midpoint64'",
         "vector": "cpu_method = 'midpoint'",
         "gpu": "gpu_mode = 'production'\ngpu_method = 'midpoint'"}
VMEC = "netcdffile = '{wout}'\nmultharm = 5\nisw_field_type = {kind}"
CHARTMAP = ("field_input = 'chartmap.nc'\ncoord_input = 'chartmap.nc'\n"
            "isw_field_type = 2\norbit_model = {kind}\norbit_coord = 1")
# Fraction of the effect of the collisions by which the paths may differ, last entry.
CASES = {"canonical flux": (VMEC, 0, 256, 1e-3), "Boozer": (VMEC, 2, 256, 1e-3),
         "Meiss": (VMEC, 3, 256, 1e-3), "Albert": (VMEC, 4, 256, 1e-3),
         "full orbit": (CHARTMAP, 7, 4096, 0.1), "Pauli particle": (CHARTMAP, 8, 1024, 0.1)}


def trace(simple_x, work, field, steps, path, collisions):
    (work / "simple.in").write_text(CONFIG.format(
        field=field, steps=steps, path=PATHS[path], markers=MARKERS, time=TIME,
        collisions=".true." if collisions else ".false."))
    proc = subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=600,
                          capture_output=True, env=dict(os.environ, OMP_NUM_THREADS="4"))
    assert proc.returncode == 0, (proc.stdout + proc.stderr)[-3000:]
    assert ("markers per thread at once" in proc.stdout) == (path == "vector")
    end = np.loadtxt(work / "times_lost.dat")
    code = np.loadtxt(work / "orbit_exit_code.dat", usecols=1)
    return {"s": end[:, 5], "p": end[:, 8], "pitch": end[:, 9]}, code


def main():
    simple_x, export, wout = (str(Path(a).resolve()) for a in sys.argv[1:4])
    fast = "gpu" if sys.argv[4:] == ["gpu"] else "vector"
    i = np.arange(1, MARKERS + 1)
    pitch = -0.97 + 1.94 * ((0.618034 * i) % 1)
    start = np.column_stack([np.full(MARKERS, 0.4), 2.399963 * i % 6.28, 1.1 * i % 6.28,
                             np.ones(MARKERS), pitch])
    failed = []
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "simple.in").write_text(
            f"&config\nnetcdffile = '{wout}'\nisw_field_type = 2\n/\n")
        subprocess.run([export, "chartmap.nc"], cwd=work, check=True, timeout=300,
                       stdout=subprocess.DEVNULL)
        np.savetxt(work / "start.dat", start, fmt="%.17e")
        for name, (field, kind, steps, share) in CASES.items():
            field = field.format(wout=wout, kind=kind)
            run = {(path, on): trace(simple_x, work, field, steps, path, on)
                   for path in ("double", fast) for on in (False, True)}
            kept = np.all([code == 0 for _, code in run.values()], axis=0)
            for key in ("s", "p", "pitch"):
                a, b, free_a, free_b = (run[k][0][key][kept] for k in (
                    ("double", True), (fast, True), ("double", False), (fast, False)))
                apart, orbit = (np.median(abs(x - y)) for x, y in ((a, b), (free_a, free_b)))
                effect = np.median(abs(a - free_a))
                print(f"{name:15s} {key:6s} kept {kept.sum()} paths {apart:.1e} "
                      f"without collisions {orbit:.1e} effect of collisions {effect:.1e}")
                if effect < 1e-4 or apart > 3*orbit + share*effect:
                    failed.append((name, key))
            if kept.sum() < MARKERS//2:
                failed.append((name, "lost"))
    assert not failed, failed


if __name__ == "__main__":
    main()
