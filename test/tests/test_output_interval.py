#!/usr/bin/env python3
"""The output times change neither the orbits nor the losses.

usage: test_output_interval.py SIMPLE_X WOUT CHARTMAP SPECTRE_FILE

Each method traces the same markers with 2, 10 and 1000 output times, which lie between its
steps, with and without orbit output. All must give the same loss times bit for bit. The
confined fraction at t is the fraction of the markers with a later loss time. A marker of
the orbit output ends on its loss time, and its positions between the steps are as accurate
as those at the end of a step, measured against a run with 16 times the steps.
"""

import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

OUTPUTS = (2, 10, 1000)
VMEC = "field_input = 'wout.nc'\ncoord_input = 'wout.nc'\nsbeg = 0.6d0\n"
CHARTMAP = (
    "field_input = 'chartmap.nc'\ncoord_input = 'chartmap.nc'\ninteg_coords = 2\n"
    "orbit_coord = 1\nsbeg = 0.8d0\nparticle_energy_eV = 35d3\ncontr_pp = -1d10\n"
)
SPECTRE = "field_input = 'spectre.h5'\ninteg_coords = 6\nsbeg = 0.5d0\nrelerr = 1d-10\n"
ORBITS = "output_orbits_macrostep = .True.\n"
WARM = "swcoll = .True.\n"


def method(integmode, coordinates=2, more=""):
    return VMEC + f"integ_coords = {coordinates}\nintegmode = {integmode}\n{more}"


# Name: input, trace time, steps per turn, markers, and whether orbit output is possible.
CASES = {
    "midpoint": (method(3), 2e-4, 64, 64, True),
    "midpoint, flux": (method(3, 0), 2e-4, 64, 64, True),
    "midpoint, collisions": (method(3, more=WARM), 2e-4, 64, 64, True),
    "Euler, collisions": (method(1, more=WARM), 2e-4, 64, 64, True),
    "Lobatto": (method(15), 1e-4, 64, 32, True),
    "RK4": (method(23), 2e-4, 64, 64, True),
    "RK4, VMEC coordinates": (method(23, 1), 2e-4, 64, 64, True),
    "RK45": (method(0), 2e-4, 64, 64, True),
    "RK45, canonical": (method(22), 1e-4, 64, 32, True),
    "Bulirsch-Stoer": (method(21), 1e-4, 64, 32, True),
    "TDRK, adaptive": (method(25), 1e-4, 64, 32, True),
    "classifiers": (method(3, more="tcut = 1d-4\n"), 2e-4, 64, 64, False),
    "full orbit": (CHARTMAP + "orbit_model = 7\n", 2e-5, 2048, 32, True),
    "Pauli particle": (CHARTMAP + "orbit_model = 8\n", 2e-5, 2048, 32, True),
    "SPECTRE, midpoint": (SPECTRE + "integmode = 3\n", 2e-5, 256, 32, True),
}


def run(simple_x, files, work, case, outputs, orbits, refine=1):
    keys, time, steps, markers, _ = CASES[case]
    work.mkdir()
    for name, path in files.items():
        (work / name).symlink_to(path)
    (work / "simple.in").write_text(
        f"&config\n{keys}{ORBITS if orbits else ''}trace_time = {time}\nntimstep = {outputs}\n"
        f"npoiper2 = {steps*refine}\nntestpart = {markers}\n"
        "deterministic = .True.\ncheck_losses = .False.\n/\n"
    )
    log = subprocess.run(
        [simple_x, "simple.in"],
        cwd=work,
        env=dict(os.environ, OMP_NUM_THREADS="4"),
        text=True,
        timeout=100,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    assert log.returncode == 0, f"{case}, {outputs} outputs: {log.stdout[-2000:]}"
    return np.loadtxt(work / "times_lost.dat")[:, 1]


def check_confined_fraction(work, case, lost_at):
    """Skipped markers have the time -1, and unresolved ones, without a time, do not count."""
    table = np.loadtxt(work / "confined_fraction.dat", ndmin=2)
    time = CASES[case][1]
    np.testing.assert_allclose(table[:, 0], time * np.linspace(0, 1, len(table)), atol=1e-12 * time)
    lost = (lost_at >= 0) & (lost_at < time * (1 - 1e-9))
    resolved = np.isfinite(lost_at).sum()
    expected = [1 - np.sum(lost & (lost_at <= t)) / resolved for t in table[:, 0]]
    if np.isfinite(lost_at).all():
        np.testing.assert_allclose(table[:, 1] + table[:, 2], expected, atol=1e-6, err_msg=case)
    return lost.sum()


def check_orbits(work, case, lost_at):
    with Dataset(work / "orbits.nc") as d:
        time = np.ma.filled(d["time"][:], np.nan)
    grid = CASES[case][1] * np.linspace(0, 1, len(time))
    for i in np.flatnonzero((lost_at > 0) & (lost_at < CASES[case][1] * (1 - 1e-9))):
        before = np.sum(grid < lost_at[i])
        np.testing.assert_allclose(time[:before, i], grid[:before], atol=1e-15, err_msg=case)
        # The SPECTRE paths do not write the loss point.
        on_edge = np.isnan(time[before, i]) if "SPECTRE" in case else (
            abs(time[before, i] - lost_at[i]) < 1e-12 * grid[-1]
        )
        assert on_edge, case
        assert np.isnan(time[before + 1 :, i]).all(), case


def check_case(simple_x, files, base, case):
    base = base / case.replace(" ", "_").replace(",", "")
    base.mkdir()
    runs = {(n, False): run(simple_x, files, base / f"{n}", case, n, False) for n in OUTPUTS}
    if CASES[case][4]:
        # Orbit output needs the double-precision path, which has its own rounding.
        runs |= {(n, True): run(simple_x, files, base / f"{n}o", case, n, True) for n in OUTPUTS}
    lost = 0
    for (outputs, orbits), times in runs.items():
        np.testing.assert_array_equal(
            times,
            runs[OUTPUTS[0], orbits],
            f"{case}: loss times with {outputs} outputs, orbit output {orbits}",
        )
        work = base / f"{outputs}{'o' if orbits else ''}"
        lost = check_confined_fraction(work, case, times)
        if orbits:
            check_orbits(work, case, times)
    return f"{case}: {lost} lost"


def check_positions(simple_x, files, base):
    """Midpoint has errors of second order. An output that is off by a part of a step
    moves the particle by up to 1/64 of a turn."""
    s = []
    for refine in (1, 16):
        work = base / f"fine{refine}"
        run(simple_x, files, work, "midpoint", 100, True, refine)
        with Dataset(work / "orbits.nc") as d:
            s.append(np.ma.filled(d["phi"][:], np.nan))
    confined = np.isfinite(s[0][-1]) & np.isfinite(s[1][-1])
    error = np.median(abs(s[0] - s[1])[:, confined], axis=1)
    assert confined.sum() > 10 and error[1:-1].max() < 5 * error[-10:].max(), error
    assert error.max() < 0.1 * 2 * np.pi / 64, error


def main():
    simple_x = str(Path(sys.argv[1]).resolve())
    names = ("wout.nc", "chartmap.nc", "spectre.h5")
    files = {name: Path(path).resolve() for name, path in zip(names, sys.argv[2:5])}
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(3) as pool:
        base = Path(tmp)
        jobs = {c: pool.submit(check_case, simple_x, files, base, c) for c in CASES}
        positions = pool.submit(check_positions, simple_x, files, base)
        failed = []
        for case, job in [*jobs.items(), ("positions", positions)]:
            try:
                print(job.result() or "positions: passed", flush=True)
            except AssertionError as error:
                failed.append(case)
                print(f"FAILED {case}: {str(error)[:600]}", flush=True)
    if failed:
        sys.exit(f"failed: {', '.join(failed)}")


if __name__ == "__main__":
    main()
