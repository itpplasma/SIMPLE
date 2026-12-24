#!/usr/bin/env python3
"""Multi-volume SPECTRE alpha-loss run: accounting, interface crossings,
mirror classification, fixed-seed reproducibility, and RK45 against the
symplectic integrator in the axis volume."""
import os
import re
import subprocess
import sys
import tempfile

import numpy as np

from spectre_test_utils import axis_volume

TRACE_TIME = 1.0e-3
NPART = 64
# 35 keV: the gyroradius stays small against the volume widths of the
# 3-volume fixture (|B| = 0.34 T), and about a third of the markers is lost.
FACE_AL_MULTI = 100.0
# 3.5 keV in the axis volume alone: about half of the markers is lost.
FACE_AL_AXIS = 1000.0
NPART_AXIS = 128
EXIT_CONFINED, EXIT_LOST = 0, 1


def write_input(path, h5, integmode, ntestpart, face_al):
    lines = [
        "&config",
        f"  field_input = '{h5}'",
        "  integ_coords = 6",
        f"  integmode = {integmode}",
        f"  trace_time = {TRACE_TIME}",
        "  sbeg = 0.5d0",
        f"  ntestpart = {ntestpart}",
        "  ntimstep = 100",
        "  npoiper2 = 256",
        "  relerr = 1d-10",
        f"  facE_al = {face_al}",
        "  deterministic = .True.",
        "  ran_seed = 12345",
        "/",
    ]
    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def run(binary, workdir, h5, integmode=3, ntestpart=NPART,
        face_al=FACE_AL_MULTI):
    write_input(os.path.join(workdir, "simple.in"), h5, integmode, ntestpart,
                face_al)
    proc = subprocess.run([binary, "simple.in"], cwd=workdir,
                          capture_output=True, text=True, timeout=120)
    if proc.returncode != 0:
        raise RuntimeError(f"simple.x failed:\n{proc.stdout[-3000:]}\n"
                           f"{proc.stderr[-1500:]}")
    return proc.stdout


def exit_codes(workdir):
    return np.loadtxt(os.path.join(workdir, "orbit_exit_code.dat"))[:, 1].astype(int)


def check_accounting(work, out, failures):
    tl = np.loadtxt(os.path.join(work, "times_lost.dat"))
    code = exit_codes(work)
    cf = np.loadtxt(os.path.join(work, "confined_fraction.dat"))
    if tl.shape[0] != NPART or code.size != NPART:
        failures.append(f"accounting: {tl.shape[0]} records for {NPART} markers")
        return
    if not np.all(np.isin(code, [EXIT_CONFINED, EXIT_LOST])):
        failures.append(f"accounting: exit codes {sorted(set(code))}, "
                        "expected only confined (0) and lost (1)")
    confined, lost = code == EXIT_CONFINED, code == EXIT_LOST
    if not np.all(np.isclose(tl[confined, 1], TRACE_TIME, rtol=1e-12)):
        failures.append("accounting: a confined marker ends before trace_time")
    if not np.all((tl[lost, 1] > 0.0) & (tl[lost, 1] < TRACE_TIME)):
        failures.append("accounting: a lost marker has no loss time in (0, trace_time)")
    if not (confined.any() and lost.any()):
        failures.append("accounting: no loss or no confined marker, the case "
                        "does not test losses")
    if not np.isclose(cf[0, 1] + cf[0, 2], 1.0):
        failures.append(f"accounting: initial confined fraction {cf[0, 1] + cf[0, 2]}")
    final = (cf[-1, 1] + cf[-1, 2]) * NPART
    if not np.isclose(final, confined.sum()):
        failures.append(f"accounting: confined_fraction.dat ends at {final} "
                        f"markers, exit codes give {confined.sum()}")

    crossings = re.search(r"full-orbit entries, exits, losses, failures[^:]*:"
                          r"\s*(\d+)\s+(\d+)\s+(\d+)\s+(\d+)", out)
    entries = exits = 0
    if not crossings:
        failures.append("crossings: full-orbit summary line missing")
    else:
        entries, exits, _, fails = (int(g) for g in crossings.groups())
        if entries == 0 or exits == 0:
            failures.append("crossings: no marker reached an interface")
        if fails:
            failures.append(f"crossings: {fails} full-orbit failures")

    # Trapped-passing split at the start against the mirror criterion on the
    # starting surface: trapped iff v_par^2 < 2 mu (Bmax - B), i.e.
    # perp_inv = (1 - lambda^2)/B > 1/Bmax.
    m = re.search(r"bmin =\s*([0-9.E+-]+)\s*bmax =\s*([0-9.E+-]+)", out)
    if not m:
        failures.append("classification: surface bmin/bmax line missing")
    else:
        bmax = float(m.group(2))
        code_trapped = tl[:, 2] > 0.0
        mirror_trapped = tl[:, 4] > 1.0 / bmax
        if not np.array_equal(code_trapped, mirror_trapped):
            failures.append("classification: trap_par disagrees with the mirror "
                            f"criterion on {int((code_trapped != mirror_trapped).sum())} markers")
        if not (code_trapped.any() and (~code_trapped).any()):
            failures.append("classification: one class is empty")
    print(f"multi-volume: lost {int(lost.sum())}/{NPART}, full-orbit "
          f"entries {entries}, exits {exits}")


def rk45_against_symplectic(binary, source, failures):
    lost = {}
    with axis_volume(source) as field:
        for mode in (3, 0):
            with tempfile.TemporaryDirectory() as work:
                run(binary, work, field, integmode=mode, ntestpart=NPART_AXIS,
                    face_al=FACE_AL_AXIS)
                lost[mode] = float(np.mean(exit_codes(work) == EXIT_LOST))
    p = 0.5 * (lost[3] + lost[0])
    two_sigma = 2.0 * np.sqrt(2.0 * p * (1.0 - p) / NPART_AXIS)
    print(f"axis volume: lost fraction symplectic {lost[3]:.3f}, "
          f"RK45 {lost[0]:.3f}, 2 sigma {two_sigma:.3f}")
    if not 0.0 < p < 1.0:
        failures.append("RK45: lost fraction 0 or 1, the case does not test losses")
    if abs(lost[3] - lost[0]) > two_sigma:
        failures.append(f"RK45: lost fraction {lost[0]:.3f} against symplectic "
                        f"{lost[3]:.3f}, beyond 2 sigma {two_sigma:.3f}")


def main():
    binary, source = sys.argv[1:3]
    failures = []
    outputs = []
    for _ in range(2):
        with tempfile.TemporaryDirectory() as work:
            out = run(binary, work, source)
            if not outputs:
                check_accounting(work, out, failures)
            with open(os.path.join(work, "times_lost.dat"), "rb") as f:
                outputs.append(f.read())
    if outputs[0] != outputs[1]:
        failures.append("reproducibility: fixed-seed runs differ")
    rk45_against_symplectic(binary, source, failures)
    assert not failures, "\n".join(failures)
    print("SPECTRE multi-volume losses PASS")


if __name__ == "__main__":
    main()
