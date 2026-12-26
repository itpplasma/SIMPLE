#!/usr/bin/env python3
"""Prompt alpha losses agree between VMEC, GVEC and SPECTRE on the same field.

The Landreman-Paul QA reactor case is given three times: as the VMEC wout, as
a Boozer chartmap of a converged GVEC solve from that wout, and as the same
vacuum field in eight SPECTRE volumes whose interfaces are VMEC surfaces.
Paired start points put each marker at the same physical point in each
representation. The markers lost within the trace time on the VMEC route must
be the same markers on the other routes, at loss times that agree to
LOSS_TIME_RTOL, and no marker may end numerically.

usage: test_qa_paired_losses.py SIMPLE_X DATA_DIR
DATA_DIR holds wout_qa.nc, boozer_chartmap_gvec.nc, qa_samefield.h5 and the
start files, as fetched by `make qa-paired-losses-fetch` from plasma/data
TESTS/SIMPLE/qa_paired_losses (provenance in its README.md).
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


TRACE_TIME = 2.0e-4
LOSS_TIME_RTOL = 0.02
EXIT_COMPLETED, EXIT_LCFS, EXIT_SKIPPED = 0, 1, 3


def config(field, coords, startmode, nmarkers):
    return f"""&config
field_input = '{field}'
coord_input = '{coords}'
integ_coords = {6 if str(field).endswith('.h5') else 2}
integmode = 3
npoiper2 = 256
trace_time = {TRACE_TIME}
ntestpart = {nmarkers}
startmode = {startmode}
facE_al = 1d0
contr_pp = -1d10
deterministic = .true.
/
"""


def run(binary, field, coords, starts, startmode):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        np.savetxt(work / "start.dat", starts, fmt="%.17g")
        (work / "simple.in").write_text(
            config(field, coords, startmode, len(starts)))
        proc = subprocess.run([str(binary), "simple.in"], cwd=work,
                              capture_output=True, text=True, timeout=600)
        if proc.returncode != 0:
            raise RuntimeError(proc.stdout[-2000:] + proc.stderr[-2000:])
        code = np.loadtxt(work / "orbit_exit_code.dat", ndmin=2)[:, 1].astype(int)
        t_lost = np.loadtxt(work / "times_lost.dat", ndmin=2)[:, 1]
    numerical = ~np.isin(code, (EXIT_COMPLETED, EXIT_LCFS, EXIT_SKIPPED))
    if numerical.any():
        raise AssertionError(f"{field.name}: numerical exits {code[numerical]}")
    return code == EXIT_LCFS, t_lost


def compare(name, reference, other):
    lost_ref, t_ref = reference
    lost, t = other
    if not lost_ref.any():
        raise AssertionError("reference loses no marker; the check is empty")
    if not np.array_equal(lost_ref, lost):
        raise AssertionError(
            f"{name}: lost markers {np.flatnonzero(lost) + 1} "
            f"differ from VMEC {np.flatnonzero(lost_ref) + 1}")
    rel = np.abs(t[lost] - t_ref[lost]) / t_ref[lost]
    if rel.max() > LOSS_TIME_RTOL:
        raise AssertionError(f"{name}: loss times differ by up to {rel.max():.3g}")
    print(f"{name}: {lost.sum()} of {lost.size} markers lost as on VMEC, "
          f"loss times within {rel.max():.2e}")


def main():
    binary, data = (Path(a).resolve() for a in sys.argv[1:])
    wout = data / "wout_qa.nc"
    starts_vmec = np.loadtxt(data / "starts_vmec.dat", ndmin=2)
    starts_spectre = np.loadtxt(data / "starts_spectre.dat", ndmin=2)
    starts_boozer = np.loadtxt(data / "starts_boozer.dat", ndmin=2)

    vmec = run(binary, wout, wout, starts_vmec, 2)
    spectre_h5 = data / "qa_samefield.h5"
    compare("SPECTRE", vmec, run(binary, spectre_h5, spectre_h5, starts_spectre, 2))

    # At s = 0.3 this marker is lost only if it starts 0.002 further out. The two
    # equilibria agree on that limit to 0.002, so it starts away from it.
    starts_boozer[3, 0] = 0.31

    vmec_boozer = run(binary, wout, wout, starts_boozer, 6)
    chartmap = data / "boozer_chartmap_gvec.nc"
    compare("GVEC", vmec_boozer, run(binary, chartmap, chartmap, starts_boozer, 6))


if __name__ == "__main__":
    main()
