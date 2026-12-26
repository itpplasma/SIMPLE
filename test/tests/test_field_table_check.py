#!/usr/bin/env python3
"""The start of a run compares the table of the canonical field with the VMEC file.

usage: test_field_table_check.py SIMPLE_X WOUT

The derivatives of a spline of degree k on a grid with the spacing h have an error of order
h**k. For the third degree a grid with half the spacing has at most 1/4 of the error, with
a factor 2 left for the approach to this order. A table that misses a term of the field
keeps its error on every grid. The warning must follow the accepted error, step_error.
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

CONFIG = """&config
netcdffile = '{wout}'
isw_field_type = {kind}
ntestpart = 1
trace_time = 1d-7
ntimstep = 2
deterministic = .true.
allow_poor_equilibrium = .true.
poor_equilibrium_reason = 'coarse tables are the test'
{extra}
/
"""
GRID = "canonical_grid_ntheta = {0}\ncanonical_grid_nphi = {0}\n"
# 24 lines are the fewest that resolve the poloidal harmonics up to 11.
# The last number is the largest allowed error on the finer grid relative to the coarse one.
# For the first two SIMPLE refines both angular grids until quintic splines resolve the
# field, so cubic splines show the convergence.
CUBIC = "\nns_s = 3\nns_tp = 3"
FIELDS = {"canonical flux": (0, "multharm = 3" + CUBIC, "multharm = 6" + CUBIC, 1/2),
          "Boozer": (2, "multharm = 3" + CUBIC, "multharm = 6" + CUBIC, 1/2),
          "Meiss": (3, GRID.format(24), GRID.format(48), 1/4),
          "Albert": (4, GRID.format(24), GRID.format(48), 1/4)}


def table_error(simple_x, wout, kind, extra):
    """Errors of |B| and of the parallel drift, and whether SIMPLE warned."""
    with tempfile.TemporaryDirectory() as work:
        (Path(work) / "simple.in").write_text(
            CONFIG.format(wout=wout, kind=kind, extra=extra))
        proc = subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=300,
                              capture_output=True)
    named = re.search(r"in the field table: +(\S+) +(\S+)", proc.stdout)
    assert proc.returncode == 0 and named, (proc.stdout + proc.stderr)[-3000:]
    return (float(named.group(1)), float(named.group(2)),
            "field table error is above" in proc.stdout)


def main():
    simple_x, wout = (str(Path(a).resolve()) for a in sys.argv[1:3])
    failed = False
    for name, (kind, coarse, fine, ratio) in FIELDS.items():
        *error, _ = table_error(simple_x, wout, kind, coarse)
        *better, _ = table_error(simple_x, wout, kind, fine)
        print(f"{name}: coarse {error}, fine {better}")
        failed |= not all(b <= ratio*e for e, b in zip(error, better))
        for factor, expected in ((0.8, True), (1.2, False)):
            *_, warned = table_error(simple_x, wout, kind,
                                     f"{coarse}\nstep_error = {factor*max(error)}")
            print(f"{name}: accepted {factor} times the error, warning {warned}")
            failed |= warned != expected
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
