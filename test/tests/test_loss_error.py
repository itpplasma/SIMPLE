#!/usr/bin/env python3
"""loss_error.dat against two complete runs, with N and with 2N steps.

The change in loss_error.dat comes from the lost markers and a fifth of the confined ones.
It has to agree with the difference of the complete runs within its own standard error, and
exactly in the lost markers, which are all traced again. The change in
loss_error_radial.dat has to agree with a complete run in canonical flux coordinates.

The second equilibrium has a radial field component, which the midpoint step in Boozer
coordinates leaves out.

A file with a wrong angle of the straight field lines has a radial current. The change in
loss_error_equilibrium.dat has to agree with a complete run from the undamaged file.

Usage: test_loss_error.py SIMPLE_X WOUT_NC WOUT_FINITE_BETA_NC
"""
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import netCDF4
import numpy as np

STEPS = 4
MARKERS = 2048
# Factor of lambda, which makes a radial drift of about a tenth of the grad-B drift.
DAMAGE = 1.5
CONFIG = """&config
netcdffile = '{wout}'
integ_coords = {kind}
integmode = 3
ntestpart = {markers}
sbeg = 0.5d0
trace_time = 1d-2
ntimstep = 50
{steps}
deterministic = .true.
allow_poor_equilibrium = .true.
poor_equilibrium_reason = 'coarse steps are the test'
check_losses = {check}
/
"""


def lost_over_time(simple_x, wout, check, steps="", kind=2):
    """The tables of the errors, the confined fraction over time and the output."""
    with tempfile.TemporaryDirectory() as work:
        work = Path(work)
        (work / "simple.in").write_text(CONFIG.format(
            wout=wout, steps=steps, check=check, kind=kind, markers=MARKERS))
        proc = subprocess.run([simple_x, "simple.in"], cwd=work, text=True, timeout=300,
                              capture_output=True)
        assert proc.returncode == 0, (proc.stdout + proc.stderr)[-3000:]
        tables = {f.stem: np.loadtxt(f) for f in work.glob("loss_error*.dat")}
        assert bool(tables) == (check == ".true.")
        with netCDF4.Dataset(work / "results.nc") as results:
            for name, table in tables.items():
                stored = [results[v][:] for v in
                          ("loss_time", name, name + "_standard_error")]
                assert np.allclose(stored, table.T[[0, 4, 5]], rtol=1e-6, atol=0)
        confined = np.loadtxt(work / "confined_fraction.dat")
        return tables, confined[:, 1] + confined[:, 2], proc.stdout


def check_steps(simple_x, wout):
    """Steps so coarse that the change exceeds its error."""
    tables, coarse, output = lost_over_time(simple_x, wout, ".true.",
                                            f"npoiper2 = {STEPS}")
    _, fine, _ = lost_over_time(simple_x, wout, ".false.", f"npoiper2 = {2*STEPS}")
    _, lost, low, high, change, error = tables["loss_error"].T
    expected = coarse - fine
    print(f"lost {1 - coarse[-1]:.4f} and {1 - fine[-1]:.4f}, change {expected[-1]:+.4f}, "
          f"loss_error.dat {change[-1]:+.4f} +- {error[-1]:.4f}")
    # The table has 7 digits.
    assert abs(lost[-1] - (1 - coarse[-1])) < 1e-6
    assert np.all((low <= lost) & (lost <= high) & (low >= 0) & (high <= 1))
    assert np.all(abs(change - expected) <= 4*error)
    assert abs(expected[-1]) > 3*error[-1]
    assert "WARNING: the steps change the losses" in output


def check_tolerance(simple_x, wout):
    """RK45 takes a tolerance instead of steps, and the check 1/32 of it.

    The largest accepted error and long traces from the outer half, because the losses
    from this file do not depend on any tolerance that SIMPLE accepts by default.
    """
    keys = ("integmode = 0\nsbeg = 0.7d0\ntrace_time = 16d-3\nntimstep = 2001\n"
            "ntestpart = 512\nstep_error = 0.9d0\nrelerr = {}")
    tables, coarse, _ = lost_over_time(simple_x, wout, ".true.", keys.format(1e-6))
    _, fine, _ = lost_over_time(simple_x, wout, ".false.", keys.format(1e-6/32))
    _, lost, _, _, change, error = tables["loss_error"].T
    expected = coarse - fine
    print(f"RK45: lost {1 - coarse[-1]:.4f} and {1 - fine[-1]:.4f}, "
          f"loss_error.dat {change[-1]:+.4f} +- {error[-1]:.4f}, "
          f"largest change {abs(change).max():.4f}")
    assert abs(lost[-1] - (1 - coarse[-1])) < 1e-6
    assert np.all(abs(change - expected) <= 4*error)
    # Some markers are lost at another time, and none without a change of the tolerance.
    assert np.any(change != 0)


def check_radial_component(simple_x, wout):
    """Automatic steps, so that only the field differs."""
    tables, boozer, _ = lost_over_time(simple_x, wout, ".true.")
    _, flux, _ = lost_over_time(simple_x, wout, ".false.", kind=0)
    _, lost, _, _, change, error = tables["loss_error_radial"].T
    expected = boozer[-1] - flux[-1]
    print(f"Boozer to flux coordinates: change {expected:+.4f}, "
          f"loss_error_radial.dat {change[-1]:+.4f} +- {error[-1]:.4f}")
    assert abs(lost[-1] - (1 - boozer[-1])) < 1e-6
    assert abs(change[-1] - expected) <= 3*error[-1]


def check_radial_current(simple_x, wout):
    """The surfaces of both files are the same, and so are the start positions."""
    keep = "remove_radial_current = .false."
    with tempfile.TemporaryDirectory() as work:
        damaged = Path(work) / "damaged.nc"
        shutil.copy(wout, damaged)
        with netCDF4.Dataset(damaged, "a") as data:
            data["lmns"][:] *= DAMAGE
        for kind in (0, 3):
            tables, wrong, output = lost_over_time(simple_x, damaged, ".true.", keep, kind=kind)
            _, right, quiet = lost_over_time(simple_x, wout, ".false.", keep, kind=kind)
            _, lost, _, _, change, error = tables["loss_error_equilibrium"].T
            expected = wrong[-1] - right[-1]
            print(f"integ_coords = {kind}: losses {1 - wrong[-1]:.4f} with and "
                  f"{1 - right[-1]:.4f} without the damage, change {expected:+.4f}, "
                  f"loss_error_equilibrium.dat {change[-1]:+.4f} +- {error[-1]:.4f}")
            assert abs(lost[-1] - (1 - wrong[-1])) < 1e-6
            assert abs(change[-1] - expected) <= 3*error[-1]
            assert abs(expected) > 3*error[-1]
            assert "The losses of this" in output
            assert "WARNING: an equilibrium has no radial current" not in quiet
        # The default removes the current of the damaged file and warns as well.
        tables, solved, output = lost_over_time(simple_x, damaged, ".true.")
        _, right, _ = lost_over_time(simple_x, wout, ".false.")
        print(f"Lambda solved again: losses {1 - solved[-1]:.4f}, "
              f"undamaged file {1 - right[-1]:.4f}")
        # The solution has more modes than the file, and its innermost surface is damaged.
        assert abs(solved[-1] - right[-1]) < 0.005
        assert "Lambda was solved again" in output
        assert "loss_error_equilibrium" not in tables


def main():
    simple_x, wout, finite_beta = (str(Path(a).resolve()) for a in sys.argv[1:4])
    check_steps(simple_x, wout)
    check_tolerance(simple_x, wout)
    check_radial_component(simple_x, finite_beta)
    check_radial_current(simple_x, wout)


if __name__ == "__main__":
    main()
