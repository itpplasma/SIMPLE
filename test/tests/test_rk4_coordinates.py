#!/usr/bin/env python3
"""Explicit steps of the guiding-centre equations in field and Cartesian coordinates.

usage: test_rk4_coordinates.py SIMPLE_X WOUT

The end points of 10 us orbits must converge to RK45 with a tolerance of 1e-12 at fourth order.
The splined VMEC field (integ_coords = 5) and the VMEC field itself (1) must give the same
orbit: a splined field direction with a part across the flux surfaces does not. Every method
of rk_table must give the orbit of RK45, in double precision and in the vectorised steps.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

CONFIG = """&config
contr_pp = -1e10
netcdffile = 'wout.nc'
trace_time = 1d-5
ntimstep = 2
sbeg = 0.3d0
ntestpart = 32
deterministic = .True.
integ_coords = {coords}
integmode = {integmode}
npoiper2 = {steps}
orbit_coord = {cartesian}
cpu_method = '{cpu_method}'
rk_table = '{table}'
relerr = 1d-12
/
"""


# Steps per turn.
TABLES = {
    "bogacki-shampine3": 512,
    "rk4": 128,
    "cash-karp5": 96,
    "dopri5": 96,
    "tsit5": 96,
    "vern6": 96,
    "vern7": 64,
    "dop853": 64,
}
# Rounding of the single-precision field grows with the coefficients, which reach 207 in vern6.
SINGLE_LIMIT = {"dop853": 8e-6, "vern6": 4e-5}
TABLE_LIMIT = 3e-6


def end_points(
    simple_x,
    wout,
    coords,
    integmode,
    steps,
    cartesian=0,
    table="rk4",
    cpu_method="midpoint64",
):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "wout.nc").symlink_to(wout)
        (work / "simple.in").write_text(
            CONFIG.format(
                coords=coords,
                integmode=integmode,
                steps=steps,
                cartesian=cartesian,
                table=table,
                cpu_method=cpu_method,
            )
        )
        result = subprocess.run(
            [simple_x, "simple.in"],
            cwd=work,
            text=True,
            timeout=300,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        assert result.returncode == 0, result.stdout[-3000:]
        s, theta, phi, _, pitch = np.loadtxt(work / "times_lost.dat")[:, 5:10].T
    radius = np.sqrt(s)
    return np.array([radius * np.cos(theta), radius * np.sin(theta), phi, pitch])


def main():
    simple_x, wout = (str(Path(a).resolve()) for a in sys.argv[1:3])

    def distance(a, b):
        return np.median(abs(a - b).max(axis=0))

    exact = end_points(simple_x, wout, 5, 0, 128)
    failed = False
    for name, cartesian, limit in (("field", 0, 1e-6), ("Cartesian", 3, 1e-4)):
        coarse, fine = (
            distance(end_points(simple_x, wout, 5, 23, n, cartesian), exact)
            for n in (64, 128)
        )
        order = np.log2(coarse / fine)
        print(
            f"{name}: error {coarse:.2e}, half the step {fine:.2e}, order {order:.2f}"
        )
        failed |= not (coarse < limit and order > 3.4)
    for coords in (2, 5):
        reference = end_points(simple_x, wout, coords, 0, 128)
        for table, steps in TABLES.items():
            limits = {
                "midpoint64": 1e-7,
                "midpoint": SINGLE_LIMIT.get(table, TABLE_LIMIT),
            }
            for cpu_method, limit in limits.items():
                error = distance(
                    end_points(
                        simple_x, wout, coords, 23, steps, 0, table, cpu_method
                    ),
                    reference,
                )
                print(f"{table}, coordinates {coords}, {cpu_method}: error {error:.1e}")
                failed |= not error < limit
    direct = end_points(simple_x, wout, 1, 23, 128)
    fine = end_points(simple_x, wout, 5, 23, 128)
    flux = np.median(abs((direct[:2] ** 2).sum(axis=0) - (fine[:2] ** 2).sum(axis=0)))
    # The finite differences of the VMEC field contribute 7e-7, a radial part of the splined
    # direction 6e-6.
    print(f"flux label, VMEC field against its splines: {flux:.2e}")
    failed |= not flux < 2e-6
    assert not failed


if __name__ == "__main__":
    main()
