#!/usr/bin/env python3
"""The guiding centre stops at a step that does not resolve the wells of |B|.

usage: test_guiding_centre_step_limit.py SIMPLE_X TOKAMAK_CHARTMAP

The chartmap is the analytic tokamak of generate_test_boozer_chartmap.f90 with
|B| = B0/(1 + eps cos(theta)). The rate omega/v = sqrt(|d2B/dl2|/(2B)) is computed here
from the |B| and the field components in the file by Fourier derivatives, and h omega = 0.4
gives the smallest npoiper2 of the midpoint rule. RK4 loses the fraction omega T (h omega)**5/72
of an oscillation over the trace time T, so its smallest npoiper2 grows with T**(1/5).
The error of RK45 grows linearly in T: relerr omega T <= 0.01.

npoiper2 = 0 takes the fewest steps at which the midpoint rule changes omega by at most step_error,
by default 1/(4 sqrt(n)) for n markers.
A midpoint step maps an unstable extremum z' = +-omega z to z (1 +- x/2)/(1 -+ x/2) with x = h omega,
so the relative change is ln((1 + x/2)/(1 - x/2))/x - 1.
"""

import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

ALPHA_SPEED = np.sqrt(2 * 3.5e6 * 1.602176634e-19 / 6.6446573e-27) * 1e2  # cm/s
CONFIG = """&config
field_input = 'chartmap.nc'
coord_input = 'chartmap.nc'
isw_field_type = 2
integmode = {integmode}
sbeg = 0.25d0
ntestpart = 2
trace_time = {time}
ntimstep = 2
npoiper2 = {steps}
relerr = {relerr}
deterministic = .True.
{extra}
/
"""


def run(simple_x, chartmap, steps, integmode=3, time=1e-6, relerr=1e-13, extra=""):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "chartmap.nc").symlink_to(chartmap)
        (work / "simple.in").write_text(
            CONFIG.format(
                steps=steps, integmode=integmode, time=time, relerr=relerr, extra=extra
            )
        )
        return subprocess.run(
            [simple_x, "simple.in"],
            cwd=work,
            text=True,
            timeout=120,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )


def major_radius(chartmap):
    with Dataset(chartmap) as d:
        return np.hypot(d["x"][:], d["y"][:])[:, :, 0].mean()


def expected_steps(chartmap):
    """2 pi R0/0.4 max sqrt(|d2B/dl2|/(2B)) for 0.01 <= s <= 0.99."""
    with Dataset(chartmap) as d:
        rho, s = np.array(d["rho"][:]), np.array(d["s"][:])
        bmod = np.array(d["Bmod"][:])[0]
        b_theta, b_phi = np.array(d["B_theta"][:]), np.array(d["B_phi"][:])
        iota = -np.gradient(np.array(d["A_phi"][:]), s, edge_order=2) / d.torflux
    iota = np.interp(rho**2, s, iota)
    m = 1j * np.fft.fftfreq(bmod.shape[0], 1 / bmod.shape[0])[:, None]
    assert abs(bmod[0] - bmod[-1]).max() > 0, (
        "the end point of theta must not be doubled"
    )
    d1 = iota * np.fft.ifft(m * np.fft.fft(bmod, axis=0), axis=0).real
    # d/dl = B/(B_phi + iota B_theta) (d/dphi + iota d/dtheta)
    b_l = bmod * d1 / (b_phi + iota * b_theta)
    d2 = iota * np.fft.ifft(m * np.fft.fft(b_l, axis=0), axis=0).real
    b_ll = bmod * d2 / (b_phi + iota * b_theta)
    # The largest rate grows towards the edge: interpolate it to the end of the range.
    rate = np.sqrt(abs(b_ll) / (2 * bmod)).max(axis=0)
    ends = np.sqrt([0.01, 0.99])
    inside = (rho > ends[0]) & (rho < ends[1])
    largest = max(rate[inside].max(), *np.interp(ends, rho, rate))
    return 2 * np.pi * major_radius(chartmap) / 0.4 * largest


def named_steps(result):
    named = re.search(
        r"guiding-centre losses are wrong .*npoiper2 >= (\d+)", result.stdout
    )
    assert result.returncode != 0 and named, result.stdout[-3000:]
    return int(named.group(1))


def rate_error(steps, expected):
    x = 0.4 * expected / steps
    return np.log((1 + x / 2) / (1 - x / 2)) / x - 1


def check_automatic_steps(simple_x, chartmap, expected):
    def chosen(extra="", **keys):
        result = run(simple_x, chartmap, 0, extra=extra, **keys)
        named = re.search(r"Automatic step: npoiper2 = (\d+)", result.stdout)
        assert result.returncode == 0 and named, result.stdout[-3000:]
        return int(named.group(1))

    # 3 % is the error of expected, 1 step the rounding, and the error is quadratic in the step.
    for error in (1e-5, 1e-6):
        steps = chosen(f"step_error = {error}")
        assert abs(rate_error(steps, expected) / error - 1) < 0.08, (error, steps)
    assert chosen("step_error = 1e-6", time=1e-5) == steps
    # The default error is half the largest statistical error of n markers.
    assert chosen() == 32
    markers = 1000000
    needed = next(n for n in range(int(expected), 9999) if rate_error(n, expected) < 0.25 / 1000)
    assert needed > 40, needed
    steps = chosen(f"ntestpart = {markers}", time=1e-8)
    assert abs(steps - needed) <= 1 + 0.03 * needed, (steps, needed)
    # Orbit output and classification follow single steps.
    assert chosen("output_orbits_macrostep = .True.") == 256
    rejected = run(simple_x, chartmap, 0, extra="step_error = -1")
    assert rejected.returncode != 0 and "step_error" in rejected.stdout, rejected.stdout


def main():
    simple_x, chartmap = (str(Path(a).resolve()) for a in sys.argv[1:3])
    expected = expected_steps(chartmap)
    coarse = run(simple_x, chartmap, 1)
    steps = named_steps(coarse)
    assert abs(steps - expected) <= 1 + 0.03 * expected, (steps, expected)

    check_automatic_steps(simple_x, chartmap, expected)

    fine = run(simple_x, chartmap, steps)
    assert fine.returncode == 0, fine.stdout[-3000:]
    # Symplectic Euler passes the same limit with a warning that names 0.4/0.06 times the steps.
    assert "symplectic Euler" not in fine.stdout, fine.stdout[-3000:]
    for euler in (1, 2):
        warned = run(simple_x, chartmap, steps, integmode=euler)
        named = re.search(r"symplectic Euler .*npoiper2 >= (\d+)", warned.stdout)
        assert warned.returncode == 0 and named, warned.stdout[-3000:]
        enough = int(named.group(1))
        assert abs(enough * 0.06 / 0.4 - expected) <= 1 + 0.03 * expected, enough
        quiet = run(simple_x, chartmap, enough, integmode=euler)
        assert quiet.returncode == 0, quiet.stdout[-3000:]
        assert "symplectic Euler" not in quiet.stdout, quiet.stdout[-3000:]

    # 32 times the trace time needs twice as many RK4 steps. SIMPLE stops before the trace,
    # so the times can be long enough for numbers that differ by more than the rounding.
    short, long = (
        named_steps(run(simple_x, chartmap, 1, 23, t)) for t in (10.0, 320.0)
    )
    phase = 0.4 * expected * ALPHA_SPEED * 10.0 / (2 * np.pi * major_radius(chartmap))
    assert abs(short - 0.4 * expected * phase**0.2 / 3) <= 1 + 0.04 * short, (
        short,
        phase,
    )
    assert abs(long - 2 * short) <= 1, (short, long)
    # RK45 controls its own step and needs a tolerance that falls with the trace time.
    loose = run(simple_x, chartmap, 1, integmode=0, time=10.0, relerr=1e-3)
    named = re.search(r"losses are wrong .*relerr <= +(\S+)", loose.stdout)
    assert loose.returncode != 0 and named, loose.stdout[-3000:]
    assert abs(float(named.group(1)) * phase / 0.01 - 1) < 0.1, (named.group(1), phase)
    tolerance = 0.95 * 0.01 / (phase * 1e-7)
    adaptive = run(simple_x, chartmap, 1, integmode=0, relerr=tolerance)
    assert "losses are wrong" not in adaptive.stdout, adaptive.stdout[-3000:]
    assert adaptive.returncode == 0, adaptive.stdout[-3000:]


if __name__ == "__main__":
    main()
