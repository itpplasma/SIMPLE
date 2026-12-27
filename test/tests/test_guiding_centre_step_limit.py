#!/usr/bin/env python3
"""The guiding centre stops at a step that does not resolve the wells of |B|.

usage: test_guiding_centre_step_limit.py SIMPLE_X TOKAMAK_CHARTMAP WOUT

The chartmap is the analytic tokamak of generate_test_boozer_chartmap.f90 with
|B| = B0/(1 + eps cos(theta)). The rate omega/v = sqrt(|d2B/dl2|/(2B)) is computed here
from the |B| and the field components in the file by Fourier derivatives, and h omega = 0.4
gives the smallest npoiper2 of symplectic Euler. RK4 multiplies an oscillation by
R(i y) = sum (i y)**k/k! up to k = 4 with y = h omega, so that half of the energy that is put back
over the trace time T is omega T | |R|**2 - 1 |/(2 y) = omega T y**5/144 for small y. With the bound
0.0231 y**4 + 0.0334 y**6 of the bounce frequency its mean over the markers stays below step_error.
The error of RK45 grows linearly in T: relerr omega T <= log(1 + step_error)/12.7.

The midpoint rule needs the fewest steps at which the mean relative error of the bounce frequencies
of the markers, each at 11 values of the radial coordinate, is at most step_error, by default 1/(4 sqrt(n)) for n markers. A step
maps an unstable extremum z' = +-omega z to z (1 +- x/2)/(1 -+ x/2) with x = h omega, so the relative
error is ln((1 + x/2)/(1 - x/2))/x - 1 <= x**2/9 for x <= 1. A marker with x > 1 counts as 1.
"""

import math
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
integ_coords = 2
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


def run(
    simple_x,
    chartmap,
    steps,
    integmode=3,
    time=1e-6,
    relerr=1e-13,
    extra="",
    start=None,
):
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        (work / "chartmap.nc").symlink_to(chartmap)
        (work / "simple.in").write_text(
            CONFIG.format(steps=steps, integmode=integmode, time=time, relerr=relerr, extra=extra)
        )
        if start is not None:
            np.savetxt(work / "start.dat", start)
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


def rates_at(chartmap, radii):
    """sqrt(|d2B/dl2|/(2B)) at each poloidal angle and at the given s."""
    with Dataset(chartmap) as d:
        rho, s = np.array(d["rho"][:]), np.array(d["s"][:])
        bmod = np.array(d["Bmod"][:])[0]
        b_theta, b_phi = np.array(d["B_theta"][:]), np.array(d["B_phi"][:])
        iota = -np.gradient(np.array(d["A_phi"][:]), s, edge_order=2) / d.torflux
    iota = np.interp(rho**2, s, iota)
    m = 1j * np.fft.fftfreq(bmod.shape[0], 1 / bmod.shape[0])[:, None]
    assert abs(bmod[0] - bmod[-1]).max() > 0, "the end point of theta must not be doubled"
    d1 = iota * np.fft.ifft(m * np.fft.fft(bmod, axis=0), axis=0).real
    # d/dl = B/(B_phi + iota B_theta) (d/dphi + iota d/dtheta)
    b_l = bmod * d1 / (b_phi + iota * b_theta)
    d2 = iota * np.fft.ifft(m * np.fft.fft(b_l, axis=0), axis=0).real
    b_ll = bmod * d2 / (b_phi + iota * b_theta)
    rate = np.sqrt(abs(b_ll) / (2 * bmod))
    return np.array([np.interp(np.sqrt(radii), rho, line) for line in rate])


def largest_rate(chartmap):
    return rates_at(chartmap, np.linspace(0.01, 0.99, 99)).max()


def named_steps(result):
    named = re.search(r"guiding-centre losses are wrong .*steps_per_turn >= (\d+)", result.stdout)
    assert result.returncode != 0 and named, result.stdout[-3000:]
    return int(named.group(1))


def automatic(result):
    named = re.search(r"Automatic step: steps_per_turn = (\d+)", result.stdout)
    assert result.returncode == 0 and named, result.stdout[-3000:]
    return int(named.group(1))


def check_automatic_steps(simple_x, chartmap):
    pitch = 0.3
    # The radial coordinate of the chartmap is sqrt(s).
    rates = rates_at(chartmap, np.linspace(0.01, 0.99, 11) ** 2)
    turn = 2 * np.pi * major_radius(chartmap)

    def markers_at_all_angles(extra="", markers=len(rates)):
        # A marker with the pitch at each poloidal angle of the file.
        theta = 2 * np.pi * np.arange(markers) / len(rates)
        start = np.tile([0.25, 0.0, 0.0, 1.0, pitch], (markers, 1))
        start[:, 1] = theta
        extra += f"\nstartmode = 2\nntestpart = {markers}"
        result = run(simple_x, chartmap, 0, extra=extra, start=start)
        return result

    def needed(extra):
        named = re.search(r"field needs steps_per_turn >= +(\d+)", markers_at_all_angles(extra).stdout)
        return int(named.group(1))

    def mean_error(steps, exact=False):
        x = np.sqrt(1 - pitch**2) * rates * turn / steps
        near = np.minimum(x, 1)
        error = np.log((1 + near / 2) / (1 - near / 2)) / near - 1 if exact else x**2 / 9
        return np.where(x <= 1, error, 1).mean()

    # At the smallest error x is small everywhere, at the largest some markers count as 1.
    for error in (1e-5, 1e-4, 3e-2):
        steps = needed(f"step_error = {error}")
        # 3 % is the error of the rates.
        assert mean_error(1.03 * steps + 1) <= error <= mean_error(0.97 * steps - 1), (
            error,
            steps,
        )
        assert mean_error(1.03 * steps, exact=True) < error, steps
    assert rates.max() * turn * np.sqrt(1 - pitch**2) > needed("step_error = 3e-2")
    # A passing marker moves by at most 1/5 of a radian around the torus.
    assert automatic(markers_at_all_angles()) == 32
    # The default error is half the largest statistical error of n markers.
    named = [
        re.search(
            r"field needs steps_per_turn >= +(\d+)",
            run(simple_x, chartmap, 0, extra=f"ntestpart = 40000\nstep_error = {e}").stdout,
        ).group(1)
        for e in (0, 0.25 / 200, 0.25 / 100)
    ]
    assert named[0] == named[1] != named[2], named
    # Orbit output and classification follow single steps.
    orbits = markers_at_all_angles("output_orbits_macrostep = .True.")
    assert automatic(orbits) == 256
    rejected = run(simple_x, chartmap, 0, extra="step_error = -1")
    assert rejected.returncode != 0 and "step_error" in rejected.stdout, rejected.stdout


def check_explicit_steps(simple_x, chartmap):
    pitch = 0.3
    rates = np.sqrt(1 - pitch**2) * rates_at(chartmap, np.linspace(0.01, 0.99, 11) ** 2)
    turn = 2 * np.pi * major_radius(chartmap)
    start = np.tile([0.25, 0.0, 0.0, 1.0, pitch], (len(rates), 1))
    start[:, 1] = 2 * np.pi * np.arange(len(rates)) / len(rates)

    def mean_error(steps, time):
        y = np.maximum(rates * turn / steps, 1e-6)
        growth = sum((1j * y) ** k / math.factorial(k) for k in range(5))
        back = rates * ALPHA_SPEED * time * abs(abs(growth) ** 2 - 1) / (2 * y)
        error = 0.0231 * y**4 + 0.0334 * y**6 + back
        return np.where(y <= 1, np.minimum(error, 1), 1).mean()

    # SIMPLE stops at one step before the trace, so the times can be long.
    for time, error in ((1e-3, 3e-2), (10.0, 3e-2), (10.0, 1e-3)):
        extra = f"startmode = 2\nntestpart = {len(start)}\nstep_error = {error}"
        steps = named_steps(run(simple_x, chartmap, 1, 23, time, extra=extra, start=start))
        assert mean_error(1.03 * steps + 1, time) <= error <= mean_error(0.97 * steps - 1, time), (
            time,
            error,
            steps,
        )


def check_stopped_pilot(simple_x, wout):
    """A pilot that stops early at a strict limit reports the error at the end of the run,
    as the whole pilot at a loose limit measures it."""

    def energy_change(step_error):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            (work / "wout.nc").symlink_to(wout)
            (work / "simple.in").write_text(
                "&config\nfield_input = 'wout.nc'\ninteg_coords = 2\nintegmode = 23\n"
                "ntestpart = 64\nsbeg = 0.6d0\ntrace_time = 1d-3\ncheck_losses = .False.\n"
                f"deterministic = .True.\nstep_error = {step_error}\n/\n"
            )
            out = subprocess.run(
                [simple_x, "simple.in"], cwd=work, text=True, timeout=120, capture_output=True
            ).stdout
        pilots = re.findall(r"steps_per_turn = (\d+), mean at the end of the run: +(\S+)", out)
        assert pilots and pilots[0][0] == "16", out[-3000:]
        return float(pilots[0][1])

    stopped, whole = energy_change(3e-4), energy_change(3e-3)
    assert whole / 3 < stopped < 3 * whole, (stopped, whole)


def main():
    simple_x, chartmap, wout = (str(Path(a).resolve()) for a in sys.argv[1:4])
    check_stopped_pilot(simple_x, wout)
    expected = 2 * np.pi * major_radius(chartmap) / 0.4 * largest_rate(chartmap)
    coarse = run(simple_x, chartmap, 1, integmode=1)
    steps = named_steps(coarse)
    assert abs(steps - expected) <= 1 + 0.03 * expected, (steps, expected)

    check_automatic_steps(simple_x, chartmap)

    fine = run(simple_x, chartmap, steps)
    assert fine.returncode == 0, fine.stdout[-3000:]
    # Symplectic Euler passes its limit with a warning that names 0.4/0.06 times the steps.
    assert "symplectic Euler" not in fine.stdout, fine.stdout[-3000:]
    for euler in (1, 2):
        warned = run(simple_x, chartmap, steps, integmode=euler)
        named = re.search(r"symplectic Euler .*steps_per_turn >= (\d+)", warned.stdout)
        assert warned.returncode == 0 and named, warned.stdout[-3000:]
        enough = int(named.group(1))
        assert abs(enough * 0.06 / 0.4 - expected) <= 1 + 0.03 * expected, enough
        quiet = run(simple_x, chartmap, enough, integmode=euler)
        assert quiet.returncode == 0, quiet.stdout[-3000:]
        assert "symplectic Euler" not in quiet.stdout, quiet.stdout[-3000:]

    check_explicit_steps(simple_x, chartmap)
    phase = 0.4 * expected * ALPHA_SPEED * 10.0 / (2 * np.pi * major_radius(chartmap))
    # RK45 controls its own step and needs a tolerance that falls with the trace time.
    loose = run(simple_x, chartmap, 1, integmode=0, time=10.0, relerr=1e-3)
    named = re.search(r"losses are wrong .*relerr <= +(\S+)", loose.stdout)
    assert loose.returncode != 0 and named, loose.stdout[-3000:]
    # Two markers have the default step_error 1/(4 sqrt(2)).
    largest = np.log(1 + 0.25 / np.sqrt(2)) / (1.75 * (2 + np.hypot(1, 2 + np.pi)))
    assert abs(float(named.group(1)) * phase / largest - 1) < 0.1, (named.group(1), phase)
    tolerance = 0.95 * min(largest, 1e-6 * phase * 1e-7) / (phase * 1e-7)
    adaptive = run(simple_x, chartmap, 1, integmode=0, relerr=tolerance)
    assert "losses are wrong" not in adaptive.stdout, adaptive.stdout[-3000:]
    assert adaptive.returncode == 0, adaptive.stdout[-3000:]


if __name__ == "__main__":
    main()
