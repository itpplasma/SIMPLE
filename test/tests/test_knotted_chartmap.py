#!/usr/bin/env python3
"""Boozer chartmap of a knotted stellarator, written analytically at test time.

usage: test_knotted_chartmap.py SIMPLE_X

The magnetic axis is the (2,3) torus knot (trefoil) with nfp = 3 field
periods: over one field period it turns by axis_winding*2pi/nfp about z with
axis_winding = 2, as in a GVEC G-frame equilibrium of a knotted stellarator.
A cylindrical half-plane cuts this plasma twice, so no VMEC chart exists. The
field is the analytic large-aspect-ratio field of generate_test_boozer_chartmap.
"""
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from gvec_to_boozer_chartmap import count_axis_winding  # noqa: E402

NFP, WINDING = 3, 2
R0, R1, A = 1000.0, 400.0, 100.0  # knot radii and tube radius, cm
B0, IOTA = 2.0e4, 0.5             # G
N_RHO, N_THETA, N_ZETA = 17, 33, 33
RHO_MIN = 1.0e-3
# Mean axis speed |dc/dzeta| sets the effective major radius of the field.
R_EFF = np.hypot(WINDING * R0, NFP * R1)
EPS = A / R_EFF
TORFLUX = 0.5 * B0 * A * A
# Speed of a 3.5 MeV alpha, cm/s
V_ALPHA = np.sqrt(2.0 * 3.5e6 * 1.602176634e-12 / 6.6446573e-24)


def knot_axis(zeta):
    """Axis point and orthonormal cross-section frame (u1, u2) at zeta."""
    phi = WINDING * zeta
    rax = R0 + R1 * np.cos(NFP * zeta)
    zax = R1 * np.sin(NFP * zeta)
    axis = np.stack([rax * np.cos(phi), rax * np.sin(phi), zax])
    e_r = np.stack([np.cos(phi), np.sin(phi), np.zeros_like(phi)])
    e_phi = np.stack([-np.sin(phi), np.cos(phi), np.zeros_like(phi)])
    tangent = (-NFP * R1 * np.sin(NFP * zeta) * e_r + WINDING * rax * e_phi
               + NFP * R1 * np.cos(NFP * zeta) * np.array([0.0, 0.0, 1.0])[
                   :, None] * np.ones_like(zeta))
    tangent /= np.linalg.norm(tangent, axis=0)
    u1 = e_r - np.sum(e_r * tangent, axis=0) * tangent
    u1 /= np.linalg.norm(u1, axis=0)
    u2 = np.cross(tangent, u1, axis=0)
    return axis, u1, u2


def knot_position(rho, theta, zeta):
    """Cartesian position (3, n) in cm of chart points (rho, theta, zeta)."""
    axis, u1, u2 = knot_axis(np.asarray(zeta, dtype=float))
    return axis + A * rho * (np.cos(theta) * u1 + np.sin(theta) * u2)


def write_knot_chartmap(path):
    rho = np.linspace(RHO_MIN, 1.0, N_RHO)
    s = np.linspace(RHO_MIN ** 2, 1.0, N_RHO)
    theta = 2.0 * np.pi * np.arange(N_THETA) / N_THETA
    zeta = 2.0 * np.pi / NFP * np.arange(N_ZETA) / N_ZETA
    r3, t3, z3 = np.meshgrid(rho, theta, zeta, indexing="ij")
    xyz = knot_position(r3.ravel(), t3.ravel(), z3.ravel()).reshape(
        3, N_RHO, N_THETA, N_ZETA)
    bmod = B0 / (1.0 + r3 * EPS * np.cos(t3))
    with Dataset(path, "w") as ds:
        for name, n in (("rho", N_RHO), ("s", N_RHO), ("theta", N_THETA),
                        ("zeta", N_ZETA)):
            ds.createDimension(name, n)
        for name, values in (("rho", rho), ("s", s), ("theta", theta),
                             ("zeta", zeta)):
            ds.createVariable(name, "f8", (name,))[:] = values
        # Python writers store (zeta, theta, rho), the reverse of the logical order
        for name, values in zip("xyz", xyz):
            v = ds.createVariable(name, "f8", ("zeta", "theta", "rho"))
            v[:] = np.transpose(values, (2, 1, 0))
            v.units = "cm"
        v = ds.createVariable("A_phi", "f8", ("s",))
        v[:] = -TORFLUX * IOTA * s
        v.radial_abscissa = "s"
        ds.createVariable("B_theta", "f8", ("rho",))[:] = B0 * EPS * IOTA
        ds.createVariable("B_phi", "f8", ("rho",))[:] = B0 * R_EFF
        v = ds.createVariable("Bmod", "f8", ("zeta", "theta", "rho"))
        v[:] = np.transpose(bmod, (2, 1, 0))
        ds.createVariable("num_field_periods", "i4")[...] = NFP
        ds.createVariable("axis_winding", "i4")[...] = WINDING
        ds.rho_convention = "rho_tor"
        ds.zeta_convention = "boozer"
        ds.rho_lcfs = 1.0
        ds.boozer_field = np.int32(1)
        ds.torflux = TORFLUX


def axis_winding_counts():
    n = 40
    for nfp in (1, 3, 5):
        zeta = np.linspace(0.0, 2.0 * np.pi / nfp, n, endpoint=False)
        for winding in (1, 2, -2, 3):
            radius = 10.0 + 2.0 * np.cos(nfp * zeta)
            phi = winding * zeta + 0.3 * np.sin(nfp * zeta)
            got = count_axis_winding(radius * np.cos(phi),
                                     radius * np.sin(phi), nfp)
            assert got == winding, (nfp, winding, got)
    zeta = np.linspace(0.0, 2.0 * np.pi / NFP, n, endpoint=False)
    axis, _, _ = knot_axis(zeta)
    assert count_axis_winding(axis[0], axis[1], NFP) == WINDING
    zeta = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    try:
        count_axis_winding(5.0 + np.cos(zeta), np.sin(zeta), 1)
    except ValueError as err:
        assert "does not wind" in str(err)
    else:
        raise AssertionError("an axis not around z was accepted")


def run_simple(simple_x, workdir, chartmap, trace_time, ntimstep):
    (workdir / "simple.in").write_text(f"""&config
field_input = '{chartmap}'
coord_input = '{chartmap}'
integ_coords = 2
integmode = 3
npoiper2 = 256
trace_time = {trace_time}
ntimstep = {ntimstep}
sbeg = 0.3d0
ntestpart = 16
contr_pp = -1d10
facE_al = 1d0
deterministic = .true.
ran_seed = 12345
output_orbits_macrostep = .true.
/
""")
    proc = subprocess.run([simple_x, "simple.in"], cwd=workdir,
                          capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout[-3000:] + proc.stderr[-1500:]


def knotted_orbits(simple_x):
    trace_time, nstep = 4.0e-5, 4000
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        chartmap = tmp / "knot.nc"
        write_knot_chartmap(chartmap)
        runs = []
        for name in ("a", "b"):
            work = tmp / name
            work.mkdir()
            run_simple(simple_x, work, chartmap, trace_time, nstep)
            runs.append(work)
        code = np.loadtxt(runs[0] / "orbit_exit_code.dat")[:, 1].astype(int)
        # 0 confined, 1 lost through the boundary; contr_pp traces all passing
        assert set(code) <= {0, 1}, sorted(set(code))
        assert (runs[0] / "times_lost.dat").read_bytes() == \
            (runs[1] / "times_lost.dat").read_bytes(), "fixed-seed runs differ"
        with Dataset(runs[0] / "orbits.nc") as ds:
            assert ds.radial_coordinate == "rho"
            assert ds["R"].units == "cm"
            rho, theta, zeta, r, z, phi = (
                np.ma.filled(ds[k][...], np.nan)
                for k in ("s", "theta", "phi", "R", "Z", "phi_cyl"))
    # (timestep, particle); markers lost early leave fill values behind
    ok = np.isfinite(r)
    assert ok.sum() > 5000, ok.sum()
    periods = np.ptp(np.where(ok, zeta, np.nan)[:, np.any(ok, axis=0)],
                     axis=0) * NFP / (2.0 * np.pi)
    assert np.nanmax(periods) > 6.0, "orbits cross too few field periods"

    simple = np.stack([r * np.cos(phi), r * np.sin(phi), z])[:, ok]
    exact = knot_position(rho[ok], theta[ok], zeta[ok])
    error = np.max(np.linalg.norm(simple - exact, axis=0))
    step = np.linalg.norm(np.diff(np.stack(
        [r * np.cos(phi), r * np.sin(phi), z]), axis=1), axis=0)
    step = step[np.isfinite(step)]
    # The analytic field ties the zeta speed to R_EFF, while |dc/dzeta| of the
    # knot varies between 0.73 and 1.31 R_EFF: a guiding centre moves at most
    # about 1.3 v dt per macrostep. A wrong axis winding jumps by metres at
    # every period seam.
    bound = 2.0 * V_ALPHA * trace_time / nstep
    print(f"knotted chartmap: {ok.sum()} orbit points over up to "
          f"{np.nanmax(periods):.0f} field periods, largest distance to the "
          f"analytic knot {error:.3f} cm (tube radius {A:.0f} cm), largest "
          f"macrostep {step.max():.2f} cm (bound {bound:.2f} cm)")
    assert error < 1.0e-2 * A, "orbit off the analytic knot geometry"
    assert step.max() <= bound, "Cartesian orbit jumps at a period seam"


def main():
    simple_x = sys.argv[1]
    axis_winding_counts()
    knotted_orbits(simple_x)
    print("knotted chartmap PASS")


if __name__ == "__main__":
    main()
