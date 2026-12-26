"""VMEC fields for the codes on cylindrical grids, ASCOT5 and BEAMS3D.

The harmonics are splined in the radius and extended beyond the edge, so that the splines of
the codes see a smooth field there. ASCOT5 gets it on its grid (B_STS). BEAMS3D reads the VMEC
file itself. Both stop the markers on the last closed surface.
"""

import os
import re
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np
from compare_codes import CHARGE, ENERGY, MASS, SPEED
from netCDF4 import Dataset
from scipy.interpolate import (
    CloughTocher2DInterpolator,
    CubicSpline,
    NearestNDInterpolator,
)

RHO = np.linspace(0, 1.25, 101)  # sqrt(s)
ANGLES, R_POINTS, PHI_POINTS = 160, 120, 72


def splined(harmonics, poloidal, s):
    """Harmonics at RHO, with the regular power of rho on the axis and linear beyond rho = 1."""
    result = np.empty((len(RHO), len(poloidal)))
    inside, start = np.minimum(RHO, 1), RHO**2 < s[1]
    for k, m in enumerate(poloidal):
        power = min(int(m), 5)
        known = s > 0 if power else s >= 0
        x, y = s[known], harmonics[known, k] / s[known] ** (power / 2)
        spline = CubicSpline(x, y)
        result[:, k] = spline(inside**2) * inside**power
        axis = np.polyfit(x[:3], y[:3], 1)
        result[start, k] = np.polyval(axis, RHO[start] ** 2) * RHO[start] ** power
        slope = (spline(1.0) - spline(0.998) * 0.999**power) / 0.001
        result[RHO > 1, k] += slope * (RHO[RHO > 1] - 1)
    return result


class VmecField:
    def __init__(self, wout):
        with Dataset(wout) as data:
            self.nfp, surfaces = int(data["nfp"][...]), int(data["ns"][...])
            full = np.linspace(0, 1, surfaces)
            half = 0.5 * (full[1:] + full[:-1])
            self.xm, self.xn = data["xm"][:].data, data["xn"][:].data
            self.xm_nyq, self.xn_nyq = data["xm_nyq"][:].data, data["xn_nyq"][:].data
            self.r, self.z = (
                splined(data[name][:].data, self.xm, full) for name in ("rmnc", "zmns")
            )
            self.b_u, self.b_v, self.b = (
                splined(data[name][1:].data, self.xm_nyq, half)
                for name in ("bsupumnc", "bsupvmnc", "bmnc")
            )

    def at(self, i, theta, phi):
        """R, Z, B_R, B_phi, B_Z and |B| at rho = RHO[i]."""
        phase = np.multiply.outer(theta, self.xm) - np.multiply.outer(phi, self.xn)
        cosine, sine = np.cos(phase), np.sin(phase)
        phase = np.multiply.outer(theta, self.xm_nyq) - np.multiply.outer(
            phi, self.xn_nyq
        )
        nyquist = np.cos(phase)
        r, z = (self.r[i] * cosine).sum(-1), (self.z[i] * sine).sum(-1)
        b_u, b_v = (self.b_u[i] * nyquist).sum(-1), (self.b_v[i] * nyquist).sum(-1)
        dr_u = -(self.r[i] * self.xm * sine).sum(-1)
        dr_v = (self.r[i] * self.xn * sine).sum(-1)
        dz_u = (self.z[i] * self.xm * cosine).sum(-1)
        dz_v = -(self.z[i] * self.xn * cosine).sum(-1)
        b_r, b_z = b_u * dr_u + b_v * dr_v, b_u * dz_u + b_v * dz_v
        return np.array([r, z, b_r, b_v * r, b_z, (self.b[i] * nyquist).sum(-1)])

    def plane(self, phi):
        i, theta = np.meshgrid(
            np.arange(len(RHO)), np.arange(ANGLES) * 2 * np.pi / ANGLES, indexing="ij"
        )
        return self.at(i, theta, np.full(theta.shape, phi))

    def births(self, vmec):
        """R, Z and |B| at the VMEC coordinates (s, theta, phi)."""
        result = np.empty((len(vmec), 3))
        for k, (s, theta, phi) in enumerate(vmec):
            i = np.searchsorted(RHO, np.sqrt(s)) + np.arange(-3, 3)
            values = self.at(i, np.full(6, theta), np.full(6, phi))[[0, 1, 5]]
            result[k] = CubicSpline(RHO[i], values, axis=1)(np.sqrt(s))
        return result.T

    def grid(self):
        """Cylindrical grid of one field period around the plasma with B and s."""
        planes = [self.plane(p) for p in self.angles()]
        near = np.array([plane[:2, : np.searchsorted(RHO, 1.05)] for plane in planes])
        (r_min, z_min), (r_max, z_max) = near.min((0, 2, 3)), near.max((0, 2, 3))
        z_points = max(60, round(R_POINTS * (z_max - z_min) / (r_max - r_min)))
        r, z = np.linspace(r_min, r_max, R_POINTS), np.linspace(z_min, z_max, z_points)
        target = np.stack(np.meshgrid(r, z, indexing="ij"), -1)
        result = []
        for plane in planes:
            s = np.broadcast_to(RHO[:, None] ** 2, plane[0].shape)
            table = np.stack([*plane[:2], *plane[2:5], s], -1)
            table = np.concatenate([table[0, :1], table[1:].reshape(-1, 6)])
            values = CloughTocher2DInterpolator(table[:, :2], table[:, 2:])(target)
            far = np.isnan(values[..., 0])
            values[far] = NearestNDInterpolator(table[:, :2], table[:, 2:])(target[far])
            result.append(values)
        axis = np.array([plane[:2, 0, 0] for plane in planes])
        return r, z, np.stack(result, 1), axis

    def angles(self):
        return np.arange(PHI_POINTS) * 2 * np.pi / self.nfp / PHI_POINTS


def ascot5_input(name, wout, births):
    import unyt
    from a5py import Ascot
    from a5py.ascot5io.marker import Marker

    field = VmecField(wout)
    r, z, values, axis = field.grid()
    data = Ascot(name, create=True).data
    period = 360 / field.nfp
    data.create_input(
        "B_STS",
        b_rmin=r[0],
        b_rmax=r[-1],
        b_nr=len(r),
        b_zmin=z[0],
        b_zmax=z[-1],
        b_nz=len(z),
        b_phimin=0.0,
        b_phimax=period,
        b_nphi=PHI_POINTS,
        psi0=-1e-4,  # below the smallest value of the spline on the axis
        psi1=1.0,
        br=values[..., 0],
        bphi=values[..., 1],
        bz=values[..., 2],
        psi=values[..., 3],
        axis_phimin=0.0,
        axis_phimax=period,
        axis_nphi=PHI_POINTS,
        axisr=axis[:, 0],
        axisz=axis[:, 1],
        activate=True,
    )
    r, z, _ = field.births(births["vmec"])
    markers = Marker.generate("gc", n=len(r), species="alpha")
    markers["r"][:], markers["z"][:] = r * unyt.m, z * unyt.m
    markers["phi"][:] = np.rad2deg(births["vmec"][:, 2]) * unyt.deg
    markers["energy"][:] = 3.5e6 * unyt.eV
    markers["pitch"][:] = births["pitch"]
    markers["zeta"][:], markers["weight"][:] = 0, 1
    data.create_input("gc", **markers, activate=True)
    data.create_input("E_TC", exyz=np.zeros(3), activate=True)
    for name in (
        "plasma flat",
        "N0_1D",
        "Boozer",
        "MHD_STAT",
        "asigma_loc",
        "wall rectangular",
    ):
        data.create_input(name, activate=True)


def run_ascot5(args, wout, births):
    """Cash-Karp steps of ASCOT5. Its log gives the time of the marker simulation."""
    from a5py import Ascot
    from a5py.ascot5io.options import Opt

    with tempfile.TemporaryDirectory() as work:
        name = f"{work}/ascot.h5"
        begin = time.perf_counter()
        ascot5_input(name, wout, births)
        setup = time.perf_counter() - begin
        for tolerance in args.tolerance or (1e-6, 1e-8):
            options = Opt.get_default()
            options.update(
                SIM_MODE=2,
                ENABLE_ADAPTIVE=1,
                ADAPTIVE_TOL_ORBIT=tolerance,
                ADAPTIVE_MAX_DRHO=1.0,
                ADAPTIVE_MAX_DPHI=360.0,
                FIXEDSTEP_USE_USERDEFINED=1,
                FIXEDSTEP_USERDEFINED=1e-8,  # first step
                ENDCOND_SIMTIMELIM=1,
                ENDCOND_LIM_SIMTIME=10 * args.time,
                ENDCOND_MAX_MILEAGE=args.time,
                ENDCOND_RHOLIM=1,
                ENDCOND_MIN_RHO=0.0,
                ENDCOND_MAX_RHO=1.0,
                ENABLE_ORBIT_FOLLOWING=1,
            )
            Ascot(name).data.create_input("opt", **options, activate=True)
            log = subprocess.run(
                [args.executable, f"--in={name[:-3]}"],
                cwd=work,
                env=dict(os.environ, OMP_NUM_THREADS=str(args.cores)),
                capture_output=True,
                text=True,
                check=True,
            ).stdout
            tracing = float(re.findall(r"Simulation finished in ([0-9.]+) s", log)[-1])
            result = Ascot(name).data.active
            end = np.array(result.getstate("mileage", state="end"))
            aborted = np.ravel(result._endstate.get("errormsg")) != 0
            lost = np.where(end < 0.9999 * args.time, end, np.inf)
            lost[aborted] = np.nan
            yield f"tolerance {tolerance:g}", setup, tracing, lost


def run_beams3d(args, wout, births):
    """LSODE steps of BEAMS3D. Its tracing time is that of the run minus that of a run of 1 ns."""
    import h5py

    field = VmecField(wout)
    r, z, b = field.births(births["vmec"])
    grid_r, grid_z, _, _ = field.grid()
    pitch, count = births["pitch"], len(r)

    def values(name, numbers):
        rows = [
            " ".join(f"{x:.15E}" for x in numbers[i : i + 4])
            for i in range(0, count, 4)
        ]
        return f"  {name} = " + "\n    ".join(rows) + "\n"

    def trace(end, tolerance):
        with tempfile.TemporaryDirectory() as work:
            work = Path(work)
            (work / "wout_race.nc").symlink_to(wout)
            (work / "input.race").write_text(
                "&BEAMS3D_INPUT\n"
                f"  NR = {len(grid_r)}\n  NZ = {len(grid_z)}\n  NPHI = {PHI_POINTS}\n"
                f"  RMIN = {grid_r[0]}\n  RMAX = {grid_r[-1]}\n"
                f"  ZMIN = {grid_z[0]}\n  ZMAX = {grid_z[-1]}\n"
                f"  PHIMIN = 0\n  PHIMAX = {2 * np.pi / field.nfp:.15f}\n"
                f"  INT_TYPE = 'LSODE'\n  FOLLOW_TOL = {tolerance}\n  NPOINC = 10\n"
                + values("R_START_IN", r)
                + values("Z_START_IN", z)
                + values("PHI_START_IN", births["vmec"][:, 2] % (2 * np.pi))
                + values("VLL_START_IN", pitch * SPEED)
                + values("MU_START_IN", ENERGY * (1 - pitch**2) / b)
                + f"  CHARGE_IN = {count}*{CHARGE}\n  MASS_IN = {count}*{MASS}\n"
                f"  ZATOM_IN = {count}*2.0\n  T_END_IN = {count}*{end}\n/\n"
            )
            command = [*args.mpirun.split(), "-n", str(args.cores), args.executable]
            begin = time.perf_counter()
            done = subprocess.run(
                [*command, "-vmec", "race", "-plasma"],
                cwd=work,
                capture_output=True,
                text=True,
            )
            wall = time.perf_counter() - begin
            if not (work / "beams3d_race.h5").exists():
                raise RuntimeError(done.stdout[-2000:] + done.stderr[-2000:])
            with h5py.File(work / "beams3d_race.h5") as data:
                return (
                    wall,
                    np.ravel(data["end_state"][()]),
                    np.ravel(data["t_end"][()]),
                )

    for tolerance in args.tolerance or (1e-6, 1e-8):
        setup, _, _ = trace(1e-9, tolerance)
        wall, state, end = trace(args.time, tolerance)
        yield (
            f"tolerance {tolerance:g}",
            setup,
            wall - setup,
            np.where(state == 2, end, np.inf),
        )
