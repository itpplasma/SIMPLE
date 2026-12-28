#!/usr/bin/env python3
"""Tracing time and lost alphas of SIMPLE and other codes, with the same births for all.

    python compare_codes.py prepare DIR
    python compare_codes.py run simple DIR --time 1e-2 --markers 1024 --cores 16 > simple.log
    python compare_codes.py summary simple.log firm3d.log ...

Codes: simple, firm3d, essos, ascot5, beams3d, each in its own Python environment (README.md).
`prepare` needs ESSOS and booz_xform_jax. It fetches three public equilibria, checks their
SHA-256, scales them to the minor radius and field of a reactor, and draws the births on one
flux surface: s = 0.5, uniform in the Boozer angles and in the pitch.

3.5 MeV alphas, no collisions, lost at s = 1. The tracing time excludes the setup of the field
and the compilation. Every run prints one JSON line with the loss time of each marker.
"""

import argparse
import hashlib
import json
import multiprocessing
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

import numpy as np

CHARGE_E = 1.602176634e-19
MASS, CHARGE, ENERGY = 6.6446573357e-27, 2 * CHARGE_E, 3.5e6 * CHARGE_E
SPEED = float(np.sqrt(2 * ENERGY / MASS))
BIRTHS, RADIUS = 2048, 0.5
RAW = "https://raw.githubusercontent.com/"
DEVICES = {
    "QA": (
        "uwplasma/ESSOS/cb4e5480/examples/input_files/"
        "wout_LandremanPaul2021_QA_reactorScale_lowres.nc",
        "ba8dcfaf18d27c99dc9ca4b38116d71b697626d54408de41b47e126676e1e94f",
    ),
    "ARIES-CS": (
        "ejpaul/firm3d/f10088eeb31a/tests/test_files/wout_n3are_R7.75B5.7.nc",
        "78ca93ea25774b121a419db9c6d07c2c6821155613e5cbc4acb7c699047689f8",
    ),
    "W7-X": (
        "itpplasma/sfincs/02e5f68a8038/equilibria/wout_w7x_standardConfig.nc",
        "336a41939e88112785d4c07858ba2d42c38cf50d870bc2f44039ae58098507b8",
    ),
}
now = time.perf_counter


def prepare(directory):
    """Equilibria at reactor size and births in Boozer and VMEC angles."""
    from booz_xform_jax import Booz_xform
    from netCDF4 import Dataset

    directory.mkdir(parents=True, exist_ok=True)
    for device, (path, digest) in DEVICES.items():
        source = directory / f"original_{device}.nc"
        if not source.exists():
            urllib.request.urlretrieve(RAW + path, source)
        if hashlib.sha256(source.read_bytes()).hexdigest() != digest:
            sys.exit(f"{source} has another SHA-256 than expected")
    for device in DEVICES:
        wout = directory / f"wout_{device}.nc"
        scale(directory / f"original_{device}.nc", wout, directory / "original_QA.nc")
        transform = Booz_xform(verbose=0, mboz=32, nboz=32)
        transform.read_wout(str(wout), flux=False)
        with Dataset(wout) as data:
            surfaces = int(data["ns"][...])
            surface = round(RADIUS * (surfaces - 1) - 0.5)
            xm, xn = data["xm"][:], data["xn"][:]
            lambda_mn = data["lmns"][surface + 1]
        transform.compute_surfs = [surface]
        transform.run()
        s = (surface + 0.5) / (surfaces - 1)
        rng = np.random.default_rng(1)
        theta_b, zeta_b = rng.uniform(0, 2 * np.pi, (2, BIRTHS))
        pitch = rng.uniform(-1, 1, BIRTHS)
        phase = np.outer(theta_b, transform.xm_b) - np.outer(zeta_b, transform.xn_b)
        nu = np.sin(phase) @ np.asarray(transform.numns_b)[:, 0]
        phi = zeta_b - nu
        straight = theta_b - float(np.asarray(transform.iota)[surface]) * nu
        theta = straight.copy()
        for _ in range(50):
            phase = np.outer(theta, xm) - np.outer(phi, xn)
            theta -= (theta + np.sin(phase) @ lambda_mn - straight) / (
                1 + np.cos(phase) @ (xm * lambda_mn)
            )
        assert np.max(np.abs(theta + np.sin(phase) @ lambda_mn - straight)) < 1e-9
        np.savez(
            directory / f"births_{device}.npz",
            boozer=np.column_stack([np.full(BIRTHS, s), theta_b, zeta_b]),
            vmec=np.column_stack([np.full(BIRTHS, s), theta, phi]),
            pitch=pitch,
        )
        print(f"{device}: {BIRTHS} births at s = {s:.4f}")


def scale(source, target, like):
    """Copy a VMEC file with the minor radius and mean |B| of another one."""
    from netCDF4 import Dataset

    shutil.copy(source, target)
    powers = {  # exponents of length and field
        (
            1,
            0,
        ): "rmnc zmns raxis_cc zaxis_cs Rmajor_p Aminor_p rmax_surf rmin_surf zmax_surf",
        (3, 0): "volume_p gmnc vp",
        (2, 1): "phi phipf phips chi chipf",
        (0, 1): "bmnc b0 volavgB",
        (-1, 1): "bsupumnc bsupvmnc",
        (1, 1): "bsubumnc bsubvmnc bsubsmns buco bvco rbtor rbtor0",
        (0, 2): "presf pres",
        (3, 2): "wb wp",
    }
    with Dataset(like) as other, Dataset(target, "a") as data:
        length = float(other["Aminor_p"][...]) / float(data["Aminor_p"][...])
        field = float(other["volavgB"][...]) / float(data["volavgB"][...])
        if "chi" not in data.variables:  # older files lack the poloidal flux
            phi, iota = data["phi"][:], data["iotaf"][:]
            steps = 0.5 * (iota[1:] + iota[:-1]) * np.diff(phi)
            chi = data.createVariable("chi", "f8", ("radius",))
            chi[:] = np.concatenate([[0], np.cumsum(steps)])
            chipf = data.createVariable("chipf", "f8", ("radius",))
            chipf[:] = iota * data["phipf"][:]
        for (p, q), names in powers.items():
            for name in set(names.split()) & set(data.variables):
                data[name][...] = data[name][...] * length**p * field**q


def run_simple(args, wout, births):
    variants = {
        "midpoint, Boozer": "integ_coords = 'boozer'",
        "midpoint, flux": "integ_coords = 'flux'",
        "RK4, Boozer": "integ_coords = 'boozer'\nintegrator = 'rk4'",
        "midpoint, 1024 steps, Boozer": "integ_coords = 'boozer'\nsteps_per_turn = 1024",
    }
    for name, keys in variants.items():
        if args.gpu:
            keys += "\ngpu_mode = 'production'"
        with tempfile.TemporaryDirectory() as work:
            work = Path(work)
            (work / "wout.nc").symlink_to(wout)
            start = [births["vmec"], np.ones(args.markers), births["pitch"]]
            np.savetxt(work / "start.dat", np.column_stack(start), fmt="%.16e")
            (work / "simple.in").write_text(
                f"&config\nnetcdffile = 'wout.nc'\ntrace_time = {args.time}\n"
                f"ntestpart = {args.markers}\nstartmode = 2\ncontr_pp = -1d10\n"
                f"multharm = 5\ndeterministic = .true.\nallow_poor_equilibrium = .true.\n"
                f"poor_equilibrium_reason = 'comparison of codes'\n"
                # The other codes trace the field of the file with its radial current.
                f"check_losses = .false.\nremove_radial_current = .false.\n{keys}\n/\n"
            )
            begin = now()
            done = subprocess.run(
                [args.executable, "simple.in"],
                cwd=work,
                env=dict(os.environ, OMP_NUM_THREADS=str(args.cores)),
                capture_output=True,
                text=True,
            )
            wall = now() - begin
            if done.returncode:
                sys.exit(done.stdout[-1000:] + done.stderr[-1000:])
            # The choice of the step belongs to the tracing.
            tracing = sum(
                float(re.findall(name + r" completed +([0-9.]+) s", done.stdout)[-1])
                for name in ("Counter initialization", "Particle tracing")
            )
            chosen = re.search(r"Automatic step: steps_per_turn = (\d+)", done.stdout)
            print(re.search("SIMPLE version .*", done.stdout)[0], flush=True)
            end = np.loadtxt(work / "orbit_exit_code.dat")
        end = end[np.argsort(end[:, 0])]
        if chosen:
            name += f", automatic {chosen.group(1)} steps"
        lost = np.where(end[:, 1] == 1, end[:, 2], np.inf)
        yield name, wall - tracing, tracing, np.where(end[:, 1] > 1, np.nan, lost)


def run_firm3d(args, wout, births):
    from firm3d.field.boozermagneticfield import InterpolatedBoozerField

    begin = now()
    field = InterpolatedBoozerField.from_booz_xform(
        str(wout),
        mpol=32,
        ntor=32,
        degree=3,
        ns=48,
        ntheta=48,
        nzeta=48,
        no_K=not args.gpu,
    )
    setup = now() - begin
    points = np.ascontiguousarray(births["boozer"])
    parallel = births["pitch"] * SPEED
    particle = dict(tmax=args.time, mass=MASS, charge=CHARGE, Ekin=ENERGY)
    if args.gpu:
        from firm3d.catapult.field import CatapultBoozerField
        from firm3d.catapult.tracing import trace_particles_boozer_gpu

        for precision, tolerance in (
            ("single", 1e-6),
            ("double", 1e-6),
            ("double", 1e-9),
        ):
            table = CatapultBoozerField(field, 48, 48, 48, precision=precision)
            for _ in range(2):  # the first call compiles
                begin = now()
                _, hits = trace_particles_boozer_gpu(
                    table,
                    points,
                    parallel,
                    tol=tolerance,
                    forget_exact_path=True,
                    **particle,
                )
                tracing = now() - begin
            lost = np.array([hit[0][0] if len(hit) else np.inf for hit in hits])
            yield f"{precision}, tolerance {tolerance:g}", setup, tracing, lost
        return

    from firm3d.field.tracing import (
        MaxToroidalFluxStoppingCriterion,
        trace_particles_boozer,
    )

    def trace(chosen, tolerance):
        _, hits = trace_particles_boozer(
            field,
            points[chosen],
            parallel[chosen],
            tol=tolerance,
            mode="gc_noK",
            forget_exact_path=True,
            dt_save=1e-6,
            stopping_criteria=[MaxToroidalFluxStoppingCriterion(1.0)],
            **particle,
        )
        return [
            float(hit[0, 0]) if len(hit) and hit[0, 1] < 0 else np.inf for hit in hits
        ]

    globals()["_trace"] = trace
    for tolerance in args.tolerance or (1e-6, 1e-8, 1e-9):
        trace(np.arange(2), tolerance)
        lost = np.empty(args.markers)
        begin = now()
        with multiprocessing.get_context("fork").Pool(args.cores) as pool:
            pairs = [
                (np.arange(i, min(i + 2, args.markers)), tolerance)
                for i in range(0, args.markers, 2)
            ]
            for chosen, times in pool.imap_unordered(_firm3d_pair, pairs):
                lost[chosen] = times
        yield f"tolerance {tolerance:g}", setup, now() - begin, lost


def _firm3d_pair(pair):
    return pair[0], globals()["_trace"](*pair)


def run_essos(args, wout, births):
    import jax

    jax.config.update("jax_enable_x64", True)
    from booz_xform_jax import Booz_xform
    from essos.boozer import BoozerField, trace_boozer
    from netCDF4 import Dataset

    begin = now()
    transform = Booz_xform(verbose=0, mboz=32, nboz=32)
    transform.read_wout(str(wout), flux=False)
    with Dataset(wout) as data:
        field = BoozerField.from_booz_xform(
            transform,
            dpsi_ds=float(data["phi"][-1]) / (2 * np.pi),
            signgs=int(data["signgs"][...]),
        )
    setup = now() - begin
    radius = abs(float(field.profiles(0.0)[0][1] / field.modB(0.0, 0.0, 0.0)))
    step = 0.5 * radius / (field.nfp * SPEED)
    for name, options in {
        "adaptive, tolerance 1e-6": dict(
            method="adaptive", tolerance=1e-6, timestep=step
        ),
        "Dormand-Prince 8": dict(timestep=step),
        "Dormand-Prince 8, step/4": dict(timestep=step / 4),
    }.items():
        for _ in range(2):  # the first call compiles
            begin = now()
            result = trace_boozer(
                field,
                *births["boozer"].T,
                births["pitch"],
                speed=SPEED,
                mass=MASS,
                charge=CHARGE,
                tmax=args.time,
                n_save=200,
                progress=False,
                **options,
            )
            lost = np.where(result.lost, result.loss_times, np.inf)
            tracing = now() - begin
        lost[np.asarray(result.failed)] = np.nan
        yield name, setup, tracing, lost


def run_ascot5(args, wout, births):
    import cylindrical_field

    yield from cylindrical_field.run_ascot5(args, wout, births)


def run_beams3d(args, wout, births):
    import cylindrical_field

    yield from cylindrical_field.run_beams3d(args, wout, births)


CODES = {
    "simple": run_simple,
    "firm3d": run_firm3d,
    "essos": run_essos,
    "ascot5": run_ascot5,
    "beams3d": run_beams3d,
}


def run(args):
    if args.code == "essos" and not args.gpu:
        os.environ["JAX_PLATFORMS"] = "cpu"
        os.environ["XLA_FLAGS"] = f"--xla_force_host_platform_device_count={args.cores}"
    for device in args.devices:
        stored = np.load(args.directory / f"births_{device}.npz")
        chosen = np.arange(args.markers) % BIRTHS
        births = {name: stored[name][chosen] for name in stored.files}
        wout = (args.directory / f"wout_{device}.nc").resolve()
        for name, setup, tracing, lost in CODES[args.code](args, wout, births):
            record = {
                "code": args.code,
                "hardware": "GPU" if args.gpu else f"{args.cores} cores",
                "device": device,
                "time": args.time,
                "variant": name,
                "setup": round(setup, 2),
                "tracing": round(tracing, 3),
                "lost": [None if np.isinf(t) else float(t) for t in lost],
            }
            print(json.dumps(record), flush=True)


def summary(args):
    """One Markdown table for each time and hardware with a column for each device: tracing
    time, the same relative to the midpoint rule of SIMPLE in Boozer coordinates, and losses.

    The same births are lost in most codes, so the test of McNemar compares the losses. Let p
    births be lost only in this run and m only in SIMPLE with 1024 steps. Without a systematic
    difference (p - m) / sqrt(p + m) has the standard deviation 1. `!` marks more than 3.
    """
    records = {}
    for name in args.logs:
        for line in open(name):
            if line.startswith('{"code"'):
                r = json.loads(line)
                variant = re.sub(r", automatic \d+ steps", "", r["variant"])
                label = f"{r['code']}, {variant}"
                table = records.setdefault((r["time"], r["hardware"]), {})
                table.setdefault(label, {})[r["device"]] = r
    for (span, hardware), table in sorted(records.items()):
        print(f"\n{span * 1e3:g} ms, {hardware}\n")
        print("| Code | " + " | ".join(DEVICES) + " |")
        print("|---" * (len(DEVICES) + 1) + "|")
        base = table.get("simple, midpoint, Boozer", {})
        exact = table.get("simple, midpoint, 1024 steps, Boozer", {})
        order = list(CODES)
        for label, runs in sorted(
            table.items(), key=lambda item: order.index(item[0].split(",")[0])
        ):
            cells = [cell(runs.get(d), base.get(d), exact.get(d)) for d in DEVICES]
            print(f"| {label} | " + " | ".join(cells) + " |")


def cell(run, base, exact):
    if run is None:
        return ""
    # Beyond BIRTHS markers the births repeat.
    lost, other = (
        np.array([t is not None for t in (r or run)["lost"][:BIRTHS]])
        for r in (run, exact)
    )
    share = lost.mean()
    error = np.sqrt(share * (1 - share) / len(lost))
    only, missed = np.sum(lost & ~other), np.sum(other & ~lost)
    mark = " !" if abs(only - missed) > 3 * np.sqrt(only + missed) else ""
    seconds = f"{run['tracing']:.{0 if run['tracing'] >= 10 else 2}f} s"
    ratio = run["tracing"] / base["tracing"] if base else 0
    factor = f" ({ratio:.{0 if ratio >= 10 else 1}f}×)" if base else ""
    return f"{seconds}{factor}, {100 * share:.1f} ± {100 * error:.1f} %{mark}"


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("prepare").add_argument("directory", type=Path)
    tracer = commands.add_parser("run")
    tracer.add_argument("code", choices=list(CODES))
    tracer.add_argument("directory", type=Path)
    tracer.add_argument("--executable", help="simple.x, ascot5_main or xbeams3d")
    tracer.add_argument("--devices", nargs="+", default=list(DEVICES))
    tracer.add_argument("--time", type=float, default=1e-3)
    tracer.add_argument("--markers", type=int, default=1024)
    tracer.add_argument("--cores", type=int, default=os.cpu_count())
    tracer.add_argument("--gpu", action="store_true")
    tracer.add_argument("--tolerance", type=float, nargs="+")
    tracer.add_argument("--mpirun", default="mpirun", help="MPI launcher of BEAMS3D")
    commands.add_parser("summary").add_argument("logs", nargs="+")
    args = parser.parse_args()
    if args.command == "prepare":
        prepare(args.directory)
    elif args.command == "run":
        run(args)
    else:
        summary(args)


if __name__ == "__main__":
    main()
