#!/usr/bin/env python3
"""Energy error of the automatic step in many published stellarators.

Reads VMEC++ equilibria of the ConStellaration data set (MIT licence,
https://huggingface.co/datasets/proxima-fusion/constellaration) in vacuum and at 1 to 5 %
beta, scales them to a minor radius of 1.7 m and 5.7 T, and traces alphas without collisions.
Their energy is constant, so its change is the error of the step. With --finer F the same alphas
are traced with F times the steps, and the losses are compared marker by marker.

    python tools/step_survey.py fetch CACHE
    python tools/step_survey.py run CACHE build/simple.x --devices 0:20 --beta 0 3 > LOG
    python tools/step_survey.py summary LOG

`fetch` stores one file per beta (1.6 GB in total) in CACHE, outside the repository, and checks
its SHA-256. `run` prints one line per device, coordinate system, accepted error and time. It
needs numpy, netCDF4 and pyarrow. The start points and the order of the devices are fixed.
"""

import argparse
import base64
import hashlib
import io
import json
import re
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

import numpy as np

SOURCE = (
    "https://huggingface.co/datasets/proxima-fusion/constellaration/resolve/"
    "3346beff09e2e57f2b568d49e08e899c82900367/"
)
FILES = {  # beta in percent: file, SHA-256
    0: (
        "vmecpp_wout/part.0.parquet",
        "3f554d83e5c7aae636fcd68a999385e0c29dc4bae4af2ee40366930b5d457693",
    ),
    1: (
        "vmecpp_wout_finite_beta_1pct/part-00000-abe50a9f-63f7-426a-8860-cddda55b86b9-c000"
        ".snappy.parquet",
        "98623ce8c7bd58f8d1a860717f1ff402f833505cb8fe59ca3a4f56c8365dc21b",
    ),
    2: (
        "vmecpp_wout_finite_beta_2pct/part-00000-698d8e71-72fe-4fe2-8ca3-eefc45b96cf2-c000"
        ".snappy.parquet",
        "f1265365a78534d89b14c656452d5e412715cfca32a35fd3d5dd952cc21b9f2b",
    ),
    3: (
        "vmecpp_wout_finite_beta_3pct/part-00000-f8d8a1a7-56c1-47a7-88cb-e2e0387fc784-c000"
        ".snappy.parquet",
        "b412a0a87bb45703b4fc58eb7023c788120b5c0f431000b8e51ff8b9cc3d550f",
    ),
    4: (
        "vmecpp_wout_finite_beta_4pct/part-00000-9ec1c167-ce1a-4d4b-8dd3-5397d612b25a-c000"
        ".snappy.parquet",
        "fbf4501c448dc8bef2ad23bdf48332809b5d764e0d67a05a9796b499d432559f",
    ),
    5: (
        "vmecpp_wout_finite_beta_5pct/part-00000-6a2b4261-f00d-4dd9-a45d-29d7f0f3913f-c000"
        ".snappy.parquet",
        "f4ef86cf4318668b1a9fe030137fa1cbc749c370586083c6a9740a7299fac312",
    ),
}
COORDINATES = {"flux": 0, "Boozer": 2, "Meiss": 3, "Albert": 4}
MINOR_RADIUS, FIELD = 1.7, 5.7
CONFIG = """&config
netcdffile = 'wout.nc'
vmec_RZ_scale = {length}
vmec_B_scale = {field}
isw_field_type = {kind}
integ_coords = {kind}
startmode = 2
ntestpart = {markers}
trace_time = {time}
ntimstep = 2
npoiper2 = {steps}
step_error = {error}
notrace_passing = 0
contr_pp = -1d10
deterministic = .true.
allow_poor_equilibrium = .true.
poor_equilibrium_reason = 'survey'
/
"""


def cached(cache, beta):
    return Path(cache) / f"constellaration-beta{beta}.parquet"


def fetch(cache):
    Path(cache).mkdir(parents=True, exist_ok=True)
    for beta, (name, digest) in FILES.items():
        path = cached(cache, beta)
        if not path.exists():
            partial = path.with_suffix(".part")
            urllib.request.urlretrieve(SOURCE + name, partial)
            partial.rename(path)
        with open(path, "rb") as file:
            found = hashlib.file_digest(file, "sha256").hexdigest()
        if found != digest:
            sys.exit(f"{path}: SHA-256 is {found}, expected {digest}")
        print(f"{path}: verified")


def array(value):
    if isinstance(value, dict):
        content = io.BytesIO(base64.b64decode(value["content"]))
        return np.load(content, allow_pickle=False)
    return np.array(value)


def write_wout(data, path):
    """The variables of a VMEC output file that SIMPLE reads."""
    from netCDF4 import Dataset

    def on_all_surfaces(name):
        half = array(data[name])
        return np.concatenate([np.zeros_like(half[:1]), half])

    fields = {
        "iotaf": array(data["iota_full"]),
        "phi": array(data["toroidal_flux"]),
        "presf": array(data["pressure_full"]),
        "iotas": on_all_surfaces("iota_half"),
        "rmnc": array(data["rmnc"]),
        "zmns": array(data["zmns"]),
        "lmns": on_all_surfaces("lmns"),
        "bmnc": on_all_surfaces("bmnc"),
        "raxis_cc": array(data["raxis_c"]),
        "zaxis_cs": array(data["zaxis_s"]),
    }
    fields |= {
        name: array(data[name]).astype(float)
        for name in ("xm", "xn", "xm_nyq", "xn_nyq")
    }
    sizes = {
        "iotaf": ("radius",),
        "phi": ("radius",),
        "presf": ("radius",),
        "iotas": ("radius",),
        "rmnc": ("radius", "mn_mode"),
        "zmns": ("radius", "mn_mode"),
        "lmns": ("radius", "mn_mode"),
        "bmnc": ("radius", "mn_mode_nyq"),
        "raxis_cc": ("n_tor",),
        "zaxis_cs": ("n_tor",),
        "xm": ("mn_mode",),
        "xn": ("mn_mode",),
        "xm_nyq": ("mn_mode_nyq",),
        "xn_nyq": ("mn_mode_nyq",),
    }
    with Dataset(path, "w", format="NETCDF3_64BIT_OFFSET") as file:
        for name, values in fields.items():
            for dimension, size in zip(sizes[name], values.shape):
                if dimension not in file.dimensions:
                    file.createDimension(dimension, size)
            file.createVariable(name, "f8", sizes[name])[:] = values
        for name in ("nfp", "ns", "mpol", "ntor", "mnmax", "mnmax_nyq"):
            file.createVariable(name, "i4", ())[...] = data[name]
        file.createVariable("lasym__logical__", "i4", ())[...] = int(data["lasym"])
        for name in ("Rmajor_p", "Aminor_p", "aspect", "betatotal", "volavgB", "b0"):
            source = {"betatotal": "betatot", "volavgB": "VolAvgB"}.get(name, name)
            file.createVariable(name, "f8", ())[...] = data[source]


def trace(simple_x, work, data, kind, time, error, steps, markers, radius):
    i = np.arange(1, markers + 1)
    np.savetxt(
        work / "start.dat",
        np.column_stack(
            [
                np.full(markers, radius),
                2.399963 * i % 6.28,
                1.1 * i % 6.28,
                np.ones(markers),
                -0.99 + 1.98 * ((0.618034 * i) % 1),
            ]
        ),
        fmt="%.17e",
    )
    (work / "simple.in").write_text(
        CONFIG.format(
            length=MINOR_RADIUS / data["Aminor_p"],
            field=FIELD / data["VolAvgB"],
            kind=kind,
            markers=markers,
            time=time,
            error=error,
            steps=steps,
        )
    )
    done = subprocess.run(
        [simple_x, "simple.in"], cwd=work, capture_output=True, text=True
    )
    # Every pilot and every repeat of the trace prints its steps, the last one counts.
    chosen = re.findall(
        r"(?:Automatic step:|tracing again with) npoiper2 = (\d+)", done.stdout
    )
    if done.returncode:
        lines = (done.stdout + done.stderr).splitlines()
        text = "; ".join(x.strip() for x in lines if re.search(r"rror|STOP", x))
        return None, "FAILED " + text[:200], ""
    end = np.loadtxt(work / "times_lost.dat")
    end = end[np.argsort(end[:, 0])]
    notes = " unresolved" * ("does not resolve" in done.stdout)
    notes += f" repeated {len(chosen) - 1}" * (len(chosen) > 1)
    return int(chosen[-1]) if chosen else steps, end, notes


def compare(args, work, data, kind, time, error):
    """Energy change of the alphas, at most 1 each, and the losses with the finer step."""
    case = (args.simple_x, work, data, kind, time, error)
    accepted = error or 0.25 / np.sqrt(args.markers)
    steps, end, notes = trace(*case, args.steps, args.markers, args.radius)
    if steps is None:
        return end
    kept = end[:, 1] > 0.9999 * time
    change = np.minimum(np.nan_to_num(np.abs(end[:, 8] ** 2 - 1), nan=1.0), 1.0).mean()
    result = (
        f"steps {steps:4d} lost {np.sum(~kept):4d} mean {change:.2e} "
        f"{'above' if change > accepted else 'below'} {change / accepted:.3f}{notes}"
    )
    if args.finer:
        finer, end, _ = trace(*case, args.finer * steps, args.markers, args.radius)
        if finer is None:
            return result + " finer " + end
        still = end[:, 1] > 0.9999 * time
        more, fewer = np.sum(~kept & still), np.sum(kept & ~still)
        # The markers whose fate changes do so at random if the step has no bias.
        sigma = (more - fewer) / np.sqrt(max(more + fewer, 1))
        result += f" finer {finer} lost {np.sum(~still):4d} (+{more} -{fewer}, {sigma:+.1f} sigma)"
    return result


def run(args):
    import pyarrow.parquet as parquet

    first, last = (int(n) for n in args.devices.split(":"))
    for beta in args.beta:
        row = 0
        for batch in parquet.ParquetFile(cached(args.cache, beta)).iter_batches(
            batch_size=1
        ):
            row += 1
            if row <= first or row > last:
                continue
            record = batch.to_pylist()[0]
            data = json.loads(record["json"])
            with tempfile.TemporaryDirectory() as name:
                work = Path(name)
                write_wout(data, work / "wout.nc")
                for coordinates in args.coordinates:
                    for error in args.error:
                        for time in args.time:
                            result = compare(
                                args, work, data, COORDINATES[coordinates], time, error
                            )
                            print(
                                f"{record['plasma_config_id']} beta {100 * data['betatot']:.1f} % "
                                f"nfp {data['nfp']} A {data['aspect']:.1f} {coordinates:6s} "
                                f"error {error:.1e} time {time:.0e} {result}",
                                flush=True,
                            )


def summary(args):
    """Table of DOC/config.md from the output of `run`."""
    line = re.compile(
        r"beta .* (\w+) +error (\S+) time (\S+) steps +(\d+) lost +(\d+)"
        r" mean \S+ \w+ (\S+)(?: repeated (\d+))?"
        r"(?: finer \d+ lost +\d+ \(\+(\d+) -(\d+),)?"
    )
    groups, failed = {}, {}
    for text in (text for name in args.logs for text in open(name)):
        found = line.search(text)
        if " unresolved" in text:
            key = re.search(r"(\w+) +error (\S+) time (\S+)", text).groups()
            failed[key] = failed.get(key, 0) + 1
        elif found:
            groups.setdefault(found.groups()[:3], []).append(found.groups()[3:])
        elif "FAILED" in text:
            key = re.search(r"(\w+) +error (\S+) time (\S+)", text).groups()
            failed[key] = failed.get(key, 0) + 1
    print(
        "| Coordinates | Accepted | Time | Resolved | Unresolved | N, median, largest | Repeated | "
        "Energy change / accepted, median, 95 %, largest | More lost than with finer steps |"
    )
    print("|---|---|---|---|---|---|---|---|---|")
    for key, rows in sorted(groups.items()):
        steps = np.array([int(row[0]) for row in rows])
        change = np.array([float(row[2]) for row in rows])
        repeated = sum(row[3] is not None for row in rows)
        pairs = np.array([[int(row[4]), int(row[5])] for row in rows if row[4]])
        more = "-"
        if len(pairs):
            unit = 100 / (len(pairs) * args.markers)
            more = f"{np.sum(pairs[:, 0] - pairs[:, 1]) * unit:+.2f} ± {np.sqrt(pairs.sum()) * unit:.2f} %"
        print(
            f"| {key[0]} | {float(key[1]) or 0.25 / np.sqrt(args.markers):.1e} | {key[2]} s | "
            f"{len(rows)} | {failed.get(key, 0)} | {np.median(steps):.0f}, {steps.max()} | {repeated} | "
            f"{np.median(change):.2f}, {np.quantile(change, 0.95):.2f}, {change.max():.2f} | {more} |"
        )


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("fetch").add_argument("cache")
    table = commands.add_parser("summary")
    table.add_argument("logs", nargs="+")
    table.add_argument("--markers", type=int, default=1024)
    survey = commands.add_parser("run")
    survey.add_argument("cache")
    survey.add_argument("simple_x", type=lambda path: str(Path(path).resolve()))
    survey.add_argument(
        "--devices", default="0:10", help="rows first:last of each file"
    )
    survey.add_argument(
        "--beta", type=int, nargs="+", default=[0, 3], choices=list(FILES)
    )
    survey.add_argument(
        "--coordinates",
        nargs="+",
        default=["Boozer", "flux", "Meiss"],
        choices=list(COORDINATES),
    )
    survey.add_argument(
        "--error", type=float, nargs="+", default=[0.0], help="step_error, 0 = default"
    )
    survey.add_argument("--time", type=float, nargs="+", default=[1e-3, 1e-2])
    survey.add_argument("--steps", type=int, default=0, help="npoiper2, 0 = automatic")
    survey.add_argument(
        "--finer", type=int, default=0, help="compare with this many times the steps"
    )
    survey.add_argument("--markers", type=int, default=1024)
    survey.add_argument("--radius", type=float, default=0.3)
    args = parser.parse_args()
    if args.command == "summary":
        summary(args)
    else:
        fetch(args.cache) if args.command == "fetch" else run(args)


if __name__ == "__main__":
    main()
