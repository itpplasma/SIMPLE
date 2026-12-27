#!/usr/bin/env python3
"""Loss fraction with a chosen error: markers and step from the target, error bands from the run.

    python tools/loss_fraction.py build/simple.x simple.in --error 0.01

1. SIMPLE names the smallest steps_per_turn for the field of simple.in and half the error (guiding centre, with an
   explicit integrator of simple.in and the midpoint rule otherwise). The run uses twice that number, at least 32.
2. A pilot of 256 markers estimates the loss fraction, which gives the number of markers for
   a statistical error of --error (95 %).
3. The markers are traced at both steps from the same start.dat.

The statistical band is the exact 95 % interval of the loss fraction. The step band limits,
with 95 % probability, the change of the loss fraction when the step is doubled. Both
integrators are at least of second order, so the change from half the step is usually smaller,
but this is not part of the bound. Errors of the equilibrium and of the guiding-centre model are not included.
"""

import argparse
import re
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import step_convergence as sc  # noqa: E402

PILOT_MARKERS = 256
MIN_STEPS = 16  # coarse run in fields with a lower limit


EXPLICIT = "rk4|cash-karp5|dopri5|tsit5|vern7|dop853"
# simple.in may have the old names until v3.0. An old and a new one together stop the run.
OLD_NAMES = {"steps_per_turn": "npoiper2", "start": "startmode", "integrator": "integmode"}


def set_keys(text, **keys):
    """simple.in with the given &config keys replaced or added."""
    for key, value in keys.items():
        for name in (key, OLD_NAMES.get(key, key)):
            text = re.sub(rf"(?im)^\s*{name}\s*=.*\n", "", text)
        text = re.sub(r"(?i)&config[^\n]*\n", rf"\g<0>{key} = {value}\n", text, count=1)
    return text


def run(simple_x, source, work, text, start=None):
    """Run SIMPLE in work with the files that simple.in names. Returns its output."""
    work.mkdir(parents=True, exist_ok=True)
    for name in re.findall(r"['\"]([^'\"\n]+)['\"]", text):
        target = source.parent / name
        link = work / name
        if not Path(name).is_absolute() and target.is_file() and not link.exists():
            link.parent.mkdir(parents=True, exist_ok=True)
            link.symlink_to(target.resolve())
    if start is not None:
        (work / "start.dat").unlink(missing_ok=True)
        (work / "start.dat").write_text(start)
    (work / "simple.in").write_text(text)
    with open(work / "run.log", "w") as log:
        code = subprocess.run(
            [simple_x, "simple.in"], cwd=work, stdout=log, stderr=subprocess.STDOUT
        ).returncode
    return code, (work / "run.log").read_text(errors="replace")


def trace(simple_x, source, work, text, start):
    text = set_keys(text, start="'file'", check_losses=".false.")
    code, output = run(simple_x, source, work, text, start)
    if code != 0:
        raise SystemExit(f"SIMPLE failed in {work}:\n{output[-1500:]}")
    return work / "times_lost.dat"


def step_limit(simple_x, source, work, text, error):
    """The steps_per_turn that SIMPLE names for the field and half the accepted error."""
    keys = {"steps_per_turn": 1, "ntestpart": PILOT_MARKERS, "step_error": error / 2}
    _, output = run(simple_x, source, work, set_keys(text, **keys))
    named = re.search(r"the field needs steps_per_turn >= +(\d+)", output)
    if not named:
        raise SystemExit(
            "SIMPLE names no step limit. The tool needs orbit_model = 0:\n"
            + output[-1500:]
        )
    return int(named.group(1))


def loss_fraction(simple_x, source, error, work, max_markers=100000):
    text = source.read_text()
    if re.search(r"(?im)^\s*(swcoll|collisions)\s*=\s*\.t", text):
        raise SystemExit(
            "collisions differ between two steps, so the runs cannot be paired"
        )
    explicit = re.search(rf"(?im)^\s*integrator\s*=\s*['\"]({EXPLICIT})['\"]", text)
    method = explicit[1] if explicit else "midpoint"
    if re.search(r"(?im)^\s*integmode\s*=\s*23\b", text):
        method = "rk4"
    text = set_keys(text, integrator=f"'{method}'", orbit_model="'gc'")
    limit = step_limit(simple_x, source, work / "limit", text, error)
    coarse_steps = max(MIN_STEPS, limit)
    coarse = set_keys(text, steps_per_turn=coarse_steps)
    fine = set_keys(text, steps_per_turn=2 * coarse_steps)

    def starts(n):
        seed = set_keys(coarse, ntestpart=n, generate_start_only=".True.")
        code, output = run(simple_x, source, work / "start", seed)
        if code != 0:
            raise SystemExit(f"SIMPLE wrote no start.dat:\n{output[-1500:]}")
        return (work / "start" / "start.dat").read_text()

    pilot = set_keys(coarse, ntestpart=PILOT_MARKERS)
    lost = trace(simple_x, source, work / "pilot", pilot, starts(PILOT_MARKERS))
    r = sc.compare(lost, lost)
    # The end of the pilot interval next to 1/2 gives the larger number of markers.
    low, high = sc.fraction_interval(round(r["n"] * (1 - r["cf_fine"])), r["n"])
    n = sc.markers_for(error, min(max(0.5, low), high))
    n = min(max(n, PILOT_MARKERS), max_markers)

    start = starts(n)
    files = [
        trace(simple_x, source, work / name, set_keys(config, ntestpart=n), start)
        for name, config in (("coarse", coarse), ("fine", fine))
    ]
    r = sc.compare(*files, error)
    k = round(r["n"] * (1 - r["cf_fine"]))
    low, high = sc.fraction_interval(k, r["n"])
    return dict(
        r,
        steps=2 * coarse_steps,
        markers=n,
        loss=k / r["n"],
        low=low,
        high=high,
        step_low=r["bias"] - r["bias_bound"],
        step_high=r["bias"] + r["bias_bound"],
    )


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("simple_x")
    ap.add_argument("config", type=Path)
    ap.add_argument(
        "--error", type=float, default=0.01, help="accepted error (default 0.01)"
    )
    ap.add_argument(
        "--work", type=Path, default=Path("loss_fraction"), help="run directory"
    )
    ap.add_argument("--max-markers", type=int, default=100000)
    a = ap.parse_args()
    simple_x = str(Path(a.simple_x).resolve())
    r = loss_fraction(simple_x, a.config.resolve(), a.error, a.work, a.max_markers)

    print(f"steps_per_turn = {r['steps']}, ntestpart = {r['markers']}")
    print(f"lost fraction       {r['loss']:.4f}")
    print(f"statistical band    {r['low']:.4f} to {r['high']:.4f} (95 %)")
    print(f"effect of the step  {r['step_low']:+.4f} to {r['step_high']:+.4f} (95 %)")
    if r["n_unresolved"]:
        print(f"without a result    {r['n_unresolved']} markers, not in the bands")
    statistics_ok = max(r["high"] - r["loss"], r["loss"] - r["low"]) <= 1.1 * a.error
    print(f"statistical error {'within' if statistics_ok else 'ABOVE'} {a.error}")
    if r["converged"]:
        print(f"step error within {a.error}")
    elif r["biased"]:
        print(f"step error ABOVE {a.error}, raise steps_per_turn")
    else:
        print(f"step error not limited to {a.error} by this number of markers")
    raise SystemExit(
        0 if statistics_ok and r["converged"] and not r["n_unresolved"] else 2
    )


if __name__ == "__main__":
    main()
