#!/usr/bin/env python3
"""The driver finds step and markers itself and its bands contain a finer, larger run.

usage: test_loss_fraction.py SIMPLE_X TOKAMAK_CHARTMAP

Alphas of 3.5 MeV in the analytic tokamak of generate_test_boozer_chartmap.f90 (R0 = 150 cm,
B0 = 2 T) have wide orbits. Part of them is lost within a few transits.
"""

import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
import loss_fraction as lf
import step_convergence as sc

CONFIG = """&config
field_input = 'chartmap.nc'
coord_input = 'chartmap.nc'
integ_coords = 2
sbeg = 0.5d0
trace_time = 1d-5
ntimstep = 11
contr_pp = -1d10
deterministic = .True.
/
"""


def main():
    simple_x, chartmap = (str(Path(a).resolve()) for a in sys.argv[1:3])
    with tempfile.TemporaryDirectory() as tmp:
        case = Path(tmp)
        (case / "chartmap.nc").symlink_to(chartmap)
        # An input with an old and one with a present name of the method.
        results = []
        for key, method in (("integmode = 3", "midpoint"), ("integrator = 'rk4'", "rk4")):
            text = CONFIG.replace("deterministic", f"{key}\ndeterministic")
            (case / "simple.in").write_text(text)
            work = case / method
            r = lf.loss_fraction(simple_x, case / "simple.in", 0.05, work)
            assert (
                f"integrator = '{method}'\n"
                in (work / "fine" / "simple.in").read_text()
            )
            assert r["steps"] == 32, r
            assert 0 < r["n"] == r["markers"], r
            # The markers give the wanted statistical error.
            assert max(r["high"] - r["loss"], r["loss"] - r["low"]) <= 0.055, r
            assert r["step_low"] <= 0 <= r["step_high"], r
            results.append(r)

        # Independent reference: 4000 markers of the midpoint run at 16 times the step count.
        text = lf.set_keys(CONFIG, steps_per_turn=512, ntestpart=4000)
        code, output = lf.run(simple_x, case / "simple.in", case / "fine", text)
        assert code == 0, output[-2000:]
        fine = sc.compare(*[case / "fine" / "times_lost.dat"] * 2)
        loss = 1 - fine["cf_fine"]
        assert 0.05 < loss < 0.95, loss
        for r in results:
            assert r["low"] - 0.02 <= loss <= r["high"] + 0.02, (r, loss)

        # Collisions differ between two steps.
        (case / "simple.in").write_text(lf.set_keys(CONFIG, swcoll=".true."))
        refused = subprocess.run(
            [sys.executable, lf.__file__, simple_x, "simple.in"],
            cwd=case,
            capture_output=True,
            text=True,
        )
        assert refused.returncode != 0 and "collisions" in refused.stderr, refused


if __name__ == "__main__":
    main()
