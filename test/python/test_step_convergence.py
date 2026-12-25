"""Tests for tools/step_convergence.py (statistical step-size convergence check)."""
import importlib.util
from pathlib import Path

import numpy as np

_TOOL = Path(__file__).resolve().parents[2] / "tools" / "step_convergence.py"
_spec = importlib.util.spec_from_file_location("step_convergence", _TOOL)
sc = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sc)

TRACE_TIME = 1.0


def _write(path, loss_times):
    # times_lost.dat columns: index, loss_time, then padding columns.
    n = len(loss_times)
    arr = np.zeros((n, 10))
    arr[:, 0] = np.arange(1, n + 1)
    arr[:, 1] = loss_times
    np.savetxt(path, arr)


def _write_cfg(tmp_path):
    # compare() reads trace_time from the simple.in next to each times_lost.dat.
    (tmp_path / "simple.in").write_text(f"trace_time = {TRACE_TIME}d0\n")


def test_identical_runs_converged(tmp_path):
    _write_cfg(tmp_path)
    rng = np.random.default_rng(0)
    # half confined (-1), half lost at random times strictly inside the trace
    t = np.where(rng.random(1000) < 0.5, -1.0, rng.uniform(0.01, 0.99, 1000))
    _write(tmp_path / "c.dat", t)
    _write(tmp_path / "f.dat", t)
    r = sc.compare(tmp_path / "c.dat", tmp_path / "f.dat")
    assert r["bias"] == 0.0
    assert r["flip_rate"] == 0.0
    assert r["ks"] == 0.0
    assert r["converged"]


def test_survivors_count_as_confined(tmp_path):
    # Regression: particles that reach trace_time are confined, not lost.
    _write_cfg(tmp_path)
    t = np.full(100, TRACE_TIME)          # all survive to the end
    t[:10] = 0.3                           # 10 genuinely lost
    _write(tmp_path / "c.dat", t)
    _write(tmp_path / "f.dat", t)
    r = sc.compare(tmp_path / "c.dat", tmp_path / "f.dat")
    assert r["cf_coarse"] == 0.90          # 90 confined, not 0
    assert r["flip_rate"] == 0.0


def test_known_flips_counted(tmp_path):
    _write_cfg(tmp_path)
    n = 1000
    tc = np.full(n, -1.0)            # all confined at coarse
    tf = np.full(n, -1.0)
    # 7 particles confined@coarse become lost@fine; 3 the other way.
    tf[:7] = 0.5                      # conf -> lost  (n_cf = 7)
    tc[7:10] = 0.5                    # lost -> conf  (n_fc = 3)
    _write(tmp_path / "c.dat", tc)
    _write(tmp_path / "f.dat", tf)
    r = sc.compare(tmp_path / "c.dat", tmp_path / "f.dat")
    assert r["n_cf"] == 7
    assert r["n_fc"] == 3
    assert r["bias"] == (7 - 3) / n
    assert r["flip_rate"] == 10 / n


def test_large_bias_not_converged(tmp_path):
    _write_cfg(tmp_path)
    n = 1000
    tc = np.full(n, -1.0)            # all confined at coarse
    tf = np.where(np.arange(n) < 200, 0.3, -1.0)  # 200 lost at fine
    _write(tmp_path / "c.dat", tc)
    _write(tmp_path / "f.dat", tf)
    r = sc.compare(tmp_path / "c.dat", tmp_path / "f.dat")
    assert abs(r["bias"]) > r["mc_err"]
    assert not r["converged"]


def test_symmetric_flips_are_no_bias(tmp_path):
    # Chaotic orbits change the outcome in both directions: 300 of 10000 each way.
    _write_cfg(tmp_path)
    n = 10000
    tc = np.full(n, -1.0)
    tf = np.full(n, -1.0)
    tc[:300] = 0.5
    tf[300:600] = 0.5
    _write(tmp_path / "c.dat", tc)
    _write(tmp_path / "f.dat", tf)
    r = sc.compare(tmp_path / "c.dat", tmp_path / "f.dat", error=0.01)
    assert r["converged"]
    # The same data cannot exclude a bias of 0.1 %.
    r = sc.compare(tmp_path / "c.dat", tmp_path / "f.dat", error=0.001)
    assert not r["converged"]
    assert not r["biased"]


def test_bias_bound_without_flips():
    # P(no flip in n markers) = (1 - p)^n <= exp(-n p), so p <= log(5/alpha)/n = 0.0045.
    # The rest of the bound is the deviation at that flip rate.
    assert 0.0045 < sc.bias_bound(0, 0, 1024) < 0.01


def test_bias_bound_coverage():
    # The bound fails in at most 5 % of repeated experiments with known flip rates.
    rng = np.random.default_rng(1)
    for p, q, n in [(0.03, 0.03, 1024), (0.002, 0.001, 1024), (0.1, 0.0, 500)]:
        counts, times = np.unique(rng.multinomial(n, [p, q, 1 - p - q], 4000)[:, :2],
                                  axis=0, return_counts=True)
        missed = sum(t for (a, b), t in zip(counts, times)
                     if abs((a - b) / n - (p - q)) > sc.bias_bound(a, b, n))
        assert missed / 4000 <= 0.05


def test_markers_for_error():
    # sqrt(f (1 - f)/N) = 0.01/1.96 for f = 0.1 and N = 3457.4
    assert sc.markers_for(0.01, 0.1) == 3458


def test_fraction_interval():
    # Clopper and Pearson, 10 of 100 at 95 %: 0.0490 to 0.1762. No event in n: 1 - (alpha/2)^(1/n).
    np.testing.assert_allclose(sc.fraction_interval(10, 100), (0.0490, 0.1762), atol=5e-5)
    assert abs(sc.fraction_interval(0, 1024)[1] - (1 - 0.025 ** (1 / 1024))) < 1e-9


def test_markers_without_result_are_left_out(tmp_path):
    _write_cfg(tmp_path)
    t = np.full(100, -1.0)
    t[:10] = 0.3
    t[10:15] = np.nan
    _write(tmp_path / "c.dat", t)
    r = sc.compare(tmp_path / "c.dat", tmp_path / "c.dat")
    assert (r["n"], r["n_unresolved"]) == (95, 5)
    assert abs(r["cf_fine"] - 85 / 95) < 1e-12
