"""tools/repeat_run.py repeats runs bit by bit from results.nc, with any number of threads.

Usage: test_repeat_run.py SIMPLE_X WOUT
"""

import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))
import repeat_run  # noqa: E402

SIMPLE_X, WOUT = (Path(argument).resolve() for argument in sys.argv[1:3])

COMMON = """ntestpart = 40
trace_time = 2d-5
ntimstep = 50
npoiper2 = 256
sbeg = 0.6d0
vmec_B_scale = 0.7d0
"""
VMEC = "netcdffile = 'wout.nc'\nisw_field_type = 2\n" + COMMON
PROFILES = "&profiles\nTe_scale = 1.1d3\nni1_scale = 0.7d20\nni2_scale = 0.7d20\n/\n"
# None sets `deterministic`: the seed is drawn in the run.
CASES = {
    "surface": VMEC,
    "volume": VMEC + "startmode = 5\nnum_surf = 1\n",
    "collisions": VMEC + "swcoll = .true.\n",
    "collisions_scalar": VMEC + "swcoll = .true.\ncpu_method = 'midpoint64'\n",
    "collisions_euler": VMEC + "swcoll = .true.\ncollision_scheme = 'euler'\n",
    "batch": VMEC + "swcoll = .true.\nstartmode = 4\nntestpart = 90\nbatch_size = 40\n"
    "particle_index_offset = 7\n",
    "rk4_meiss": VMEC.replace("isw_field_type = 2", "isw_field_type = 3") + "integmode = 23\n",
    "adaptive": VMEC + "integmode = 0\nrelerr = 1d-9\n",
    "test_field": "isw_field_type = -1\nntestpart = 8\ntrace_time = 20d0\nntimstep = 20\n",
}


def simple(directory, threads):
    environment = os.environ | {"OMP_NUM_THREADS": str(threads)}
    run = subprocess.run([SIMPLE_X], cwd=directory, env=environment, text=True,
                         capture_output=True)
    assert run.returncode == 0, run.stdout[-2000:] + run.stderr[-2000:]


def repeat(first, second, threads):
    return subprocess.run(
        [sys.executable, ROOT / "tools/repeat_run.py", first / "results.nc", second,
         "--run", SIMPLE_X], env=os.environ | {"OMP_NUM_THREADS": str(threads)},
        text=True, capture_output=True)


def first_run(directory, config):
    directory.mkdir()
    shutil.copy(WOUT, directory / "wout.nc")
    if "startmode = 4" in config:
        shutil.copy(directory.parent / "surface/start.dat", directory / "forty.dat")
        rows = (directory / "forty.dat").read_text().splitlines(keepends=True)
        (directory / "start.dat").write_text("".join(rows*3))
    (directory / "simple.in").write_text("&config\n" + config + "/\n" + PROFILES)
    simple(directory, 2)


def test_repeats(work):
    for name, config in CASES.items():
        first = work / name
        first_run(first, config)
        for threads in (2, 3) if name in ("surface", "collisions") else (3,):
            again = repeat(first, work / f"{name}_{threads}", threads)
            assert again.returncode == 0, f"{name}, {threads} threads: {again.stdout}{again.stderr}"
            assert "identical" in again.stdout
        print(name, "identical")


def test_draws_a_new_seed_in_every_run(work):
    first_run(work / "surface_again", CASES["surface"])
    old, _ = repeat_run.read_results(work / "surface/results.nc")
    new, _ = repeat_run.read_results(work / "surface_again/results.nc")
    assert (old["zstart"][:, 4] != new["zstart"][:, 4]).all()


def test_notices_a_missing_key(work):
    """The comparison must see a setting that is not carried over."""
    directory = work / "missing_key"
    shutil.copytree(work / "surface_2", directory)
    text = (directory / "simple.in").read_text()
    text, count = re.subn(r"(?i)vmec_b_scale\s*=\s*[^,\n]*,", "", text)
    assert count == 1
    (directory / "simple.in").write_text(text)
    simple(directory, 2)
    old, _ = repeat_run.read_results(work / "surface/results.nc")
    new, _ = repeat_run.read_results(directory / "results.nc")
    assert any(line.startswith("zend") for line in repeat_run.compare(old, new))


def test_reports_a_changed_input(work):
    with open(work / "surface/wout.nc", "ab") as stream:
        stream.write(b"\0")
    again = repeat(work / "surface", work / "changed", 2)
    assert again.returncode == 2
    assert "changed: " in again.stdout and "wout.nc" in again.stdout
    assert not (work / "changed").exists()


with tempfile.TemporaryDirectory() as temporary:
    for test in (test_repeats, test_draws_a_new_seed_in_every_run, test_notices_a_missing_key,
                 test_reports_a_changed_input):
        test(Path(temporary))
