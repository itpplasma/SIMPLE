#!/usr/bin/env python3
"""Options that a tracing path would silently skip stop at input validation.

Each configuration requests physics that the selected path does not apply:
collisions with SPECTRE fields, a wall with orbit classification, a radial
electric potential with RK recovery, and classification with full orbits.
A volume start whose upper bound lies below the s >= 0.01 clamp would place
every marker outside the requested range. So would the field of coils in
flux, Boozer or VMEC coordinates, which take the field from the equilibrium.
The oracle is the documented contract: simple.x must stop with the matching
message before tracing. Without a file key a run must read wout.nc.
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from simple_driver import link_or_copy

BASE = """
&config
multharm = 3
trace_time = 1d-6
ntestpart = 2
sbeg = 0.5d0
deterministic = .True.
{extra}
/
"""

CASES = (
    ("spectre_collisions",
     "field_input = 'spectre.h5'\nintegmode = 1\nswcoll = .True.",
     "collisions are not supported for SPECTRE fields"),
    ("wall_classification",
     "netcdffile = 'wout.nc'\ninteg_coords = 2\nwall_input = 'wall.stl'\n"
     "tcut = 5d-7",
     "wall_input is not supported with orbit classification"),
    ("potential_recovery",
     "netcdffile = 'wout.nc'\ninteg_coords = 2\nintegmode = 1\n"
     "radial_electric_potential_slope = 0.1d0",
     "radial_electric_potential_slope needs"),
    ("full_orbit_tcut",
     "netcdffile = 'wout.nc'\ninteg_coords = 2\norbit_model = 7\n"
     "orbit_coord = 1\ntcut = 5d-7",
     "does not support orbit classification"),
    ("full_orbit_vmec_coords",
     "netcdffile = 'wout.nc'\ninteg_coords = 2\norbit_model = 7\n"
     "orbit_coord = 1",
     "needs refcoord_input = a Boozer chartmap"),
    ("coil_orbit_without_coils",
     "netcdffile = 'wout.nc'\nfield_input = 'wout.nc'\ninteg_coords = 5\n"
     "integmode = 0\norbit_model = 8\norbit_coord = 2",
     "needs field_input = a coils file"),
    *((f"coils_in_coordinates_{coords}",
       f"netcdffile = 'wout.nc'\nfield_input = 'coils.simple'\ninteg_coords = {coords}\n"
       f"integmode = {mode}",
       "would ignore field_input") for coords, mode in ((0, 3), (1, 0), (2, 3))),
    ("volume_start_below_clamp",
     "netcdffile = 'wout.nc'\ninteg_coords = 2\nstartmode = 5\n"
     "num_surf = 1\nsbeg = 0.005d0\ngenerate_start_only = .True.",
     "start = volume needs an upper s bound of at least 0.01"),
)


def write_coils(path: Path) -> None:
    """One circular coil (m, A), its last point with zero current."""
    angle = 2*math.pi/32
    rows = [f"{30*math.cos(i*angle)} {30*math.sin(i*angle)} 0.0 {1e6*(i < 32)}" for i in range(33)]
    path.write_text("33\n" + "\n".join(rows) + "\n")


def check_default_equilibrium(simple_x: Path, wout: Path, work_root: Path) -> str:
    """Without any file key a run reads wout.nc."""
    ends = []
    for name, extra in (("no_file", ""), ("named_file", "field_input = 'wout.nc'")):
        case_dir = Path(tempfile.mkdtemp(prefix=f"{name}_", dir=work_root))
        (case_dir / "simple.in").write_text(BASE.format(extra=extra))
        link_or_copy(wout, case_dir / "wout.nc")
        result = subprocess.run([str(simple_x)], cwd=case_dir, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                timeout=120, check=False)
        if result.returncode != 0:
            return f"{name}: {result.stdout[-1500:]}"
        ends.append((case_dir / "times_lost.dat").read_text())
        shutil.rmtree(case_dir)
    return "" if ends[0] == ends[1] else "no_file: other results than with wout.nc"


def main() -> int:
    if len(sys.argv) != 4:
        print("usage: test_skipped_physics_rejection.py SIMPLE_X WOUT SPECTRE_H5",
              file=sys.stderr)
        return 2
    simple_x, wout, spectre = (Path(a).resolve() for a in sys.argv[1:])
    work_root = Path(os.environ.get("CTEST_BINARY_DIRECTORY", Path.cwd()))
    failures = []
    for name, extra, message in CASES:
        case_dir = Path(tempfile.mkdtemp(prefix=f"{name}_", dir=work_root))
        (case_dir / "simple.in").write_text(BASE.format(extra=extra))
        link_or_copy(wout, case_dir / "wout.nc")
        link_or_copy(spectre, case_dir / "spectre.h5")
        write_coils(case_dir / "coils.simple")
        result = subprocess.run([str(simple_x)], cwd=case_dir, text=True,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                timeout=120, check=False)
        if result.returncode == 0 or message not in result.stdout:
            failures.append(f"{name}: expected a stop with '{message}'")
    failures += filter(None, [check_default_equilibrium(simple_x, wout, work_root)])
    if failures:
        print("\n".join(failures))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
