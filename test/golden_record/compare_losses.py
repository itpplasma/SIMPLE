#!/usr/bin/env python3
"""Compare the lost markers of two runs whose orbits differ on purpose.

usage: compare_losses.py REFERENCE_CASE CURRENT_CASE

The same markers must be lost, with the same exit code, and the same markers must have the
same class. Loss times may differ by 1e-3 of the trace, which the loss fraction does not
resolve. The end points of confined markers are not compared: a small change of the field
moves them along the orbit.
"""
import sys
from pathlib import Path

import numpy as np

TIME_TOLERANCE = 1e-3


def main():
    reference, current = (Path(name) for name in sys.argv[1:3])
    problems = []
    times, codes = [], []
    for case in (reference, current):
        table = np.loadtxt(case / "times_lost.dat", ndmin=2)
        times.append(table[np.argsort(table[:, 0]), 1])
        if (case / "orbit_exit_code.dat").exists():
            table = np.loadtxt(case / "orbit_exit_code.dat", ndmin=2)
            codes.append(table[np.argsort(table[:, 0]), 1])
    if times[0].shape != times[1].shape:
        sys.exit("the number of markers differs")
    trace = np.nanmax(np.abs(times[0]))
    shift = np.abs(times[1] - times[0])/trace
    if np.any(np.isnan(times[0]) != np.isnan(times[1])):
        problems.append("other markers are unresolved")
    if np.any(shift > TIME_TOLERANCE):
        problems.append(f"loss times of markers {np.flatnonzero(shift > TIME_TOLERANCE) + 1}")
    if len(codes) == 2 and np.any(codes[0] != codes[1]):
        problems.append(f"exit codes of markers {np.flatnonzero(codes[0] != codes[1]) + 1}")
    classes = [case / "class_parts.dat" for case in (reference, current)]
    if classes[0].exists() and not np.allclose(
            *(np.loadtxt(name) for name in classes), rtol=1e-7, atol=1e-12, equal_nan=True):
        problems.append("classes")
    print(f"  largest change of a loss time: {np.nanmax(shift):.1e} of the trace")
    sys.exit("differs: " + ", ".join(problems) if problems else 0)


if __name__ == "__main__":
    main()
