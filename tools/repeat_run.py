#!/usr/bin/env python3
"""Repeat a SIMPLE run from its results.nc alone.

    python tools/repeat_run.py results.nc repeat --run build/simple.x

Writes simple.in, start.dat and, where the run used them, batch.dat and the profile table into
the new directory. The equilibrium, wall and other input files stay where they are and must
have the SHA-256 checksums of the first run. Relative names count from the directory of
results.nc. With --run the program traces the markers again and all results are compared.

Exit status: 0 identical, 1 different results, 2 an input file changed or is missing.
"""

import argparse
import hashlib
import re
import subprocess
import sys
from pathlib import Path

import netCDF4
import numpy as np

# Written from the arrays in results.nc.
SUPPLIED = {"start.dat", "start_ants.dat", "batch.dat"}
BUILD = (
    "simple_version",
    "dependency_versions",
    "compiler_version",
    "compiler_options",
    "cpu_instruction_set",
    "tracing_path",
    "openmp_threads",
    "mpi_ranks",
    "gpu_devices",
)
NBI_BIRTHS = 8


def sha256(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def changed_inputs(attributes, base):
    """Lines on the input files that are missing or differ from those of the run."""
    problems = []
    for line in attributes["input_files_sha256"].splitlines():
        digest, name = line.split("  ", 1)
        path = base / name
        if name in SUPPLIED:
            continue
        if not path.is_file():
            problems.append(f"missing: {path}")
        elif sha256(path) != digest:
            problems.append(f"changed: {path}")
    return problems


def with_keys(namelist, keys):
    """The namelist with further assignments at its end, which override earlier ones."""
    body = namelist.rstrip()
    assert body.endswith("/")
    return (
        body[:-1]
        + "".join(f"\n {key} = {value}" for key, value in keys.items())
        + "\n/\n"
    )


def quoted(path):
    return "'" + str(path).replace("'", "''") + "'"


def absolute_files(namelist, attributes, base):
    """Assignments of absolute names for the keys that name an input file."""
    names = {
        line.split("  ", 1)[1] for line in attributes["input_files_sha256"].splitlines()
    }
    values = re.findall(r"(\w+)\s*=\s*'([^']*)'", namelist)
    return {key: quoted(base / name) for key, name in values if name in names}


def write_rows(path, rows):
    # 17 significant digits return the same double-precision number.
    np.savetxt(path, rows, fmt="%.17g")


def write_inputs(data, attributes, base, directory):
    config = attributes["resolved_config"]
    keys = absolute_files(config, attributes, base)
    keys["restart"] = ".false."
    keys["output_results_netcdf"] = ".true."

    starts = data["zstart"]
    rows = data["particle_stream_id"] - attributes["particle_index_offset"]
    count = len(rows)
    # Beam births also set up the torque tally, so they are drawn again from the seed.
    if attributes["startmode"] != NBI_BIRTHS:
        # Results of versions before v2.1 have the old names. Both together stop the run.
        named = re.search(r"\bstart\s*=", config)
        start = "start" if named else "startmode"
        keys[start] = "'file'" if named else 2
        if not np.array_equal(rows, np.arange(1, count + 1)):
            # The collisions of a batch depend on the rows of its source file.
            source = np.repeat(starts[:1], max(rows[-1], count + 1), axis=0)
            source[rows - 1] = starts
            starts = source
            np.savetxt(directory / "batch.dat", rows, fmt="%d")
            keys[start] = "'batch'" if named else 4
            keys.update(
                ntestpart=len(source),
                batch_size=count,
                reuse_batch=".true.",
            )
        write_rows(directory / "start.dat", starts)

    profiles = attributes["profile_configuration"]
    profile_keys = absolute_files(profiles, attributes, base)
    if "collision_profile_table" in data:
        table = data["collision_profile_table"]
        with open(directory / "profile_table.dat", "w") as stream:
            stream.write(f"{len(table)}\n")
            np.savetxt(stream, table, fmt="%.17g")
        profile_keys["profile_file"] = "'profile_table.dat'"
    (directory / "simple.in").write_text(
        with_keys(config, keys) + with_keys(profiles, profile_keys)
    )


def read_results(path):
    with netCDF4.Dataset(path) as dataset:
        dataset.set_auto_mask(False)
        data = {name: variable[:] for name, variable in dataset.variables.items()}
        attributes = {name: dataset.getncattr(name) for name in dataset.ncattrs()}
    if "resolved_config" not in attributes:
        sys.exit(f"{path} was written before results.nc held the settings of the run")
    return data, attributes


def compare(first, second):
    """One line per result that differs."""
    lines = []
    for name, old in first.items():
        new = second.get(name)
        if new is None or new.shape != old.shape:
            lines.append(f"{name}: missing or of another shape")
        elif not np.array_equal(old, new, equal_nan=True):
            unequal = ~((old == new) | ((old != old) & (new != new)))
            markers = np.count_nonzero(unequal.reshape(len(old), -1).any(axis=1))
            size = np.nanmax(np.abs(old[unequal].astype(float) - new[unequal]))
            lines.append(
                f"{name}: {markers} of {len(old)} rows differ, by up to {size:.3g}"
            )
    return lines


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("results", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--run", type=Path, metavar="SIMPLE_X")
    options = parser.parse_args()

    data, attributes = read_results(options.results)
    base = options.results.resolve().parent
    problems = changed_inputs(attributes, base)
    if problems:
        print("\n".join(problems))
        return 2
    options.directory.mkdir(parents=True, exist_ok=True)
    if (options.directory / "simple.in").exists():
        sys.exit(f"{options.directory} already holds a simple.in")
    write_inputs(data, attributes, base, options.directory)
    if not options.run:
        return 0

    with open(options.directory / "simple.log", "w") as log:
        subprocess.run(
            [options.run.resolve()],
            cwd=options.directory,
            stdout=log,
            stderr=subprocess.STDOUT,
            check=True,
        )
    repeated, build = read_results(options.directory / "results.nc")
    for name in BUILD:
        if attributes[name] != build[name]:
            print(f"{name}: {attributes[name]} -> {build[name]}")
    differences = compare(data, repeated)
    print(
        "\n".join(differences)
        or f"identical: all results of {len(data['times_lost'])} markers"
    )
    return 1 if differences else 0


if __name__ == "__main__":
    sys.exit(main())
