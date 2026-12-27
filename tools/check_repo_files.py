#!/usr/bin/env python3
"""Keep data, run output and build products out of the repository.

Checks every file in the Git index: the staged state before a commit, the
checked-out commit in CI. A file that a rule stops belongs on Zenodo, in the
benchmark repositories, or in a download with a checksum (cmake/TestData.cmake).
"""

import fnmatch
import subprocess
import sys

KB = 1000
MAX_FILE = 100 * KB
MAX_DATA = 10 * KB
# Raise it in the pull request that needs it, with the reason in its text.
MAX_TOTAL = 9000 * KB

TEXT_DATA = (".csv", ".dat", ".json", ".jsonl", ".tsv", ".txt", ".svg", ".ipynb")
BINARY = (
    ".nc", ".h5", ".hdf5", ".npz", ".npy", ".mat", ".pkl", ".parquet", ".sqlite",
    ".db", ".zip", ".tar", ".gz", ".tgz", ".bz2", ".xz", ".zst", ".7z", ".whl",
    ".png", ".jpg", ".jpeg", ".gif", ".webp", ".mp4", ".pdf", ".docx", ".pptx", ".xlsx",
)  # fmt: skip
JUNK = (
    "*.log", "*.out", "*.err", "*.o", "*.a", "*.so", "*.dylib", "*.mod", "*.smod",
    "*.x", "*.pyc", "*.orig", "*.rej", "*.bak", "*.old", "*.tmp", "*.swp", "*~",
    "*.gcda", "*.gcno", "fort.[0-9]*", "core.[0-9]*", ".DS_Store", "slurm-*",
    "build_output*", "times_lost.dat", "confined_fraction.dat", "results.nc",
)  # fmt: skip

# path glob (matches one directory level per component): (largest size, reason)
ALLOWED = {
    "src/generated/*": (700 * KB, "kernels generated from gen/"),
    "concept/fo_gc_derivations/D_canonical_switch/generated/*": (
        300 * KB,
        "generated kernels",
    ),
    "test/tests/CMakeLists.txt": (150 * KB, "test list"),
    "test/tests/data/tok2vol_sheet.h5": (90 * KB, "small synthetic fixture"),
    "test/golden_record_sanity/*/*/*": (5 * KB, "input of the comparison's own test"),
    "docs/input-reference.json": (100 * KB, "source of the input reference"),
    "docs/_static/figures/pipeline.svg": (20 * KB, "drawing"),
    "docs/_static/figures/data/front/losses.csv": (30 * KB, "data of the front figure"),
    "python/pysimple/data/energyslow_aver.dat": (25 * KB, "curve read by pysimple"),
    "concept/gc_higher_order/results/*": (65 * KB, "evidence cited by its README"),
    "concept/gc_symplectic_proof/results/energy/summary.json": (
        15 * KB,
        "evidence cited by its README",
    ),
    "concept/fo_gc_derivations/D_canonical_switch/results/native/*.json": (
        15 * KB,
        "evidence cited by its README",
    ),
    "concept/interface_candidates/results/*.json": (
        12 * KB,
        "evidence cited by its README",
    ),
    "concept/fo_gc_derivations/A_entry_frozen/EntryFrozenDraft.lean.txt": (
        11 * KB,
        "draft of a proof",
    ),
}


def matches(path, pattern):
    parts, globs = path.split("/"), pattern.split("/")
    return len(parts) == len(globs) and all(map(fnmatch.fnmatchcase, parts, globs))


def problem(path, size):
    """Reason why a file may not enter, or None."""
    name = path.rsplit("/", 1)[-1]
    limits = [limit for glob, (limit, _) in ALLOWED.items() if matches(path, glob)]
    if limits:
        limit = max(limits)
        return f"{size} bytes, allowed are {limit}" if size > limit else None
    if any(fnmatch.fnmatchcase(name, pattern) for pattern in JUNK):
        return "build product, log or run output"
    lower = name.lower()
    if lower.endswith(BINARY):
        return "binary data, image or archive"
    is_data = lower.endswith(TEXT_DATA) and name != "CMakeLists.txt"
    limit = MAX_DATA if is_data else MAX_FILE
    if size > limit:
        return (
            f"{size} bytes, the limit for {'data' if is_data else 'a file'} is {limit}"
        )
    return None


def check(files, max_total=MAX_TOTAL):
    failures = [f"{p}: {r}" for p, s in files for r in [problem(p, s)] if r]
    total = sum(size for _, size in files)
    if total > max_total:
        failures.append(f"all files: {total} bytes, the limit is {max_total}")
    return failures


def index_files():
    def git(*args, **kwargs):
        return subprocess.run(
            ["git", *args], stdout=subprocess.PIPE, check=True, **kwargs
        ).stdout

    root = git("rev-parse", "--show-toplevel").decode().strip()
    rows = [
        (header.split()[1], path.decode("utf-8", "surrogateescape"))
        for header, _, path in (
            row.partition(b"\t")
            for row in git("ls-files", "-sz", cwd=root).split(b"\0")
            if row
        )
        if not header.startswith(b"160000")
    ]
    sizes = git(
        "cat-file",
        "--batch-check=%(objectsize)",
        input=b"\n".join(oid for oid, _ in rows),
    ).split()
    return [(path, int(size)) for (_, path), size in zip(rows, sizes, strict=True)]


def main():
    failures = check(index_files())
    if failures:
        print("\n".join(failures), file=sys.stderr)
        print(
            "Do not commit data or run output. If a small file is needed as source, add it "
            "with its size and reason to ALLOWED in tools/check_repo_files.py.",
            file=sys.stderr,
        )
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
