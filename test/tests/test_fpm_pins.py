#!/usr/bin/env python3
"""fpm.toml (used by fo and fpm) and pyproject.toml pin the dependencies of the CMake build."""
import json
import re
import sys
from pathlib import Path

root = Path(sys.argv[1])
pins = json.loads((root / "cmake/dependency_versions.json").read_text())
fpm = (root / "fpm.toml").read_text()
for name in ("libneo", "fortio", "fortnum"):
    m = re.search(rf'^{name}\s*=\s*{{[^}}]*rev\s*=\s*"([0-9a-f]+)"', fpm, re.M)
    assert m, f"fpm.toml does not pin {name} to a revision"
    assert m.group(1) == pins[name], \
        f"fpm.toml pins {name} at {m.group(1)}, CMake at {pins[name]}"
m = re.search(r"libneo\.git@([0-9a-f]+)", (root / "pyproject.toml").read_text())
assert m, "pyproject.toml does not pin libneo to a revision"
assert m.group(1) == pins["libneo"], \
    f"pyproject.toml pins libneo at {m.group(1)}, CMake at {pins['libneo']}"
print("fpm.toml and pyproject.toml pins match cmake/dependency_versions.json")
