#!/usr/bin/env python3
"""fpm.toml (used by fo and fpm) pins the dependencies of the CMake build."""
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
print("fpm.toml pins match cmake/dependency_versions.json")
