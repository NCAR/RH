#!/usr/bin/env python3
"""The version of the library through the bindings (Q-128): rh.version_number() is RH_VERSION of include/rh/rh.h,
rh.version() starts with MAJOR.MINOR.PATCH of the header, and the version of python/pyproject.toml is the same.
Needs the library (exit status 77 without)."""
import os
import re
import sys

import _common as common

a = common.arguments()
rh = common.import_rh()

header = open(os.path.join(a.src, "include", "rh", "rh.h")).read()
part = {k: int(re.search(rf"^#define RH_VERSION_{k}\s+(\d+)\s*$", header, re.M).group(1)) for k in ("MAJOR", "MINOR", "PATCH")}
text = "%d.%d.%d" % (part["MAJOR"], part["MINOR"], part["PATCH"])
number = part["MAJOR"] * 10000 + part["MINOR"] * 100 + part["PATCH"]
fails = []
if rh.version_number() != number:
    fails.append(f"version_number() {rh.version_number()}, header {number}")
v = rh.version()
if not (v == text or v.startswith(text + " (")):
    fails.append(f"version() {v!r}, header {text}")
toml = open(os.path.join(a.src, "python", "pyproject.toml")).read()
if not re.search(rf'^version = "{re.escape(text)}"$', toml, re.M):
    fails.append(f"python/pyproject.toml: version is not {text}")

if fails:
    print("\n".join("FAIL: " + f for f in fails))
    sys.exit(1)
print(f"version: {v}")
