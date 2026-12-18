#!/usr/bin/env python3
"""The ctypes mirror of the structs of <rh/rh.h> (python/rh/_capi.py) against the C compiler's layout (Q-90).

usage: test_layout.py --layout PATH [--src DIR]

PATH is the program built from tests/api/layout.c (only -I include, not linked with the library), which prints
the size of every struct and the offset and size of every member, the sizes of the enumerations and the values of
the constants. Every line is compared with the ctypes classes and the constants of rh._capi, and every field of
every ctypes class must have a line. Needs no numpy and no library. Exit status 0 = pass."""
import argparse
import ctypes
import os
import subprocess
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--layout", required=True)
ap.add_argument("--src", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
a = ap.parse_args()
sys.path.insert(0, os.path.join(a.src, "python"))
from rh import _capi  # noqa: E402  (does not load the library)

out = subprocess.run([a.layout], capture_output=True, text=True, check=True).stdout.splitlines()
bad = []
seen = set()
n = 0
for line in out:
    t = line.split()
    if t[0] == "enum":
        n += 1
        if int(t[2]) != ctypes.sizeof(ctypes.c_int):
            bad.append(f"enum {t[1]}: size {t[2]}, ctypes c_int {ctypes.sizeof(ctypes.c_int)}")
    elif t[0] == "const":
        n += 1
        got = getattr(_capi, t[1], None)
        if got != int(t[2]):
            bad.append(f"constant {t[1]}: C {t[2]}, python {got}")
        seen.add(t[1])
    elif t[1] == "size":
        n += 1
        cls = _capi.STRUCTS[t[0]]
        if ctypes.sizeof(cls) != int(t[2]):
            bad.append(f"sizeof({t[0]}): C {t[2]}, ctypes {ctypes.sizeof(cls)}")
        seen.add(t[0])
    else:
        n += 2
        sname, member = t[0].split(".")
        cls = _capi.STRUCTS[sname]
        py = _capi.RENAMED_MEMBERS.get((sname, member), member)
        field = getattr(cls, py, None)
        if field is None:
            bad.append(f"{t[0]}: no such member in ctypes")
            continue
        if field.offset != int(t[1]):
            bad.append(f"offsetof({t[0]}): C {t[1]}, ctypes {field.offset}")
        if field.size != int(t[2]):
            bad.append(f"sizeof({t[0]}): C {t[2]}, ctypes {field.size}")
        seen.add(t[0])

# the other direction: every ctypes member and struct is in the C output
for sname, cls in _capi.STRUCTS.items():
    if sname not in seen:
        bad.append(f"{sname} is not in the C output")
    for f in cls._fields_:
        c_name = next((k[1] for k, v in _capi.RENAMED_MEMBERS.items() if k[0] == sname and v == f[0]), f[0])
        if f"{sname}.{c_name}" not in seen:
            bad.append(f"{sname}.{c_name} is not in the C output")

# the prototypes of all the functions are all set, by the header's names (no library needed for the list)
header = open(os.path.join(a.src, "include", "rh", "rh.h")).read()
import re  # noqa: E402
in_header = sorted(set(re.findall(r"\b(rh_\w+)\s*\(", "\n".join(l for l in header.splitlines() if l.startswith("RH_API")))))
if in_header != sorted(_capi.FUNCTIONS):
    bad.append(f"functions: header {sorted(set(in_header) ^ set(_capi.FUNCTIONS))} differ from _capi.FUNCTIONS")

if bad:
    print("\n".join("FAIL: " + b for b in bad))
    sys.exit(1)
print(f"layout: {n} values compared, the mirror matches")
