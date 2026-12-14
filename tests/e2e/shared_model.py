#!/usr/bin/env python3
"""End-to-end test: two solvers on one model, different atmospheres, interleaved calls (Q-87 a).

usage: shared_model.py --sharedmodel PATH [--src DIR] [--work DIR]

The driver (src/geometry/plane1d/sharedmodel.c) builds one model and solves two atmospheres on it, FAL-C (82
depth points) and FAL-A (80), first one after the other and then in two states at once, calling the steps of
the two states alternately (set, set, init, init, solve, solve, synthesize, synthesize). It is a client of the
core only: the readers of rh_io and the library calls, no program layer but the command line, no file written.

 1. The interleaved solvers give the intensity, the mean intensity and the populations of the solo runs, to the bit.

Exit status 0 = pass.
"""
import os
import struct
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import execute, prepare
from rhtest.workdir import WorkDir

FIELD = "FALC_82_500G_45.B"
OTHER_ATMOS, OTHER_NDEP, OTHER_FIELD = "FALA_80", 80, "FALA_80_500G_45.B"
KURUCZ = "../../Atoms/Kurucz/gf06302_1564.kur"

a = parse(required=("sharedmodel",))
work = WorkDir(a.src, a.work)
ck = Checker()

d = prepare(work, "shared", "rhf1d", [("N_THREADS", "1"), ("PRINT_CPU", "FALSE"), ("KURUCZ_DATA", "kurucz.input")],
            copy=("atoms.input", "molecules.input", "ray.input", FIELD))
with open(os.path.join(d, "kurucz.input"), "w") as f:
    f.write(f"  {KURUCZ}\n")
with open(os.path.join(d, FIELD), "rb") as f:   # the constant field of the example on the 80 points of FAL-A
    data = f.read()
n = len(data) // 24
blocks = [struct.unpack(f">{n}d", data[8 * n * k:8 * n * (k + 1)]) for k in range(3)]
with open(os.path.join(d, OTHER_FIELD), "wb") as f:
    for b in blocks:
        f.write(struct.pack(f">{OTHER_NDEP}d", *([b[0]] * OTHER_NDEP)))
os.environ["RH_SHARED_ATMOS"] = f"../../Atmos/{OTHER_ATMOS}.atmos"
os.environ["RH_SHARED_STOKES"] = OTHER_FIELD

r = execute(a.sharedmodel, d)
lines = [l for l in r.stdout.split("\n") if l.startswith("sharedmodel:")]
ok = (r.returncode == 0 and sum("identical to the solo run" in l for l in lines) == 2)
ck.report(ok, "shared_model: two solvers on one model, interleaved: identical to their solo runs" if ok else
          f"shared_model: status {r.returncode}\n    " + "\n    ".join(lines or r.stdout.split("\n")[-12:]), "shared_model")
ck.finish("shared_model", work)
