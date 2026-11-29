#!/usr/bin/env python3
"""End-to-end test of a failure of a 2-D formal solver (Q-59).

usage: solver_failure_2d.py --rhsc2d PATH [--src DIR] [--work DIR] [-v]

The 2-D atmosphere reader accepts a THERMALIZED top boundary, which the
short-characteristic solvers do not have: the first downward ray of the
formal solution fails (Piecewise_Bezier3_2D, RH_E_DATA). The failure goes
through the geometry table's solve, Formal and, with N_THREADS > 1, the
worker threads of solveSpectrum: the program stops with exactly one
TERMINATING_ERROR, the solver's message, and status 70. With one thread
and with three (the sequential and the threaded path).

Before Q-59 every worker that reached the boundary printed the error before
exit ended the process (up to once per worker, a race against exit), so the
threaded case holds only from Q-59 on; the one-thread case also before.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import struct
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.keywords import H6_CAII
from rhtest.run import EXIT_FATAL, execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhsc2d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

THERMALIZED = 2  # enum boundval of src/geometry/cart2d/geometry.h
KWS = [("ATMOS_FILE", "thermalized_top.atmos"), ("STOKES_MODE", "NO_STOKES"),
       ("STOKES_INPUT", "none"), ("PRINT_CPU", "FALSE"), ("KURUCZ_DATA", "none"),
       ("N_MAX_ITER", "2"), ("SOLVER", "NG"), ("S_INTERPOLATION", "S_BEZIER3")]

with open(os.path.join(a.src, "Atmos", "FALC_03x82.atmos"), "rb") as f:
    atmos = bytearray(f.read())
# Nx, Nz, NHydr, the horizontal boundary, then the values at TOP and BOTTOM
assert struct.unpack(">5i", atmos[:20])[3] in (0, 1), "unexpected FALC_03x82.atmos header"
atmos[16:20] = struct.pack(">i", THERMALIZED)

for nthreads in (1, 3):
    name = f"threads_{nthreads}"
    d = prepare(work, name, "rhsc2d", KWS + [("N_THREADS", str(nthreads))], H6_CAII)
    with open(os.path.join(d, "thermalized_top.atmos"), "wb") as f:
        f.write(atmos)
    r = execute(a.rhsc2d, d, timeout=300)
    n = r.stdout.count("TERMINATING_ERROR")
    flat = " ".join(r.stdout.split())
    ck.check(r.returncode == EXIT_FATAL and n == 1
             and "TERMINATING_ERROR in routine Piecewise_Bezier3_2D" in flat
             and "Boundary condition THERMALIZED not implemented for TOP" in flat,
             f"{name}: a THERMALIZED top stops the run in the formal solution, once",
             f"(status {r.returncode}, {n} TERMINATING_ERROR)")

ck.finish("solver_failure_2d", work)
