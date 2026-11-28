#!/usr/bin/env python3
"""End-to-end test of a failure in the threads of the formal solution (Q-58).

usage: formal_failure.py --rhf1d PATH [--src DIR] [--work DIR] [-v]

With LIMIT_MEMORY the formal solution of each wavelength reads the J of the
previous sweep from J_FILE (readJlambda in Formal), and with N_THREADS > 1
it does so in the worker threads of solveSpectrum. A J file that is too
short (STARTING_J = OLD_J) makes that read fail: the worker records the
error and stops, the other workers stop at their next wavelength,
solveSpectrum returns the recorded error, and the program stops with its
message and status 70. With one thread and with two (the sequential and the
threaded path).

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

KWS = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("PRINT_CPU", "FALSE"),
       ("KURUCZ_DATA", "none"), ("N_MAX_ITER", "2"), ("N_MAX_SCATTER", "0"),
       ("SOLVER", "NG"), ("LIMIT_MEMORY", "TRUE"), ("STARTING_J", "OLD_J"),
       ("J_FILE", "J.dat")]
ATOMS = [("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS")]

for nthreads in (1, 2):
    name = f"threads_{nthreads}"
    d = prepare(work, name, "rhf1d", KWS + [("N_THREADS", str(nthreads))], ATOMS)
    with open(os.path.join(d, "J.dat"), "wb") as f:
        f.write(bytes(8))
    r = execute(a.rhf1d, d, timeout=300)
    flat = " ".join(r.stdout.split())
    ck.check(r.returncode == EXIT_FATAL and "readJlambda" in flat
             and "Error reading file: offset" in flat,
             f"{name}: a J file too short stops the run in the formal solution",
             f"(status {r.returncode})" if r.returncode != EXIT_FATAL else "")

ck.finish("formal_failure", work)
