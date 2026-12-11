#!/usr/bin/env python3
"""End-to-end test of reusing a background (OLD_BACKGROUND, Q-75).

usage: background_reuse.py --rh PATH [--src DIR] [--work DIR] [-v]

A normal run writes background.dat and its index brs.out. A second run in
a directory that holds them, with OLD_BACKGROUND = TRUE, skips the
opacities and reads the records from the file (the store of the state
attaches it). Until Q-75 no test compared what it computes:

 1. float file (the default): spectrum.out of the second run equals the
    first's byte for byte, and background.dat and brs.out are not touched;
 2. double file (BACKGROUND_DOUBLE = TRUE, 8 bytes per value, recorded in
    brs.out): the same.

FAL-C, passive H only, 1 thread, 2 iterations.

Python 3 standard library only. Exit status 0 = pass.
"""
import hashlib
import os
import shutil
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import RAN, execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

KWS = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("N_THREADS", "1"),
       ("PRINT_CPU", "FALSE"), ("KURUCZ_DATA", "none"), ("N_MAX_ITER", "2")]
ATOMS = [("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS")]
FILES = ("background.dat", "brs.out")


def digest(path):
    with open(path, "rb") as f:
        return hashlib.sha1(f.read()).hexdigest()


def case(name, extra):
    first = execute(a.rhf1d, prepare(work, name + "_first", "rhf1d", KWS + extra, ATOMS,
                                     copy=("molecules.input", "ray.input")),
                    timeout=300).require(ok=RAN)
    d = prepare(work, name + "_reuse", "rhf1d", KWS + extra + [("OLD_BACKGROUND", "TRUE")], ATOMS,
                copy=("molecules.input", "ray.input"))
    for f in FILES:
        shutil.copy(os.path.join(first.dir, f), os.path.join(d, f))
    before = {f: (digest(os.path.join(d, f)), os.stat(os.path.join(d, f)).st_mtime_ns) for f in FILES}
    second = execute(a.rhf1d, d, timeout=300).require(ok=RAN)
    ck.check(second.returncode == first.returncode, f"{name}: same exit status",
             f"({second.returncode}, first {first.returncode})")
    ck.check(digest(os.path.join(second.dir, "spectrum.out")) ==
             digest(os.path.join(first.dir, "spectrum.out")),
             f"{name}: spectrum.out of the reusing run identical to the first run's")
    after = {f: (digest(os.path.join(d, f)), os.stat(os.path.join(d, f)).st_mtime_ns) for f in FILES}
    ck.check(after == before, f"{name}: background.dat and brs.out not rewritten")


case("float", [])
case("double", [("BACKGROUND_DOUBLE", "TRUE")])

ck.finish("background_reuse", work)
