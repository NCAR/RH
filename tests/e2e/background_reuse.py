#!/usr/bin/env python3
"""End-to-end test of reusing a background (OLD_BACKGROUND, Q-75).

usage: background_reuse.py --rh PATH [--src DIR] [--work DIR] [-v]

A run converted from a keyword file uses the file store
(storage.background.store = "file") and writes background.dat (its header
holds the layout; brs.out only with output.background). A second run in a
directory that holds the files, with OLD_BACKGROUND = TRUE (reuse = true),
skips the opacities and reads the records from the file (the store of the
state attaches it). Until Q-75 no test compared what it computes:

 1. float file (the default): the spectrum of result.h5 of the second run
    equals the first's to the bit, and background.dat (and brs.out, if
    written) is not touched;
 2. double file (BACKGROUND_DOUBLE = TRUE, 8 bytes per value, recorded in
    the header): the same.

FAL-C, passive H only, 1 thread, 2 iterations.

Exit status 0 = pass.
"""
import hashlib
import os
import shutil
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5out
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
FILES = ("background.dat", "brs.out")   # brs.out only if the run wrote it


def digest(path):
    with open(path, "rb") as f:
        return hashlib.sha1(f.read()).hexdigest()


def case(name, extra):
    first = execute(a.rhf1d, prepare(work, name + "_first", "rhf1d", KWS + extra, ATOMS,
                                     copy=("molecules.input", "ray.input")),
                    timeout=300).require(ok=RAN)
    d = prepare(work, name + "_reuse", "rhf1d", KWS + extra + [("OLD_BACKGROUND", "TRUE")], ATOMS,
                copy=("molecules.input", "ray.input"))
    files = [f for f in FILES if os.path.exists(os.path.join(first.dir, f))]
    ck.check("background.dat" in files, f"{name}: the first run wrote background.dat")
    for f in files:
        shutil.copy(os.path.join(first.dir, f), os.path.join(d, f))
    before = {f: (digest(os.path.join(d, f)), os.stat(os.path.join(d, f)).st_mtime_ns) for f in files}
    second = execute(a.rhf1d, d, timeout=300).require(ok=RAN)
    ck.check(second.returncode == first.returncode, f"{name}: same exit status",
             f"({second.returncode}, first {first.returncode})")
    ck.check(h5out.same_outputs(second.dir, first.dir, ["spectrum.out"]),
             f"{name}: spectrum of the reusing run identical to the first run's")
    after = {f: (digest(os.path.join(d, f)), os.stat(os.path.join(d, f)).st_mtime_ns) for f in files}
    ck.check(after == before, f"{name}: {' and '.join(files)} not rewritten")


case("float", [])
case("double", [("BACKGROUND_DOUBLE", "TRUE")])

ck.finish("background_reuse", work)
