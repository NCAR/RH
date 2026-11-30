#!/usr/bin/env python3
"""End-to-end test of two solves in one process (Q-62; phase 4 of the
library track, docs/LIBRARY.md 6.3).

usage: two_solves.py --twosolves PATH --rhf1d PATH [--modes M[,M...]|all]
                     [--src DIR] [--work DIR]

twosolves (src/geometry/plane1d/twosolves.c) runs the rhf1d sequence twice
in one process; RH_TWO_SOLVES chooses what the second run reuses:

  fresh  a second RHState instance, the whole sequence again
  solve  the same instance and atmosphere: the solve again (initSolution,
         initScatter, Iterate, the final formal solution, the output)
  atmos  the same instance, the atmosphere read again and all that depends
         on it (MULTIatmos .. getProfiles), then the solve
  other  as atmos with another atmosphere (an inversion's next column)

It copies the files each run writes to run1/ and run2/ and prints the heap
in use after each run. The case is the 1-D example (examples/rhf1d: FAL-C;
Ca II active with PRD lines and eleven passive atoms; the molecules; the
Kurucz line list; a 500 G field with FIELD_FREE and the final formal
solution in full Stokes), with one thread, so that every file is
deterministic (background.dat and brs.out included), and PRINT_CPU = FALSE.
The reference is rhf1d in a directory of its own with the same input
(runs/ref; for other runs/ref_other: FALA_80, the other 1-D FAL model of
the same composition, with the example's constant field on its 80 depth
points; ATMOS_FILE and STOKES_INPUT replaced, everything else the same).

Each mode passes when the driver ends with status 0 or 1, having reported
both runs (a sanitizer error also ends it with status 1), and every file
the reference writes (all but out.log and time.out, which holds timings)
is in run2/ and identical byte for byte, and in run1/ against the FAL-C
reference (so the driver does what rhf1d does). In the mode solve the
files that Background writes and the PRD weight files (PRD_*.dat) are not
written again (the same atmosphere: its background and its redistribution
weights are kept): they are compared in run1/ only. The heap growth
from run 1 to run 2 is reported, not checked (zero growth is Q-68's).

On chrysalis 887f3bf only fresh passes: solve differs (rho_prd is kept
from the first solve), atmos and other stop in the second Background, which
finds the passive atoms the first one freed. ctest runs fresh; the other
modes run with --modes and join the ctest line as Q-64, Q-65 and Q-67 make
them pass.
"""

import os
import re
import struct
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker, same_file
from rhtest.cli import parse
from rhtest.run import RAN, execute, prepare
from rhtest.workdir import WorkDir

MODES = ("fresh", "solve", "atmos", "other")
# What Background writes (BACKGROUND_FILE and its record file, the analysis
# output of the metals and the molecules), not written again by a solve on
# the same atmosphere
BACKGROUND_FILES = ("background.dat", "brs.out", "metals.out", "molecules.out")
NOT_OUTPUT = ("out.log", "time.out")
OTHER_ATMOS, OTHER_NDEP = "FALA_80", 80
FIELD = "FALC_82_500G_45.B"
OTHER_FIELD = "FALA_80_500G_45.B"

argv = sys.argv[1:]
modes = ["fresh"]
if "--modes" in argv:
    i = argv.index("--modes")
    value = argv[i + 1] if i + 1 < len(argv) else ""
    modes = list(MODES) if value == "all" else value.split(",")
    del argv[i:i + 2]
    if not modes or any(m not in MODES for m in modes):
        sys.exit(f"--modes: a comma-separated list of {', '.join(MODES)}, or all")
a = parse(required=("twosolves", "rhf1d"), argv=argv)
work = WorkDir(a.src, a.work)
ck = Checker()

KEYWORDS = [("N_THREADS", "1"), ("PRINT_CPU", "FALSE")]
COPY = ("atoms.input", "molecules.input", "ray.input", "kurucz.input", FIELD)


def run_dir(name, extra=()):
    return prepare(work, name, "rhf1d", KEYWORDS + list(extra), copy=COPY)


def other_field(d):
    """The example's field (constant B, inclination and azimuth on the 82
    depth points of FAL-C, XDR doubles) on the 80 points of FALA_80."""
    with open(os.path.join(d, FIELD), "rb") as f:
        data = f.read()
    n = len(data) // 24
    blocks = [struct.unpack(f">{n}d", data[8 * n * k:8 * n * (k + 1)]) for k in range(3)]
    if any(len(set(b)) != 1 for b in blocks):
        sys.exit(f"{FIELD} is not constant: cannot carry it to {OTHER_ATMOS}")
    with open(os.path.join(d, OTHER_FIELD), "wb") as f:
        for b in blocks:
            f.write(struct.pack(f">{OTHER_NDEP}d", *([b[0]] * OTHER_NDEP)))


def outputs(d, before):
    return sorted(f for f in os.listdir(d)
                  if os.path.isfile(os.path.join(d, f)) and f not in before
                  and f not in NOT_OUTPUT)


def reference(name, extra=(), field=False):
    d = run_dir(name, extra)
    if field:
        other_field(d)
    before = set(os.listdir(d))
    execute(a.rhf1d, d).require(ok=RAN)
    return d, outputs(d, before)


def compare(ref, files, d, sub):
    """The files of ref against d/sub: (missing, differing)."""
    missing = [f for f in files if not os.path.exists(os.path.join(d, sub, f))]
    differ = [f for f in files if f not in missing
              and not same_file(ref, os.path.join(d, sub), f)]
    return missing, differ


ref, ref_files = reference("ref")
if "other" in modes:
    ref_other, ref_other_files = reference(
        "ref_other", [("ATMOS_FILE", f"../../Atmos/{OTHER_ATMOS}.atmos"),
                      ("STOKES_INPUT", OTHER_FIELD)], field=True)

for mode in modes:
    d = run_dir(mode)
    os.environ["RH_TWO_SOLVES"] = mode
    if mode == "other":
        other_field(d)
        os.environ["RH_TWO_SOLVES_ATMOS"] = f"../../Atmos/{OTHER_ATMOS}.atmos"
        os.environ["RH_TWO_SOLVES_STOKES"] = OTHER_FIELD
    r = execute(a.twosolves, d)
    heap = dict((int(n), int(b)) for n, b in
                re.findall(r"twosolves: run (\d): heap in use (\d+) bytes", r.stdout))
    growth = (f"heap in use after run 1 {heap[1]} bytes, after run 2 {heap[2]}"
              f" ({heap[2] - heap[1]:+d}; 0 under the sanitizers)") if len(heap) == 2 \
        else "heap not reported"
    # Ended: status 0 or 1 and the second run reported (a sanitizer error
    # ends the program with status 1 too, before the report)
    if r.returncode not in RAN or 2 not in heap:
        tail = "\n    ".join(r.stdout.splitlines()[-6:])
        status = (f"signal {-r.returncode}" if r.returncode is not None and r.returncode < 0
                  else f"status {r.returncode}")
        ck.report(False, f"{mode}: twosolves ended with {status}"
                         f" ({'run 1 done' if 1 in heap else 'in run 1'}"
                         f"{', in run 2' if 1 in heap and 2 not in heap else ''});"
                         f" end of out.log:\n    {tail}", mode)
        continue
    m1, d1 = compare(ref, ref_files, d, "run1")
    r2_ref, r2_files = (ref_other, ref_other_files) if mode == "other" else (ref, ref_files)
    if mode == "solve":
        r2_files = [f for f in r2_files
                    if f not in BACKGROUND_FILES and not f.startswith("PRD_")]
    m2, d2 = compare(r2_ref, r2_files, d, "run2")
    ok = not (m1 or d1 or m2 or d2)
    what = []
    for label, missing, differ in (("run 1", m1, d1), ("run 2", m2, d2)):
        if missing:
            what.append(f"{label}: missing {', '.join(missing)}")
        if differ:
            what.append(f"{label}: DIFFER {', '.join(differ)}")
    ck.report(ok, f"{mode}: status {r.returncode}; run 2 against a separate process"
                  f" ({len(r2_files)} files): "
                  + ("all identical" if ok else "; ".join(what))
                  + f"; {growth}", mode)

ck.finish("two_solves", work)
