#!/usr/bin/env python3
"""End-to-end test of the Jgas row buffer across two solves (B-124).

usage: jgas_buffer.py --twosolves PATH [--src DIR] [--work DIR]

Hybrid PRD (PRD_ANGLE_APPROX) in an atmosphere with velocities adds each ray
to Jgas through a per-thread buffer of Nrow x Nspace doubles (addJgasRay).
With one thread the buffer of the calling thread survives from one solve to
the next, and it was regrown only when the row count grew, not Nspace: a
second solve of a larger atmosphere wrote past its end (heap-buffer-overflow
under AddressSanitizer, silent corruption otherwise).

twosolves (RH_TWO_SOLVES=other) solves FALC_v10 (tests/atmos, 82 depths, with
velocities), then its refinement to 163 depths (linear in the depth index;
made here, with its hydrogen populations), both with hybrid PRD, one thread, two iterations each. The test
passes when both runs end and the log reports no problem; a build with
AddressSanitizer (-DRH_SANITIZE=address) is what makes the overflow visible.
Exit status 0 = pass.
"""
import os
import re
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.keywords import H6_CAII
from rhtest.run import execute, log_problem, prepare
from rhtest.workdir import WorkDir

NDEP1, NDEP2 = 82, 163
END = re.compile(r"^twosolves: run (\d): end, status (-?\d+)$")

# Sanitizers: exit with 99 when they report (their default, 1, is "not
# converged" for RH); no leak check, which is another test's business
os.environ["ASAN_OPTIONS"] = "detect_leaks=0:exitcode=99:halt_on_error=1"
os.environ["UBSAN_OPTIONS"] = "exitcode=99:halt_on_error=1:print_stacktrace=1"

a = parse(required=("twosolves",))
work = WorkDir(a.src, a.work)
ck = Checker()


def refine(src, dst):
    """The model src (82 depth rows of five columns, then 82 rows of the six
    hydrogen populations) on 2 N - 1 depths: the midpoints of the intervals,
    linear in the depth index (the electron density and the hydrogen
    populations as geometric means), into dst."""
    with open(src) as f:
        lines = f.read().split("\n")

    def block(ncol):
        rows = [i for i, l in enumerate(lines)
                if not l.lstrip().startswith("*") and len(l.split()) == ncol]
        if len(rows) != NDEP1 or rows[-1] - rows[0] != NDEP1 - 1:
            sys.exit(f"{src}: expected {NDEP1} consecutive rows of {ncol} columns, found {len(rows)}")
        return rows

    def refined(rows, geometric, fmt):
        v = [[float(x) for x in lines[i].split()] for i in rows]
        out = []
        for k in range(NDEP1 - 1):
            out.append(v[k])
            out.append([(x * y) ** 0.5 if k_geo else (x + y) / 2
                        for k_geo, x, y in zip(geometric, v[k], v[k + 1])])
        out.append(v[-1])
        assert len(out) == NDEP2
        return ["  " + "   ".join(fmt % x for x in r) for r in out]

    atm, hyd = block(5), block(6)
    ndep = [i for i, l in enumerate(lines) if l.strip() == str(NDEP1)]
    if len(ndep) != 1:
        sys.exit(f"{src}: the line with the number of depths was not found exactly once")
    new_atm = refined(atm, (False, False, True, False, False), "%.8E")
    new_hyd = refined(hyd, (True,) * 6, "%.4E")
    lines[ndep[0]] = f"  {NDEP2}"
    text = (lines[:atm[0]] + new_atm + lines[atm[-1] + 1:hyd[0]] + new_hyd + lines[hyd[-1] + 1:])
    with open(dst, "w") as f:
        f.write("\n".join(text))


first = os.path.join(a.src, "tests", "atmos", "FALC_v10.atmos")
d = prepare(work, "jgas_buffer", "rhf1d",
            [("ATMOS_FILE", first), ("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"),
             ("NRAYS", "3"), ("N_MAX_ITER", "2"), ("PRD_N_MAX_ITER", "2"),
             ("PRD_ANGLE_DEP", "PRD_ANGLE_APPROX"), ("N_THREADS", "1"),
             ("PRINT_CPU", "FALSE"), ("STARTING_J", "NEW_J"), ("KURUCZ_DATA", "none"),
             ("SOLVE_NE", "NONE")], H6_CAII)
second = os.path.join(d, "FALC_v10_163.atmos")
refine(first, second)
os.environ["RH_TWO_SOLVES"] = "other"
os.environ["RH_TWO_SOLVES_ATMOS"] = second
os.environ["RH_TWO_SOLVES_STOKES"] = "none"
os.environ["RH_TWO_SOLVES_WRITERS"] = "none"

r = execute(a.twosolves, d)
lines = r.stdout.split("\n")
ended = {int(m.group(1)): int(m.group(2)) for m in map(END.match, lines) if m}
ck.check(set(ended) == {1, 2}, "both solves ended", f"ended: {sorted(ended)}")
bad = [l for l in lines if re.search(r"Sanitizer|runtime error|FATAL|TERMINATING_ERROR", l)]
ck.check(not bad and r.returncode not in (99, 139, 134), f"no memory error (status {r.returncode})",
         "\n      ".join(bad[:6]) or "see " + d)
ck.finish("jgas_buffer", work)
