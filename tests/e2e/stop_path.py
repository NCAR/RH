#!/usr/bin/env python3
"""End-to-end test of the stop path (Q-52, docs/LIBRARY.md C11).

usage: stop_path.py --stoptest PATH [--src DIR] [--work DIR]

stoptest is rhf1d up to the end of Iterate with a poll function of its own
(src/geometry/plane1d/stoptest.c, set by RH_STOP_TEST), and writes only the
populations. Ca II (two PRD lines) with H_6 passive on FAL-C, as
solver_newton.py, for each solver (NG, FIXED_POINT, ANDERSON,
NEWTON_KRYLOV), K = 3:

 1. A stop at the K-th iteration boundary (RH_STOP_AT_BOUNDARY, what the
    file STOP_RH does) ends the iterations: Iterate returns RH_OK.
 2. RH_STOP_NOW at the M-th poll in a sweep after the K-th boundary (M = 1:
    before the first wavelength of the next sweep; M = 50: in the middle of
    it, with part of J already new) drops the sweep in flight: Iterate returns RH_E_STOPPED, recorded, and the
    populations are bit-identical to those of 1: the solver went back to
    its last completed iterate. For the solvers that evaluate G the mean
    intensity J (J.dat) too, as it is part of their iterate; for NG the
    iterate is the populations, and J is partly that of the dropped
    sweep.
 3. For the solvers that evaluate G, the same with RH_STOP_NOW at the
    first poll between evaluations of G.
 4. ANDERSON with 2 threads: 2 as with one (the thread of the first slice
    of wavelengths polls), and the populations of 1 and 2 bit-identical.
"""

import os
import re
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker, same_file
from rhtest.cli import parse
from rhtest.keywords import H6_CAII
from rhtest.run import execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("stoptest",))
work = WorkDir(a.src, a.work)
ck = Checker()

K = 3
# NG_DELAY and NG_PERIOD, which the G solvers refuse when set, are removed in
# case the keyword file sets them; PRD sub-iterations without Ng or early
# exit, as the G solvers require
MAP = [("NG_ORDER", "0"), ("NG_DELAY", None), ("NG_PERIOD", None),
       ("PRD_NG_ORDER", "0"), ("PRD_ITER_LIMIT", "0")]
SOLVERS = (("NG", [("SOLVER", "NG")], False),
           ("FIXED_POINT", MAP + [("SOLVER", "FIXED_POINT")], True),
           ("ANDERSON", MAP + [("SOLVER", "ANDERSON")], True),
           ("NEWTON_KRYLOV", MAP + [("SOLVER", "NEWTON_KRYLOV")], True))


def run(name, keywords, spec, threads=1):
    d = prepare(work, name, "rhf1d",
                [("ATMOS_FILE", "../../Atmos/FALC_82.atmos"),
                 ("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"),
                 ("PRD_N_MAX_ITER", "2"), ("PRD_ANGLE_DEP", "PRD_ANGLE_AVER"),
                 ("N_THREADS", str(threads)), ("PRINT_CPU", "FALSE"),
                 ("STARTING_J", "NEW_J"), ("KURUCZ_DATA", "none"),
                 ("SOLVE_NE", "NONE"), ("COLL_RELAX_NSTEP", "0"),
                 ("N_MAX_ITER", "40"), ("ITER_LIMIT", "1e-14")] + keywords, H6_CAII)
    os.environ["RH_STOP_TEST"] = spec
    r = execute(a.stoptest, d).require(ok=(0,))
    m = re.search(r"stoptest: Iterate returned (\S+);", r.stdout)
    return d, (m.group(1) if m else None), r.stdout


for label, keywords, g_solver in SOLVERS:
    db, sb, _ = run(f"{label}_boundary", keywords, f"boundary:{K}")
    ck.report(sb == "RH_OK", f"{label}: stop at boundary {K}: Iterate returned {sb}",
              f"{label} boundary")
    kinds = ("sweep:1", "sweep:50", "g:1") if g_solver else ("sweep:1", "sweep:50")
    for kind in kinds:
        dn, sn, out = run(f"{label}_{kind.replace(':', '')}", keywords,
                          f"{kind.split(':')[0]}:{K}:{kind.split(':')[1]}")
        recorded = "stoptest: recorded by" in out and "Stopped on request" in out
        files = ("pops.CA.out", "J.dat") if g_solver else ("pops.CA.out",)
        same = all(same_file(db, dn, f) for f in files)
        ck.report(sn == "RH_E_STOPPED" and recorded and same,
                  f"{label}: stop now ({kind}) after boundary {K}: Iterate returned {sn},"
                  f" {'recorded' if recorded else 'NOT RECORDED'}; {' and '.join(files)}"
                  f" {'bit-identical to' if same else 'DIFFER from'} the boundary stop",
                  f"{label} {kind}")

# --- 4. Two threads: the thread of the first slice polls
d1, s1, _ = run("ANDERSON_boundary_t2", SOLVERS[2][1], f"boundary:{K}", threads=2)
d2, s2, _ = run("ANDERSON_sweep_t2", SOLVERS[2][1], f"sweep:{K}:50", threads=2)
same = all(same_file(d1, d2, f) for f in ("pops.CA.out", "J.dat"))
ck.report(s1 == "RH_OK" and s2 == "RH_E_STOPPED" and same,
          f"ANDERSON, 2 threads: boundary {s1}, stop now in a sweep {s2}; pops.CA.out and"
          f" J.dat {'bit-identical' if same else 'DIFFER'}", "ANDERSON 2 threads")

ck.finish("stop_path", work)
