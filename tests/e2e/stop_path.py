#!/usr/bin/env python3
"""End-to-end test of the stop path (Q-52, docs/LIBRARY.md C11).

usage: stop_path.py --stoptest PATH --rhconvert PATH [--src DIR] [--work DIR]

stoptest is rh (plane_1d) up to the end of Iterate with a poll function of its own
(src/geometry/plane1d/stoptest.c, set by RH_STOP_TEST), and writes the
populations and the spectrum (result.h5, state.h5: J, the populations) as Iterate left them. The
run is the TOML that rh-convert makes of the keyword file the test edits (the driver reads TOML only; the
file STOP_RH is replaced by the driver's poll). Ca II (two PRD
lines) with H_6 passive on FAL-C, as solver_newton.py, for each solver (NG,
FIXED_POINT, ANDERSON, NEWTON_KRYLOV), K = 3:

 1. A stop at the K-th iteration boundary (RH_STOP_AT_BOUNDARY, what the
    file STOP_RH does) ends the iterations: Iterate returns RH_OK.
 2. RH_STOP_NOW at the M-th poll in a sweep after the K-th boundary (M = 1:
    before the first wavelength of the next sweep; M = 50: in the middle of
    it, with part of J already new) drops the sweep in flight: Iterate
    returns RH_E_STOPPED, recorded, and the populations are bit-identical
    to those of 1: the solver went back to its last completed iterate. For
    the solvers that evaluate G the mean intensity J (J.dat) too, as it is
    part of their iterate; for NG the iterate is the populations, and J is
    partly that of the dropped sweep. Only these cases can see a missing
    step back to the iterate (M = 50 for FIXED_POINT, where the iterate
    and G's input are the same until the sweep has run); a stop before an
    evaluation of G (3) is dropped before G changes anything.
 3. For the solvers that evaluate G, the same with RH_STOP_NOW at the
    first poll between evaluations of G.
 4. The polls: a stop now at the M-th poll in a sweep comes M polls in a
    sweep after the boundary stop's count (and, for the G solvers, after
    the one between-G poll of the evaluation it stops in); a stop now at
    the M-th between-G poll comes M of those after it. For NG, which polls
    only in the formal solution of each iteration (not in the PRD sweeps of
    Redistribute), the count is (K - 1) Nspect + M.
 5. ANDERSON with a stop in a PRD sub-iteration sweep of G (M beyond the
    main sweep's Nspect polls): as 2.
 6. ANDERSON with 2 threads: 2 as with one (the thread of the first slice
    of wavelengths polls).
 7. NG with HYDROSTATIC = TRUE (H_6 and Ca II active, SOLVE_NE = ITERATION,
    the setup of hydrostatic_final.py): the formal solution is not polled,
    since a stop between iterations skips the last hydrostatic step on
    purpose (N-16); a stop now requested after the K-th boundary waits for
    the next one and stops there as a boundary stop: Iterate returns RH_OK
    with no poll in a sweep, and pops.H.out and pops.CA.out bit-identical
    to those of a stop at boundary K + 1.
"""

import os
import re
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5out
from rhtest.check import Checker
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
BASE = [("ATMOS_FILE", "../../Atmos/FALC_82.atmos"),
        ("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"),
        ("PRINT_CPU", "FALSE"), ("STARTING_J", "NEW_J"), ("KURUCZ_DATA", "none"),
        ("COLL_RELAX_NSTEP", "0"), ("N_MAX_ITER", "40"), ("ITER_LIMIT", "1e-14")]


class Run:
    def __init__(self, name, keywords, spec, atoms=H6_CAII, threads=1):
        self.dir = prepare(work, name, "rhf1d",
                           BASE + [("PRD_N_MAX_ITER", "2"),
                                   ("PRD_ANGLE_DEP", "PRD_ANGLE_AVER"),
                                   ("N_THREADS", str(threads))] + keywords, atoms)
        os.environ["RH_STOP_TEST"] = spec
        r = execute(a.stoptest, self.dir).require(ok=(0,))
        self.out = r.stdout
        m = re.search(r"stoptest: Iterate returned (\S+); polls: boundary (\d+), between G"
                      r" (\d+), in sweep (\d+); Nspect (\d+)", r.stdout)
        self.status = m.group(1) if m else None
        self.nb, self.ng, self.ns, self.nspect = map(int, m.groups()[1:]) if m else (-1,) * 4
        self.recorded = "stoptest: recorded by" in r.stdout and "Stopped on request" in r.stdout
        # the solve info (Q-87 a): outcome and niter; for a stop at a boundary, niter against the log's
        # "Stopped on request after N iterations"
        m = re.search(r"stoptest: solve info: outcome=(\w+) converged=(\d) niter=(\d+) change=(\S+)", r.stdout)
        self.info = (m.group(1), int(m.group(3)), m.group(4)) if m else None
        m = re.search(r"Stopped on request[^\n]* after (\d+) iterations", r.stdout)
        self.logged_niter = int(m.group(1)) if m else None


def same(r1, r2, files):
    return h5out.same_outputs(r1.dir, r2.dir, files)


def check_now(label, rb, rn, kind, m, files, g_solver):
    """A stop now (rn) against the boundary stop (rb) at the same K."""
    polls = (rn.ns == rb.ns + m and rn.ng == rb.ng + g_solver) if kind == "sweep" else \
            (rn.ng == rb.ng + m and rn.ns == rb.ns)
    eq = same(rb, rn, files)
    ck.report(rn.info is not None and rn.info[0] == "STOPPED" and rn.info[1] == rb.info[1],
              f"{label}: solve info after the stop now ({kind}:{K}:{m}): {rn.info}, after the boundary stop {rb.info}",
              f"{label} {kind}:{m} solve info")
    ck.report(rn.status == "RH_E_STOPPED" and rn.recorded and polls and eq,
              f"{label}: stop now ({kind}:{K}:{m}): Iterate returned {rn.status},"
              f" {'recorded' if rn.recorded else 'NOT RECORDED'}; polls in sweep {rn.ns}"
              f" (boundary stop {rb.ns}), between G {rn.ng} ({rb.ng})"
              f"{'' if polls else ' WRONG'}; {' and '.join(files)}"
              f" {'bit-identical to' if eq else 'DIFFER from'} the boundary stop",
              f"{label} {kind}:{m}")


for label, keywords, g_solver in SOLVERS:
    rb = Run(f"{label}_boundary", keywords, f"boundary:{K}")
    ck.report(rb.status == "RH_OK", f"{label}: stop at boundary {K}: Iterate returned {rb.status}",
              f"{label} boundary")
    # NEWTON_KRYLOV logs G evaluations, not iterations: only its outcome is checked against the log
    ck.report(rb.info is not None and rb.info[0] == "STOPPED" and (rb.logged_niter is None and label == "NEWTON_KRYLOV" or rb.info[1] == rb.logged_niter),
              f"{label}: solve info after the stop at boundary {K}: {rb.info}, the log says {rb.logged_niter} iterations",
              f"{label} solve info")
    files = ("pops.CA.out", "J.dat") if g_solver else ("pops.CA.out",)
    cases = [("sweep", 1), ("sweep", 50)] + ([("g", 1)] if g_solver else [])
    for kind, m in cases:
        rn = Run(f"{label}_{kind}{m}", keywords, f"{kind}:{K}:{m}")
        check_now(label, rb, rn, kind, m, files, g_solver)
        if label == "NG" and kind == "sweep":
            want = (K - 1) * rn.nspect + m
            ck.report(rn.ns == want, f"NG: polls in sweep {rn.ns}, (K - 1) Nspect + M = {want}"
                                     " (only the formal solution of each iteration)",
                      f"NG count {m}")
    if label == "ANDERSON":
        # --- 5. In a PRD sub-iteration sweep of G: beyond the main sweep
        for m in (rb.nspect + 50, 2 * rb.nspect + 126):
            rn = Run(f"{label}_prd{m}", keywords, f"sweep:{K}:{m}")
            check_now(f"{label} (PRD sub-iteration)", rb, rn, "sweep", m, files, g_solver)

# --- 6. Two threads: the thread of the first slice polls
anderson = SOLVERS[2][1]
r1 = Run("ANDERSON_boundary_t2", anderson, f"boundary:{K}", threads=2)
r2 = Run("ANDERSON_sweep_t2", anderson, f"sweep:{K}:50", threads=2)
eq = same(r1, r2, ("pops.CA.out", "J.dat"))
ck.report(r1.status == "RH_OK" and r2.status == "RH_E_STOPPED" and eq,
          f"ANDERSON, 2 threads: boundary {r1.status}, stop now in a sweep {r2.status};"
          f" pops.CA.out and J.dat {'bit-identical' if eq else 'DIFFER'}", "ANDERSON 2 threads")

# --- 7. NG with HYDROSTATIC: a stop now waits for the next boundary
HSE = [("SOLVER", "NG"), ("SOLVE_NE", "ITERATION"), ("HYDROSTATIC", "TRUE")]
H6_CAII_ACTIVE = [("../../Atoms/H_6.atom", "ACTIVE", "ZERO_RADIATION", "pops.H.out"),
                  ("../../Atoms/CaII.atom", "ACTIVE", "ZERO_RADIATION", "pops.CA.out")]
hb = Run("NG_HSE_boundary", HSE, f"boundary:{K + 1}", atoms=H6_CAII_ACTIVE)
hn = Run("NG_HSE_sweep", HSE, f"sweep:{K}:50", atoms=H6_CAII_ACTIVE)
eq = same(hb, hn, ("pops.H.out", "pops.CA.out"))
ck.report(hb.status == "RH_OK" and hn.status == "RH_OK" and hn.ns == 0 and hn.nb == K + 1 and eq,
          f"NG with HYDROSTATIC: stop now after boundary {K}: Iterate returned {hn.status}"
          f" at boundary {hn.nb}, polls in sweep {hn.ns}; pops.H.out and pops.CA.out"
          f" {'bit-identical to' if eq else 'DIFFER from'} a stop at boundary {K + 1}",
          "NG HYDROSTATIC")

ck.finish("stop_path", work)
