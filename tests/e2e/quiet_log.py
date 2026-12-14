#!/usr/bin/env python3
"""End-to-end test: --quiet silences every message, also the fragments "<label> delta = ..." (Q-87 a).

usage: quiet_log.py --rh PATH [--src DIR] [--work DIR]

The change measures of the iteration were two direct fprintf(logFile) calls (MaxChange, and the damped PRD
rho of Redistribute) that ignored --quiet; they go through Log now. Ca II with PRD on FAL-C, three iterations,
SOLVER = NG (its populations are printed by MaxChange) and the default PRD_DAMPING of 0.7 (the damped branch of
Redistribute prints its own fragment):

 1. Without --quiet the log has the "delta =" fragments of the populations and of the PRD rho.
 2. With --quiet it has none, and no iteration message; the warning of the unconverged run is still given.

Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.keywords import H6_CAII
from rhtest.run import execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",))
work = WorkDir(a.src, a.work)
ck = Checker()


def run(name, args):
    d = prepare(work, name, "rhf1d",
                [("ATMOS_FILE", "../../Atmos/FALC_82.atmos"), ("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"),
                 ("NRAYS", "3"), ("N_MAX_ITER", "3"), ("PRD_N_MAX_ITER", "2"), ("PRD_ANGLE_DEP", "PRD_ANGLE_AVER"),
                 ("SOLVER", "NG"), ("N_THREADS", "1"), ("PRINT_CPU", "FALSE"), ("STARTING_J", "NEW_J"),
                 ("KURUCZ_DATA", "none"), ("SOLVE_NE", "NONE")], H6_CAII)
    r = execute(a.rhf1d, d, args=args)   # three iterations do not converge: exit status 1
    with open(os.path.join(d, "out.log"), errors="replace") as f:
        return r, f.read()


r, loud = run("loud", ())
r, quiet = run("quiet", ("--quiet",))
n_pops = sum(1 for l in loud.split("\n") if "delta =" in l and "PRD:" not in l)
n_prd = sum(1 for l in loud.split("\n") if "delta =" in l and "PRD:" in l)
ck.check(n_pops > 0 and n_prd > 0, "without --quiet: delta fragments of the populations and of the PRD rho",
         f"{n_pops} and {n_prd}")
ck.check("delta =" not in quiet and "Iteration" not in quiet, "with --quiet: no delta fragment, no iteration message",
         f"{quiet.count('delta =')} fragments left")
ck.check("NOT CONVERGED" in quiet, "with --quiet: the warning of the unconverged run is still given", "")
ck.finish("quiet_log", work)
