#!/usr/bin/env python3
"""End-to-end test of the default solver (S-10, docs/SOLVER.md, Anderson as
the default solver).

usage: solver_default.py --rh PATH [--src DIR] [--work DIR]

Each program runs its shipped example (run/) for one or two iterations:
 1. rh (plane_1d), rh (plane_2d) and rh (plane_3d) iterate with ANDERSON when the keyword
    file does not set SOLVER, and say so (" -- SOLVER = ANDERSON (the
    default)"). All three extrapolate only the populations and rho
    (ANDERSON_EXTRAPOLATE = POPULATIONS_RHO, S-11, S-16); the banner marks it
    "(the default)". Without PRD lines (PRD_N_MAX_ITER = 0) the default of
    rh (plane_1d) and rh (plane_2d) runs as POPULATIONS without the warning
    that a keyword file setting POPULATIONS_RHO gets.
 2. A 1-D keyword file written for the old default (Ng keywords) with
    SOLVER = NG added runs, and the banner does not call NG the default.
    (Without SOLVER such a file stops at input with messages that name the
    default and SOLVER = NG as a fix: a check of the keyword reader of rh,
    which left with it, Q-122.)
Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.keywords import edit_file
from rhtest.run import copy_dir, execute, template
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d", "rhsc3d"))
work = WorkDir(a.src, a.work)
ck = Checker()


def run(name, program, rundir, keywords):
    """The shipped example of rundir, with keywords."""
    d = copy_dir(work, name, template(a.src, rundir))
    edit_file(os.path.join(d, "keyword.input"),
              [("N_THREADS", "1"), ("PRINT_CPU", "FALSE")] + keywords)
    return execute(program, d)


def report_run(label, ok, r):
    ck.report(ok, f"{label}: {'ok' if ok else 'FAILED'} (status {r.returncode})", label)


# --- 1. The default of each geometry
for name, program, rundir, want in (
        ("rh_1d", a.rhf1d, "rhf1d", "POPULATIONS_RHO"),
        ("rh_2d", a.rhsc2d, "rhsc2d", "POPULATIONS_RHO"),
        ("rh_3d", a.rhsc3d, "rhsc3d", "POPULATIONS_RHO")):
    r = run(f"default_{name}", program, rundir, [("N_MAX_ITER", "2")])
    ok = r.ran and ' -- solver.method = "anderson" (the default)\n' in r.stdout \
        and "-- Anderson: extrapolated" in r.stdout \
        and f'solver.anderson.extrapolate = "{want.lower()}" (the default):' in r.stdout
    report_run(f"{name} without SOLVER iterates with ANDERSON, {want} (the default)", ok, r)

# --- Without PRD lines: the default is silent, an explicit setting warns
WARN = 'solver.anderson.extrapolate = "populations_rho", but there are no PRD'
for gname, program, rundir in (("rh_1d", a.rhf1d, "rhf1d"), ("rh_2d", a.rhsc2d, "rhsc2d")):
    for label, extra, warn in (("default", [], False),
                               ("explicit", [("ANDERSON_EXTRAPOLATE", "POPULATIONS_RHO")], True)):
        r = run(f"noprd_{gname}_{label}", program, rundir, [("N_MAX_ITER", "2"), ("PRD_N_MAX_ITER", "0")] + extra)
        ok = r.ran and (WARN in r.stdout) == warn \
            and 'solver.anderson.extrapolate = "populations_rho"' in r.stdout
        report_run(f"{gname} without PRD lines, POPULATIONS_RHO {label}: "
                   f"{'warns' if warn else 'no warning'}", ok, r)

# --- 2. A keyword file written for the old default
OLD = [("NG_ORDER", "2"), ("NG_DELAY", "10"), ("NG_PERIOD", "3"),
       ("PRD_ITER_LIMIT", "1.0E-2")]
r = run("old_file_ng", a.rhf1d, "rhf1d", OLD + [("SOLVER", "NG"), ("N_MAX_ITER", "2")])
ok = r.ran and ' -- solver.method = "ng"\n' in r.stdout
report_run("rh (1-D), old keyword file with SOLVER = NG runs with NG", ok, r)

ck.finish("solver_default", work)
