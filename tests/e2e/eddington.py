#!/usr/bin/env python3
"""End-to-end test of ANGLE_SET = SET_EDDINGTON, which is 1-D only (Q-41).

usage: eddington.py --rh PATH [--src DIR] [--work DIR] [-v]

SET_EDDINGTON is one ray at mu = 1/sqrt(3) with weight 1. The 2-D solver
of B-57, which solved each column on its own without horizontal transfer,
was retired in Q-41: a column of it is a 1-D run.

 1. rh (plane_1d) with SET_EDDINGTON converges (Ca II with PRD on FAL-C); NRAYS
    other than 1 is dropped by rh-convert with a warning (the TOML has
    angles.set = "eddington" and no n_rays).
 2. 2-D and 3-D: rh-convert of a keyword file with SET_EDDINGTON stops with status 70
    and a message that says SET_EDDINGTON is 1-D only; so do rh (plane_2d), rh (plane_3d)
    and the 2-D ray mode on a TOML with angles.set = "eddington" (made from the
    conversion with another set), at the TOML check, same text.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.keywords import H6_CAII
from rhtest.run import EXIT_FATAL, cli_geometry, convert_keywords, execute, prepare
import subprocess
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d"), optional=("rhsc3d", "solveray2d"),
          verbose=True, src_help="RH source tree (Atoms/, Atmos/, Molecules/, examples/)")
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

BASE = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("N_THREADS", "1"),
        ("PRINT_CPU", "FALSE"), ("STARTING_J", "NEW_J"), ("KURUCZ_DATA", "none"),
        ("SOLVE_NE", "NONE"), ("PRD_N_MAX_ITER", "2"), ("PRD_ANGLE_DEP", "PRD_ANGLE_AVER"),
        ("LAMBDA_REF", "500.0")]


def prep(name, geom, kws):
    return prepare(work, name, geom, BASE + kws, H6_CAII, copy=(),
                   required=("molecules.input", "ray.input"))


# 1: 1-D runs, NRAYS = 3 is set to 1 with a warning
d = prep("e1d", "rhf1d", [("ANGLE_SET", "SET_EDDINGTON"), ("NRAYS", "3"),
                          ("ITER_LIMIT", "1.0E-4"), ("N_MAX_ITER", "300"),
                          ("ATMOS_FILE", "../../Atmos/FALC_82.atmos")])
r = execute(a.rhf1d, d, timeout=300)
ck.check(r.returncode == 0 and "Converged in" in r.stdout, "1-D SET_EDDINGTON run converges",
         f"(status {r.returncode})")
with open(os.path.join(d, "convert.log")) as f:
    conv = " ".join(f.read().split())
with open(os.path.join(d, "run.toml")) as f:
    toml = f.read()
ck.check("Ignoring value of NRAYS in 1-D plane geometry when SET_EDDINGTON" in conv
         and 'set = "eddington"' in toml and "n_rays" not in toml.replace("# NRAYS", ""),
         "1-D SET_EDDINGTON: NRAYS = 3 dropped with a warning by rh-convert")

# 2: refused in 2-D and 3-D: by rh-convert (keyword file) and by rh (TOML)
MSG = "ANGLE_SET = SET_EDDINGTON is available in 1-D plane geometry only"
MSG_TOML = 'angles.set = "eddington" is available in 1-D plane geometry only'
refusals = [("rhsc2d", a.rhsc2d, "rhsc2d")]
if a.rhsc3d:
    refusals.append(("rhsc3d", a.rhsc3d, "rhsc3d"))
if a.solveray2d:
    refusals.append(("2-D solveray", a.solveray2d, "rhsc2d"))
for what, prog, geom in refusals:
    name = "refuse_" + what.replace(" ", "_")
    d = prep(name, geom, [("ANGLE_SET", "SET_EDDINGTON"), ("N_MAX_ITER", "2")])
    cmd = [prog.rhconvert, "--geometry=" + cli_geometry(prog)] + (["--mode=" + prog.mode] if prog.mode else [])
    c = subprocess.run(cmd + ["-i", "keyword.input", "-o", "run.toml"], cwd=d, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True, timeout=300)
    flat = " ".join(c.stdout.split())
    ck.check(c.returncode == EXIT_FATAL and MSG in flat and "readInput" in flat,
             f"SET_EDDINGTON refused by rh-convert: {what}", f"(status {c.returncode})")
    # the TOML twin: the conversion with another set, then the set changed
    d = prep(name + "_toml", geom, [("ANGLE_SET", "SET_VERTICAL"), ("N_MAX_ITER", "2")])
    convert_keywords(prog, d)
    path = os.path.join(d, "run.toml")
    with open(path) as f:
        text = f.read()
    assert text.count('set = "vertical"') == 1, text
    with open(path, "w") as f:
        f.write(text.replace('set = "vertical"', 'set = "eddington"'))
    r = execute(prog, d, ["-i", "run.toml"], timeout=300)
    ck.check(r.returncode == EXIT_FATAL and " ".join(MSG_TOML.split()) in " ".join(r.stdout.split()),
             f"angles.set = \"eddington\" refused by rh at input: {what}", f"(status {r.returncode})\n{r.tail(6)}")

ck.finish("eddington", work)
