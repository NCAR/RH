#!/usr/bin/env python3
"""End-to-end test of prd.rebuild_factor (F-31).

usage: prd_rebuild.py --rh PATH [--src DIR] [--work DIR] [-v]

With prd.angle_dependence = "full" a profile refresh (B-155) drops the redistribution weights of a PRD
line, and building them again costs seconds to minutes per line. prd.rebuild_factor c keeps them while
the damping has moved by no more than c times the change measure of the latest iteration. The case is
that of restart_files.py (FALC_82, Ca II active with PRD, three rays, three iterations) with
chemistry.solve_ne = "iteration", which makes the damping change from iteration to iteration. Two runs:

 1. prd.rebuild_factor = 0 (rebuild at every change, the behaviour before F-31) builds the weights
    more often than the default (1.0): the builds are counted in stats.toml (prd_weight_builds), the
    skipped refreshes in prd_weights_kept; the log says so ("PRD weights: N builds, M skipped");
 2. the intensity of the two runs agrees within 1e-4 (the damping of the weights that are kept is
    within c times the change of the iteration of the damping they were built for).

That c = 0 equals the code before F-31 bit for bit is shown by tests/run_tests.py --exact of a build
of this change against one of its base (the verify of the pull request), not here. A negative value
stops at readInput with status 70 and a message that names the key, in the TOML and in a keyword file (rh-convert).

Slow (angle-dependent PRD, a few minutes). Needs numpy and h5py (else status 77). Exit status 0 = pass.
"""
import os
import re
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

try:
    import h5py
    import numpy as np
except ImportError:
    print("SKIP: needs numpy and h5py")
    sys.exit(77)

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest import run
from rhtest.cli import parse
from rhtest.keywords import H6_CAII
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

TOL = 1e-4


def rep(old, new):
    def f(text):
        assert text.count(old) == 1, old
        return text.replace(old, new, 1)
    return f


# n_e is solved with the populations, so the damping of the Ca II lines (Stark) changes from iteration to iteration
FULL = [rep("n_rays = 5", "n_rays = 3"), rep('angle_dependence = "averaged"', 'angle_dependence = "full"'),
        rep("[wavelengths]", '[chemistry]\nsolve_ne = "iteration"\n\n[wavelengths]')]


def factor(c):
    """The edit that sets prd.rebuild_factor, none for the default"""
    if c is None:
        return []
    return [rep('angle_dependence = "full"', 'angle_dependence = "full"\nrebuild_factor = %s' % c)]


def solve(name, c):
    d = tomlcases.setup(work, name, "1d_nofield", "toml", edits=FULL + factor(c))
    r = run.execute(a.rhf1d, d, ["-i", "run.toml"])
    ck.check(r.ran, f"{name} ran", f"(status {r.returncode})\n{r.stdout[-500:]}")
    return d, r


def stat(d, key):
    with open(os.path.join(d, "stats.toml")) as f:
        m = re.search(r"^%s = (\S+)" % key, f.read(), re.M)
    return float(m.group(1)) if m else None


def spectrum(d):
    """All the floating-point datasets of result.h5 except the provenance, by name"""
    out = {}

    def visit(name, obj):
        if name.split("/")[0] != "provenance" and isinstance(obj, h5py.Dataset) and obj.dtype.kind == "f":
            out[name] = np.asarray(obj[()], dtype=float)
    with h5py.File(os.path.join(d, "result.h5"), "r") as f:
        f.visititems(visit)
    return out


always, r_always = solve("c0", 0)
default, r_default = solve("c_default", None)

n0, n1 = stat(always, "prd_weight_builds"), stat(default, "prd_weight_builds")
k0, k1 = stat(always, "prd_weights_kept"), stat(default, "prd_weights_kept")
ck.check(n0 is not None and n1 is not None and k0 is not None and k1 is not None, "stats.toml has the PRD weight counts")
if None not in (n0, n1, k0, k1):
    ck.check(k0 == 0, "rebuild_factor = 0 keeps no weights", f"(kept {k0:g})")
    ck.check(n1 < n0, "the default builds the weights less often than rebuild_factor = 0", f"({n1:g} and {n0:g} builds)")
    ck.check(k1 > 0, "the default keeps weights at some refreshes", f"(kept {k1:g})")
for r, c, n, k in ((r_always, "0", n0, k0), (r_default, "1", n1, k1)):
    if n is not None:
        line = "PRD weights: %d builds, %d skipped (PRD_REBUILD_FACTOR = %s)" % (n, k, c)
        ck.check(line in r.stdout, f"the log says: {line}")

s0, s1 = spectrum(always), spectrum(default)
ck.check(sorted(s0) == sorted(s1) and len(s0) > 0, "the two result.h5 have the same datasets")
worst, where = 0.0, None
for name in sorted(set(s0) & set(s1)):
    x, y = s0[name], s1[name]
    if x.shape != y.shape:
        continue
    big = np.abs(x) > 1e-30 * max(1.0, float(np.max(np.abs(x))))
    if not big.any():
        continue
    e = float(np.max(np.abs(x[big] - y[big]) / np.abs(x[big])))
    if e > worst:
        worst, where = e, name
ck.check(worst <= TOL, "the intensity of the default agrees with rebuild_factor = 0", f"(max relative difference {worst:.2e} in {where}, tol {TOL:g})")

# --- a negative value stops at readInput
d = tomlcases.setup(work, "negative", "1d_nofield", "toml", edits=FULL + factor(-1))
r = run.execute(a.rhf1d, d, ["-i", "run.toml"])
text = " ".join(r.stdout.split())
ck.check(r.returncode == run.EXIT_FATAL and "prd.rebuild_factor = -1 should be a finite number of at least 0" in text,
         "rebuild_factor = -1: status 70 and the message", f"(status {r.returncode})\n{r.stdout[-400:]}")

# --- and in a keyword file: rh-convert, which reads it, stops
d = run.prepare(work, "negative_keyword", "rhf1d", [("ATMOS_FILE", "../../Atmos/FALC_82.atmos"), ("N_MAX_ITER", "1"),
                                                    ("PRD_REBUILD_FACTOR", "-1")], H6_CAII)
r = subprocess.run([a.rhf1d.rhconvert, "--geometry=plane_1d", "-i", "keyword.input", "-o", "run.toml"], cwd=d,
                   stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
text = " ".join(r.stdout.split())
ck.check(r.returncode == run.EXIT_FATAL and "Value of PRD_REBUILD_FACTOR should be a finite number of at least 0, not -1" in text,
         "PRD_REBUILD_FACTOR = -1 in a keyword file: rh-convert stops (status 70) with the message",
         f"(status {r.returncode})\n{r.stdout[-400:]}")

ck.finish("prd_rebuild", work)
