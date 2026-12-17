#!/usr/bin/env python3
"""End-to-end test of the layout check of a reused background (B-111).

usage: background_layout.py --rh PATH [--src DIR] [--work DIR] [-v]

The index brs.out of a keyword run's background.dat did not hold the number
of ray directions or whether the atmosphere was moving or polarized, and the
size of its record table gave the layout. The runs here are keyword files
converted by rh-convert (the file store: background.dat with a header that
holds the layout and hashes of what went into it, Q-98), so the layout is
checked from the header: a message "background.dat does not fit this run"
with the properties that differ. A static run, then a run that reuses its
background.dat (OLD_BACKGROUND = TRUE):

 1. with the same layout: spectrum.out identical to the first run's
    (background_reuse tests this too), the files untouched;
 2. moving atmosphere (V = 2 km/s, FAL-C): exit status 70 and the message
    naming the file and the property that differs; the file untouched;
 3. polarized (FULL_STOKES with a field): the same;
 4. a table too long for the run (the first run moving, the reuse static)
    is refused too;
 6. a moving first run reused by a polarized run (same Nrays, equal table
    length, which the size alone cannot tell) and the reverse: refused, the
    message names moving and Stokes with the values of the file and the run;
 8. a static run with NRAYS 3 reused by one with NRAYS 5: accepted (the
    layout of a static background does not depend on Nrays), the spectrum
    identical to a fresh NRAYS 5 run's; static ray mode on the main run's
    files works;
 5. ray mode in a moving (or polarized) atmosphere writes only background.ray,
    so OLD_BACKGROUND = TRUE there would pair the main run's background.dat
    with the ray file: refused at once with an input error saying so (exit
    status 70); without OLD_BACKGROUND the ray run completes and the main
    run's file is untouched.

(Dropped with the keyword reader: 7, the truncated brs.out that predates the
layout record, and the ray-mode "redo the main run" message for it; the TOML
run's file has no index to cut, a damaged file is in formal_failure.)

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
from rhtest.run import EXIT_FATAL, RAN, copy_dir, execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "solveray1d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

STATIC = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none")]
KWS = [("N_THREADS", "1"), ("PRINT_CPU", "FALSE"), ("KURUCZ_DATA", "none"), ("N_MAX_ITER", "2")]
POLARIZED = [("STOKES_MODE", "FULL_STOKES"), ("STOKES_INPUT", "FALC_82_500G_45.B")]
MOVING = [("ATMOS_FILE", "moving.atmos")]
ATOMS = [("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS")]
COPY = ("molecules.input", "ray.input", "FALC_82_500G_45.B")
FILES = ("background.dat",)
MESSAGE = "does not fit this run"


def digest(path):
    with open(path, "rb") as f:
        return hashlib.sha1(f.read()).hexdigest()


def ray_copy(name, source):
    """A copy of the run directory source for a ray-mode run: the run.toml of the main run is dropped, so that the
    keyword file is converted again in ray mode (the cache of rhtest.run.convert_keywords would also see the other
    mode; dropping the files keeps the listing of the copy that of a fresh run directory)."""
    d = copy_dir(work, name, source)
    for f in ("run.toml", ".keyword.sha1"):
        if os.path.exists(os.path.join(d, f)):
            os.remove(os.path.join(d, f))
    return d


def write_moving(d, vz):
    """FAL-C with the velocity column set to vz [km/s]."""
    out, ndep, row = [], None, 0
    for line in open(os.path.join(a.src, "Atmos", "FALC_82.atmos")).read().splitlines():
        w = line.split()
        if ndep is None or not w or line.lstrip().startswith("*") or row >= ndep:
            if ndep is None and w and not line.lstrip().startswith("*") and len(w) == 1:
                try:
                    ndep = int(w[0])
                except ValueError:
                    pass
            out.append(line)
            continue
        w[3] = f"{vz:.12E}"
        out.append("  " + "  ".join(w))
        row += 1
    assert row == 82
    with open(os.path.join(d, "moving.atmos"), "w") as f:
        f.write("\n".join(out) + "\n")


def main_run(name, extra):
    d = prepare(work, name, "rhf1d", KWS + extra, ATOMS, copy=COPY)
    if ("ATMOS_FILE", "moving.atmos") in extra:
        write_moving(d, 2.0)
    return execute(a.rhf1d, d, timeout=600).require(ok=RAN)


def reuse(name, first, extra):
    d = prepare(work, name, "rhf1d", KWS + extra + [("OLD_BACKGROUND", "TRUE")], ATOMS, copy=COPY)
    if ("ATMOS_FILE", "moving.atmos") in extra:
        write_moving(d, 2.0)
    for f in FILES:
        shutil.copy(os.path.join(first.dir, f), os.path.join(d, f))
    before = {f: digest(os.path.join(d, f)) for f in FILES}
    res = execute(a.rhf1d, d, timeout=600)
    return d, res, before


def refused(name, first, extra):
    d, res, before = reuse(name, first, extra)
    ck.check(res.returncode == EXIT_FATAL, f"{name}: fatal exit status", f"({res.returncode})")
    ck.check(MESSAGE in res.stdout and "background.dat" in res.stdout,
             f"{name}: the message names the file and says it differs",
             "" if MESSAGE in res.stdout else "\n" + res.tail())
    ck.check({f: digest(os.path.join(d, f)) for f in FILES} == before, f"{name}: files untouched")
    return res


static = main_run("static", STATIC)

# 1. same layout
d, res, before = reuse("same", static, STATIC)
ck.check(res.returncode in RAN, "same layout: accepted", f"({res.returncode})")
ck.check(h5out.same_outputs(d, static.dir, ["spectrum.out"]),
         "same layout: spectrum identical to the first run's")
ck.check({f: digest(os.path.join(d, f)) for f in FILES} == before, "same layout: files untouched")

# 2, 3: the reusing run needs a longer table
refused("moving", static, STATIC + MOVING)
refused("polarized", static, POLARIZED)

# 4: the table of the first run is longer
moving = main_run("moving_first", STATIC + MOVING)
refused("static_after_moving", moving, STATIC)

# 6: a moving background reused for a polarized run with the same Nrays (equal
# table length: the gap of the size check): refused, naming the properties
res = refused("moving_for_polarized", moving, POLARIZED)
ck.check("moving: the file has 1, this run 0" in res.stdout and "Stokes (polarized atmosphere): the file has 0, this run 1" in res.stdout,
         "moving for polarized: names moving and Stokes", "\n" + res.tail())
res = refused("polarized_for_moving", main_run("polarized_first0", POLARIZED), STATIC + MOVING)
ck.check("moving: the file has 0, this run 1" in res.stdout and "Stokes (polarized atmosphere): the file has 1, this run 0" in res.stdout,
         "polarized for moving: names moving and Stokes", "\n" + res.tail())

# 8: Nrays does not matter for a static, unpolarized background
r3 = main_run("nrays3", STATIC + [("NRAYS", "3")])
r5 = main_run("nrays5", STATIC + [("NRAYS", "5")])
d, res, before = reuse("nrays3_for_5", r3, STATIC + [("NRAYS", "5")])
ck.check(res.returncode in RAN, "NRAYS 3 reused for NRAYS 5: accepted", f"({res.returncode})\n" + res.tail())
ck.check(h5out.same_outputs(d, r5.dir, ["spectrum.out"]),
         "NRAYS 3 reused for NRAYS 5: spectrum identical to a fresh NRAYS 5 run's")
ck.check({f: digest(os.path.join(d, f)) for f in FILES} == before, "NRAYS 3 reused for NRAYS 5: files untouched")

# 8: static ray mode attaches the main run's index
d = ray_copy("ray_static", static.dir)
names = set(os.listdir(d))
res = execute(a.solveray1d, d, timeout=600)
ck.check(res.returncode == 0 and set(os.listdir(d)) - names,
         "ray static: completes on a current main run's index, writes its ray file", f"({res.returncode})\n" + res.tail())

# 5: ray mode, moving or polarized: no brs.out of its own, reuse refused
RAYMSG = "cannot be used in ray mode with a moving or polarized atmosphere"
for label, first in (("moving", moving), ("polarized", main_run("polarized_first", POLARIZED))):
    d = ray_copy(f"ray_{label}", first.dir)
    before = {f: digest(os.path.join(d, f)) for f in FILES}
    res = execute(a.solveray1d, d, timeout=600)
    ray_dir = d
    ck.check(res.returncode == 0 and os.path.exists(os.path.join(d, "background.ray")),
             f"ray {label}: completes without OLD_BACKGROUND, writes background.ray", f"({res.returncode})")
    ck.check({f: digest(os.path.join(d, f)) for f in FILES} == before, f"ray {label}: main run's files untouched")
    d = ray_copy(f"ray_{label}_reuse", ray_dir)    # with background.ray of the ray run
    with open(os.path.join(d, "keyword.input"), "a") as f:
        f.write("  OLD_BACKGROUND = TRUE\n")
    res = execute(a.solveray1d, d, timeout=600)
    ck.check(res.returncode == EXIT_FATAL, f"ray {label} with OLD_BACKGROUND: fatal exit status", f"({res.returncode})")
    ck.check(RAYMSG in res.stdout, f"ray {label} with OLD_BACKGROUND: the message says ray mode keeps no index",
             "" if RAYMSG in res.stdout else "\n" + res.tail())
    ck.check("another number of ray directions" not in res.stdout and "do not fit this run" not in res.stdout,
             f"ray {label} with OLD_BACKGROUND: not the size-check message")
    ck.check({f: digest(os.path.join(d, f)) for f in FILES} == before, f"ray {label} with OLD_BACKGROUND: files untouched")

ck.finish("background_layout", work)
