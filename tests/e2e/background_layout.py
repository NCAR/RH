#!/usr/bin/env python3
"""End-to-end test of the layout check of a reused background (B-111).

usage: background_layout.py --rh PATH [--src DIR] [--work DIR] [-v]

brs.out, the index of background.dat, holds Nspace, Nspect and the table of
record numbers, but not the number of ray directions or whether the
atmosphere was moving or polarized. The table has Nspect entries for a
static unpolarized run and 2 Nspect Nrays for a moving or polarized one, so
the size of brs.out gives the layout. A static run, then a run that reuses
its background.dat and brs.out (OLD_BACKGROUND = TRUE):

 1. with the same layout: spectrum.out identical to the first run's
    (background_reuse tests this too), the files untouched;
 2. moving atmosphere (V = 2 km/s, FAL-C): exit status 70 and the message of
    readBRS naming both files and the two table lengths, before any
    "Unknown format" of xdr_BRS; the files untouched;
 3. polarized (FULL_STOKES with a field): the same;
 4. a table too long for the run (the first run moving, the reuse static)
    is refused too;
 6. a moving first run reused by a polarized run (same Nrays, equal table
    length, which the size alone cannot tell) and the reverse: refused, the
    message names moving and Stokes with the values of the file and the run;
 7. a brs.out without the layout record (cut by 20 bytes: of M-1, or by 28:
    of before the format ints): refused, "predates the layout record";
 8. a static run with NRAYS 3 reused by one with NRAYS 5: accepted (the table
    has Nspect entries whatever Nrays is), spectrum.out byte-identical to a
    fresh NRAYS 5 run's; static ray mode on a current main run's index works,
    and on an index without the layout record stops with "redo the main run"
    (not the advice of OLD_BACKGROUND = FALSE, which does not apply there);
 5. ray mode in a moving (or polarized) atmosphere writes only background.ray,
    never a brs.out of its own, so OLD_BACKGROUND = TRUE there would pair the
    main run's brs.out with the ray file: refused at once with an input error
    saying so (exit status 70); without OLD_BACKGROUND the ray run completes
    and the main run's files are untouched.

FAL-C, passive H only, 1 thread, 2 iterations. Python 3 standard library only.
Exit status 0 = pass.
"""
import hashlib
import os
import shutil
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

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
FILES = ("background.dat", "brs.out")
MESSAGE = "do not fit this run"


def digest(path):
    with open(path, "rb") as f:
        return hashlib.sha1(f.read()).hexdigest()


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
    ck.check(MESSAGE in res.stdout and "brs.out" in res.stdout and "background.dat" in res.stdout,
             f"{name}: the message names both files and says they do not fit",
             "" if MESSAGE in res.stdout else "\n" + res.tail())
    ck.check("Unknown format" not in res.stdout, f"{name}: not the 'Unknown format' of xdr_BRS")
    ck.check({f: digest(os.path.join(d, f)) for f in FILES} == before, f"{name}: files untouched")
    return res


static = main_run("static", STATIC)

# 1. same layout
d, res, before = reuse("same", static, STATIC)
ck.check(res.returncode in RAN, "same layout: accepted", f"({res.returncode})")
ck.check(digest(os.path.join(d, "spectrum.out")) == digest(os.path.join(static.dir, "spectrum.out")),
         "same layout: spectrum.out identical to the first run's")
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
ck.check("moving: brs.out holds 1, this run has 0" in res.stdout and "Stokes (polarized atmosphere): brs.out holds 0, this run has 1" in res.stdout,
         "moving for polarized: names moving and Stokes", "\n" + res.tail())
res = refused("polarized_for_moving", main_run("polarized_first0", POLARIZED), STATIC + MOVING)
ck.check("moving: brs.out holds 0, this run has 1" in res.stdout and "Stokes (polarized atmosphere): brs.out holds 1, this run has 0" in res.stdout,
         "polarized for moving: names moving and Stokes", "\n" + res.tail())

# 7: an index of before the layout record (the last 20 bytes: M-1, the last 28:
# before the format ints) is refused with a message that says what to do
for label, cut in (("m1", 20), ("pre_m1", 28)):
    d, res, before = None, None, None
    d = prepare(work, f"old_{label}", "rhf1d", KWS + STATIC + [("OLD_BACKGROUND", "TRUE")], ATOMS, copy=COPY)
    for f in FILES:
        shutil.copy(os.path.join(static.dir, f), os.path.join(d, f))
    with open(os.path.join(d, "brs.out"), "rb") as f:
        data = f.read()
    with open(os.path.join(d, "brs.out"), "wb") as f:
        f.write(data[:-cut])
    before = {f: digest(os.path.join(d, f)) for f in FILES}
    res = execute(a.rhf1d, d, timeout=600)
    ck.check(res.returncode == EXIT_FATAL, f"older brs.out ({label}): fatal exit status", f"({res.returncode})")
    ck.check("predates the layout record" in res.stdout and "OLD_BACKGROUND = FALSE" in res.stdout,
             f"older brs.out ({label}): the message says it predates the layout record", "\n" + res.tail())
    ck.check({f: digest(os.path.join(d, f)) for f in FILES} == before, f"older brs.out ({label}): files untouched")

# 8: Nrays does not matter for a static, unpolarized background
r3 = main_run("nrays3", STATIC + [("NRAYS", "3")])
r5 = main_run("nrays5", STATIC + [("NRAYS", "5")])
d, res, before = reuse("nrays3_for_5", r3, STATIC + [("NRAYS", "5")])
ck.check(res.returncode in RAN, "NRAYS 3 reused for NRAYS 5: accepted", f"({res.returncode})\n" + res.tail())
ck.check(digest(os.path.join(d, "spectrum.out")) == digest(os.path.join(r5.dir, "spectrum.out")),
         "NRAYS 3 reused for NRAYS 5: spectrum.out identical to a fresh NRAYS 5 run's")
ck.check({f: digest(os.path.join(d, f)) for f in FILES} == before, "NRAYS 3 reused for NRAYS 5: files untouched")

# 8: static ray mode attaches the main run's index
d = copy_dir(work, "ray_static", static.dir)
names = set(os.listdir(d))
res = execute(a.solveray1d, d, timeout=600)
ck.check(res.returncode == 0 and set(os.listdir(d)) - names,
         "ray static: completes on a current main run's index, writes its ray file", f"({res.returncode})\n" + res.tail())
d = copy_dir(work, "ray_static_old", static.dir)
with open(os.path.join(d, "brs.out"), "rb") as f:
    data = f.read()
with open(os.path.join(d, "brs.out"), "wb") as f:
    f.write(data[:-20])
res = execute(a.solveray1d, d, timeout=600)
ck.check(res.returncode == EXIT_FATAL and "redo the main run" in res.stdout and "OLD_BACKGROUND" not in res.stdout,
         "ray static on an index without the layout record: 'redo the main run'", f"({res.returncode})\n" + res.tail())

# 5: ray mode, moving or polarized: no brs.out of its own, reuse refused
RAYMSG = "cannot be used in ray mode with a moving or polarized atmosphere"
for label, first in (("moving", moving), ("polarized", main_run("polarized_first", POLARIZED))):
    d = copy_dir(work, f"ray_{label}", first.dir)
    before = {f: digest(os.path.join(d, f)) for f in FILES}
    res = execute(a.solveray1d, d, timeout=600)
    ray_dir = d
    ck.check(res.returncode == 0 and os.path.exists(os.path.join(d, "background.ray")),
             f"ray {label}: completes without OLD_BACKGROUND, writes background.ray", f"({res.returncode})")
    ck.check({f: digest(os.path.join(d, f)) for f in FILES} == before, f"ray {label}: main run's files untouched")
    d = copy_dir(work, f"ray_{label}_reuse", ray_dir)    # with background.ray of the ray run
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
