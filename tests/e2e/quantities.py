#!/usr/bin/env python3
"""End-to-end test of the quantity reader and the comparison by value (Q-97) against the files
that the real writers produce.

usage: quantities.py --rh PATH [--src DIR] [--work DIR] [-v]

Runs `rh` (the TOML that rh-convert makes of keyword files, 1 thread, a few iterations) on small cases of the
test suite: 1-D with H and Ca II active, three passive atoms, molecules, and the opacity, rates, collision
rates and damping outputs switched on (the datasets that carry the most fields), 1-D with a magnetic field and
2-D. For each case, on the run directory:

 - rhtest.quantities.read_h5_run reads the HDF5 files and check_schema finds nothing wrong with names,
   dimensions, dtypes and units;
 - a second run of the same input compared with compare_dirs agrees;
 - copies of the first run with one change each fail and the failure names the quantity: one double of the
   populations (state.h5), one wavelength (result.h5), the sign of a zero (the flux: +0.0 against -0.0, which
   numpy's == would call equal).
(Q-122: the controls on the XDR files of a keyword run, and the reading of the XDR files by read_run_files, are
tested on synthetic files by unit_quantities; a keyword run of rh no longer exists in the suite.)

Needs numpy; exit status 77 (ctest: skipped) without it. Exit status 0 = pass."""
import os
import shutil
import sys

try:
    import numpy  # noqa: F401
except ImportError:
    print("numpy is not installed: skipped")
    sys.exit(77)

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import compare, quantities
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import RAN, copy_dir, execute, prepare, template
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

ATOMS = "../../Atoms/%s.atom"
ATOMS_1D = [(ATOMS % "H_6", "ACTIVE", "ZERO_RADIATION", "pops.H.out"),
            (ATOMS % "CaII", "ACTIVE", "ZERO_RADIATION", "pops.CA.out"),
            (ATOMS % "C", "PASSIVE", "LTE_POPULATIONS"), (ATOMS % "Fe", "PASSIVE", "LTE_POPULATIONS"),
            (ATOMS % "Mg", "PASSIVE", "LTE_POPULATIONS")]
KW = [("N_THREADS", "1"), ("N_MAX_ITER", "2"), ("PRINT_CPU", "FALSE"), ("KURUCZ_DATA", "none"),
      ("OPACITY_OUTPUT", "opacity.out"), ("RADRATE_OUTPUT", "radrate.out"),
      ("COLLRATE_OUTPUT", "collrate.out"), ("DAMPING_OUTPUT", "damping.out")]
NOFIELD = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none")]
EXCLUDE = ("out.log", "stats.toml", "time.txt", "run.toml", "convert.log", ".keyword.sha1")

CASES = [("1d_multi", "rhf1d", a.rhf1d, KW + NOFIELD, ATOMS_1D, True),
         ("1d_field", "rhf1d", a.rhf1d, KW, [(ATOMS % "H_6", "PASSIVE", "LTE_POPULATIONS")] + ATOMS_1D[1:3], False),
         ("2d", "rhsc2d", a.rhsc2d, KW, None, False)]
# 3-D is not run here (the smallest example takes 50 s at two iterations): the shapes of its files are checked on
# synthetic files by unit_quantities and on real runs by run_tests.py --exact-all --by-value


def make(name, geom, prog, pairs, atoms):
    t = template(a.src, geom)       # every file of the example but the ones prepare() writes
    copy = [f for f in sorted(os.listdir(t)) if os.path.isfile(os.path.join(t, f)) and not f.startswith(".")
            and f != "keyword.input" and not (atoms and f == "atoms.input")]
    d = prepare(work, name, geom, pairs, atoms, copy=copy)
    return execute(prog, d, timeout=600).require(ok=RAN).dir


def patch_h5(path, dataset, edit):
    """edit(ndarray) in place on the dataset of the HDF5 file path."""
    import h5py
    with h5py.File(path, "r+") as h:
        v = h[dataset][()]
        edit(v)
        h[dataset][...] = v


def modes(x, y):
    """(ok, lines) of compare_dirs of x against y in byte mode and by value."""
    return [compare.compare_dirs(x, y, exclude=EXCLUDE, by_value=bv) for bv in (False, True)]


for name, geom, prog, pairs, atoms, twice in CASES:
    A = make(name, geom, prog, pairs, atoms)
    qs, used = quantities.read_h5_run(A)
    ck.check(used >= {"result.h5", "state.h5"} and (name != "1d_multi" or "diagnostics.h5" in used),
             f"{name}: the HDF5 files of the run are read", f"({sorted(used)})")
    ck.check(len(qs) > 100, f"{name}: quantities read", "(%d)" % len(qs))
    # (an attribute has no units attribute of its own in the file: read_h5_run gives none, the schema has them)
    bad = [x for x in quantities.check_schema(qs) if "@" not in x.split(":")[0]]
    ck.check(not bad, f"{name}: names, dimensions, dtypes and units are the schema's", "\n   " + "\n   ".join(bad[:8]))
    if name == "1d_multi":
        for key in ("state/atoms/CA/n", "state/atoms/CA/Rij", "diagnostics/opacity/chi", "diagnostics/atoms/CA/C",
                    "diagnostics/atoms/CA/adamp", "state/radiation/J", "result/spectrum/I", "result/spectrum/flux"):
            ck.check(key in qs, f"{name}: {key} is written")
    B = make(name + "_again", geom, prog, pairs, atoms) if twice else copy_dir(work, name + "_copy", A)
    (ok0, s0, l0), (ok1, s1, l1) = modes(A, B)
    ck.check(ok0 and ok1, f"{name}: two runs of the same input agree, by value and by value of the quantities", f"{l0} {l1}")
    if name != "1d_multi":
        continue

    # --- the controls: one change each, the comparison fails and names the quantity ----------------------
    def control(what, dataset, edit, expect):
        d = copy_dir(work, "%s_%s" % (name, what), A)
        patch_h5(os.path.join(d, dataset.split("/")[0] + ".h5"), dataset.split("/", 1)[1], edit)
        (ok0, s0, l0), (ok1, s1, l1) = modes(A, d)
        ck.check(not ok1, f"{name}: {what}: the comparison by value fails", f"(value {ok1})")
        ck.check(any(expect in l for l in l1), f"{name}: {what}: it names {expect}", "\n   ".join(l1[:4]))

    def last_bit(v):
        v.reshape(-1).view("u8")[5] ^= 1

    control("one double of the populations", "state/atoms/CA/n", last_bit, "state/atoms/CA/n")
    control("one wavelength", "result/lambda", last_bit, "result/lambda")

    # a zero that changes sign: +0.0 in one copy, -0.0 in the other, in the first value of the flux
    zp = copy_dir(work, name + "_zero_plus", A)
    zm = copy_dir(work, name + "_zero_minus", A)
    patch_h5(os.path.join(zp, "result.h5"), "spectrum/flux", lambda v: v.reshape(-1).__setitem__(0, 0.0))
    patch_h5(os.path.join(zm, "result.h5"), "spectrum/flux", lambda v: v.reshape(-1).__setitem__(0, -0.0))
    (ok0, s0, l0), (ok1, s1, l1) = modes(zp, zm)
    ck.check(not ok1, f"{name}: +0.0 against -0.0 fails by value", f"(value {ok1})")
    ck.check(any("result/spectrum/flux" in l and "bitwise" in l for l in l1), f"{name}: the value mode names flux",
             "\n   ".join(l1[:4]))

ck.finish("quantities", work)
