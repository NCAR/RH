#!/usr/bin/env python3
"""End-to-end test of the quantity reader and the comparison by value (Q-97) against the files
that the real writers produce.

usage: quantities.py --rh PATH [--src DIR] [--work DIR] [-v]

Runs `rh` (keyword files, 1 thread, a few iterations) on small cases of the test suite: 1-D with
H and Ca II active, three passive atoms, molecules, and the opacity, rates, collision rates and
damping outputs switched on (the files that carry the most fields), 1-D with a magnetic field
and 2-D. For each case, on the run directory:

 - rhtest.quantities.read_run_files reads the files (the ones the schema covers are all read) and
   check_schema finds nothing wrong with names, dimensions, dtypes and units;
 - a second run of the same input compared with compare_dirs, in byte mode and by value, agrees (both
   pass), and the value mode says it compared quantities;
 - copies of the first run with one change each fail in both modes, and in value mode the failure
   names the quantity: one double of the populations (pops.CA.out), one wavelength (spectrum.out),
   the sign of a zero (flux.out: +0.0 against -0.0, which numpy's == would call equal), an int that the
   reader used to drop (the Nlambda of a line in atom.CA.out), and the byte-order flag of input.out.

Needs numpy; exit status 77 (ctest: skipped) without it. Exit status 0 = pass."""
import os
import shutil
import struct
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
from rhtest.output import read_bytes, xdr_counted_string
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
EXCLUDE = ("out.log", "stats.toml", "time.txt")
MUST_READ = {"geometry.out", "input.out", "atmos.out", "spectrum.out", "flux.out", "J.dat", "molecules.out",
             "metals.out", "atom.CA.out", "pops.CA.out", "radrate.CA.out", "collrate.CA.out",
             "damping.CA.out", "opacity.out", "asrs.out"}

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


def patch(path, offset, data):
    raw = bytearray(read_bytes(path))
    raw[offset:offset + len(data)] = data
    with open(path, "wb") as f:
        f.write(raw)


def modes(x, y):
    """(ok, lines) of compare_dirs of x against y in byte mode and by value."""
    return [compare.compare_dirs(x, y, exclude=EXCLUDE, by_value=bv) for bv in (False, True)]


for name, geom, prog, pairs, atoms, twice in CASES:
    A = make(name, geom, prog, pairs, atoms)
    qs, used = quantities.read_run_files(A)
    unread = sorted(MUST_READ - used) if name == "1d_multi" else []
    ck.check(not unread, f"{name}: the reader reads the files of the writers", "not read: %s" % unread)
    ck.check(len(qs) > 100, f"{name}: quantities read", "(%d)" % len(qs))
    ck.check(not quantities.check_schema(qs), f"{name}: names, dimensions, dtypes and units are the schema's",
             "\n   " + "\n   ".join(quantities.check_schema(qs)[:8]))
    B = make(name + "_again", geom, prog, pairs, atoms) if twice else copy_dir(work, name + "_copy", A)
    (ok0, s0, l0), (ok1, s1, l1) = modes(A, B)
    ck.check(ok0 and ok1, f"{name}: two runs of the same input agree, in byte mode and by value", f"{l0} {l1}")
    ck.check("files by value" in s1 and "files by value" not in s0, f"{name}: the value mode compares quantities", s1)
    if name != "1d_multi":
        continue

    # --- the controls: one change each, both modes fail, the value mode names the quantity ----------
    def control(what, edit, expect):
        d = copy_dir(work, "%s_%s" % (name, what), A)
        edit(d)
        (ok0, s0, l0), (ok1, s1, l1) = modes(A, d)
        ck.check(not ok0 and not ok1, f"{name}: {what}: both modes fail", f"(byte {ok0}, value {ok1})")
        ck.check(any(expect in l for l in l1), f"{name}: {what}: the value mode names {expect}", "\n   ".join(l1[:4]))

    def pops(d):
        p = os.path.join(d, "pops.CA.out")
        _, off = xdr_counted_string(read_bytes(p), 0)
        patch(p, off + 8 + 8 * 5 + 7, b"\x01")          # a bit of one double of n

    def spectrum(d):
        patch(os.path.join(d, "spectrum.out"), 4 + 8 * 3 + 7, b"\x01")

    def atom_nlambda(d):
        p = os.path.join(d, "atom.CA.out")
        r = quantities._Reader(read_bytes(p), p)
        nlevel = int(r.ints(5)[1])
        r.doubles(2)
        for _ in range(nlevel):
            r.string()
        r.doubles(2 * nlevel)
        r.ints(nlevel)
        patch(p, r.off + 4 * 3 + 3, b"\x01")            # Nlambda of the first line record (the 4th int)

    def endian(d):
        patch(os.path.join(d, "input.out"), os.path.getsize(os.path.join(d, "input.out")) - 1, b"\x01")

    control("one double of the populations", pops, "state/atoms/CA/n")
    control("one wavelength", spectrum, "result/lambda")
    control("an int of atom.CA.out that was dropped", atom_nlambda, "state/atoms/CA/line_nlambda")
    control("the byte-order flag of input.out", endian, "xdr/input@big_endian")

    # a zero that changes sign: +0.0 in one copy, -0.0 in the other, in the first value of flux.out
    zp = copy_dir(work, name + "_zero_plus", A)
    zm = copy_dir(work, name + "_zero_minus", A)
    patch(os.path.join(zp, "flux.out"), 0, struct.pack(">d", 0.0))
    patch(os.path.join(zm, "flux.out"), 0, struct.pack(">d", -0.0))
    (ok0, s0, l0), (ok1, s1, l1) = modes(zp, zm)
    ck.check(not ok0 and not ok1, f"{name}: +0.0 against -0.0 fails in both modes", f"(byte {ok0}, value {ok1})")
    ck.check(any("result/spectrum/flux" in l and "bitwise" in l for l in l1), f"{name}: the value mode names flux",
             "\n   ".join(l1[:4]))

ck.finish("quantities", work)
