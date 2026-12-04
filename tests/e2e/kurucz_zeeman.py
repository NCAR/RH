#!/usr/bin/env python3
"""End-to-end test of Kurucz background lines without Zeeman components (B-108).

usage: kurucz_zeeman.py --rhf1d PATH [--src DIR] [--work DIR] [-v]

A line of a Kurucz line list whose labels parse is polarizable. For
J = 0 -> 0 it has one Zeeman component of strength 0, and RLKZeeman divided
0 by 0 (a trapped invalid operation, SIGFPE; NaN without the trap); for
|dJ| = 2, e.g. the E2 lines of [O I], the Zeeman strength stopped the run
("Invalid dJ"). The atomic lines treat these as unpolarized
(zeemanPolarizable(), B-27), and now the Kurucz lines do too, with a warning
for each line. Fe I 630.25 nm, passive hydrogen only, FAL-C with a field,
STOKES_MODE = FULL_STOKES, five wavelengths across the line:

 1. J = 1 -> 2 (control): runs, no warning, V of the line is not zero.
 2. J = 0 -> 0: runs, one warning naming the line, Q = U = V = 0.
 3. J = 0 -> 2 and 4. J = 2 -> 0: the same.
 5. In 2-4 the intensity is that of an unpolarized (NO_STOKES) run with the
    same line list.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import struct
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker, maxabs, maxdiff
from rhtest.cli import parse
from rhtest.output import read_spectrum, read_stokes_spectrum
from rhtest.run import execute, fresh_dir, setup_dir
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

NRAYS = 5
LAMBDA0 = 1e7 / (45595.083 - 29732.734)               # nm, vacuum (630.42)
WAVES = [LAMBDA0 + 0.02 * (i - 2) for i in range(NRAYS)]

# Fe I 630.25 nm; the columns are those of Kurucz's format. The lower level is
# the one with the lower energy (29732.734), the second of the two J columns.
LINE = ("  630.2494 -1.131 26.00   45595.083 %4.1f s6D)5s e5D   29732.734 %4.1f "
        "5Dsp3P z5P  7.93 -5.43 -7.59K94  0 0  0 0.000  0 0.000    0    0"
        "              0 2487\n")
WARN = "has no Zeeman components"


def run(name, stokes, Jupper, Jlower):
    """rhf1d with one Kurucz line; returns the Result."""
    d = fresh_dir(work, name)
    with open(os.path.join(d, "line.kur"), "w") as f:
        f.write(LINE % (Jupper, Jlower))
    with open(os.path.join(d, "kurucz.input"), "w") as f:
        f.write("line.kur\n")
    with open(os.path.join(d, "wave.tab"), "wb") as f:
        f.write(struct.pack(f">i{NRAYS}d", NRAYS, *WAVES))
    pairs = [("STOKES_MODE", stokes),  ("N_MAX_ITER", "2"), ("N_THREADS", "1"),
             ("PRINT_CPU", "FALSE"), ("STARTING_J", "NEW_J"),
             ("WAVETABLE", "wave.tab"), ("KURUCZ_DATA", "kurucz.input"),
             ("NRAYS", str(NRAYS)), ("VACUUM_TO_AIR", "FALSE")]
    if stokes == "NO_STOKES":
        pairs.append(("STOKES_INPUT", "none"))
    setup_dir(d, a.src, "rhf1d", pairs, [("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS")],
              copy=("molecules.input", "ray.input", "FALC_82_500G_45.B"))
    return execute(a.rhf1d, d, timeout=600)


def stokes(r):
    return read_stokes_spectrum(os.path.join(r.dir, "spectrum.out"), NRAYS)[1]


ctrl = run("ctrl", "FULL_STOKES", 1.0, 2.0)
ck.check(ctrl.ran, "J = 1 -> 2 runs", f"(status {ctrl.returncode})")
if ctrl.ran:
    ck.check(WARN not in ctrl.stdout, "J = 1 -> 2: no warning")
    ck.check(maxabs(stokes(ctrl)[3]) > 1e-3 * maxabs(stokes(ctrl)[0]),
             "J = 1 -> 2: the line is polarized (V not zero)")

for name, Ju, Jl in (("J00", 0.0, 0.0), ("J02", 2.0, 0.0), ("J20", 0.0, 2.0)):
    r = run(name, "FULL_STOKES", Ju, Jl)
    ck.check(r.ran, f"{name}: runs", f"(status {r.returncode}); " + r.tail(6) if not r.ran else "")
    if not r.ran:
        continue
    ck.check(r.stdout.count(WARN) == 1 and f"{LAMBDA0:.4f} nm" in r.stdout,
             f"{name}: one warning, naming the line")
    sp = stokes(r)
    for i, s in enumerate("QUV"):
        ck.value(f"{name}: max|{s}| / max I", maxabs(sp[i + 1]) / maxabs(sp[0]), 0.0)
    un = run(name + "_unpol", "NO_STOKES", Ju, Jl)
    if un.ran:
        _, I = read_spectrum(os.path.join(un.dir, "spectrum.out"), NRAYS)
        ck.value(f"{name}: I against an unpolarized run", maxdiff(sp[0], I) / maxabs(I), 1e-12)
    else:
        ck.check(False, f"{name}: unpolarized run", f"(status {un.returncode})")

ck.finish("kurucz_zeeman", work)
