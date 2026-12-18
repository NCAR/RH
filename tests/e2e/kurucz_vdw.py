#!/usr/bin/env python3
"""End-to-end test of the van der Waals broadening of Kurucz lines (B-107).

usage: kurucz_vdw.py --rh PATH [--src DIR] [--work DIR] [-v]

A line of a Kurucz list whose Gamma_vdW field is >= 20 gives a Barklem
cross section as sigma.alpha. Only the Barklem branch of readKuruczLines
uses it; when that is not taken and the Unsoeld routine returns early (a
level above the ionization limit, a stage out of range), no broadening was
set and RLKProfile read GvdWaals uninitialised (whatever realloc left on
the heap). The line has no van der Waals broadening then: GvdWaals = 0, with
one warning naming the line.

The list is one Fe I line with levels above the Fe I ionization limit and
Gamma_vdW = 250.25, at its line centre (LAMBDA_REF). The spectrum must be bit-identical when the heap is
filled with different bytes (MALLOC_PERTURB_ = 0 and 0xbd), the warning must
appear, and a line with a normal log Gamma_vdW (-7.59) must give no warning.

The runs are keyword files converted by rh-convert (the list file becomes
background.kurucz.line_lists); the spectrum is the one of result.h5.
Exit status 0 = pass.
"""
import hashlib
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5out
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_OK, execute_to_log, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

KWS = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("N_THREADS", "1"),
       ("PRINT_CPU", "FALSE"), ("N_MAX_ITER", "1"), ("N_MAX_SCATTER", "1"),
       ("KURUCZ_DATA", "kurucz.input"), ("LAMBDA_REF", "630.17")]
ATOMS = [("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS")]
# Fe I (26.00) 630.0 nm in air (630.17 nm in vacuum, as RH reports), both levels above the Fe I limit (63737 cm-1)
LINE = ("  630.0000  3.000 26.00   60000.000  2.0 xxxx          75873.01  2.0 yyyy"
        "        7.93 -5.43 {vdw} K94  0 0  0 0.000  0 0.000    0    0              0 0\n")
WARNING = "van der Waals broadening is zero"


def run(name, vdw, perturb):
    d = prepare(work, name, "rhf1d", KWS, ATOMS, copy=("molecules.input", "ray.input"))
    with open(os.path.join(d, "kurucz.input"), "w") as f:
        f.write("line.kur\n")
    with open(os.path.join(d, "line.kur"), "w") as f:
        f.write(LINE.format(vdw=vdw))
    env = dict(os.environ, MALLOC_PERTURB_=str(perturb))
    st = execute_to_log(a.rhf1d, d, env=env, time_file=None)
    log = open(os.path.join(d, "log.log"), errors="replace").read()
    spec = h5out.array(d, "result/spectrum/I").tobytes() if st == EXIT_OK else b""
    return st, " ".join(log.split()), hashlib.sha1(spec).hexdigest()


r0 = run("abo_p0", "250.25", 0)
r1 = run("abo_pbd", "250.25", 0xbd)
ck.check(r0[0] == EXIT_OK and r1[0] == EXIT_OK, "sigma.alpha above the Unsoeld range: runs",
         f"(status {r0[0]}, {r1[0]})")
ck.check(r0[2] == r1[2], "spectrum identical for MALLOC_PERTURB_ = 0 and 0xbd",
         f"({r0[2][:10]} vs {r1[2][:10]})")
ck.check(WARNING in r0[1] and "FE" in r0[1] and "630.17" in r0[1],
         "warning names the line and says the broadening is zero")
ck.check(r0[1].count(WARNING) == 1, "one warning")

c = run("ctrl", "-7.59", 0)
ck.check(c[0] == EXIT_OK and WARNING not in c[1], "normal log Gamma_vdW: no warning")

ck.finish("kurucz_vdw", work)
