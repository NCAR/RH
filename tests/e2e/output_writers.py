#!/usr/bin/env python3
"""End-to-end test of the output writers of the program (Q-78).

usage: output_writers.py --twosolves PATH --rh PATH [--src DIR] [--work DIR] [-v]

The core writes no file of its own (Q-78 a): the writers are the program's
(rh_io), and metals.out and molecules.out, which Background wrote itself,
are written by a writer the program attaches (rhAttachAnalysisWriter).

 - a library client that attaches no writer and calls none (the driver
   twosolves with RH_TWO_SOLVES_WRITERS=none and the memory stores) leaves
   nothing in the run directory but its inputs and time.out (the file
   time.out is Q-79's): not metals.out, molecules.out, spectrum.out, J.dat,
   nor any of the files of the end of the run;
 - the same run with the writers writes them (the positive control);
 - writeJ (J.dat and J20.out, apart from writeSpectrum since Q-78 a) reports
   its errors as routine writeSpectrum, as before: a run whose J.dat is a
   directory stops with status 70 and "TERMINATING_ERROR in routine
   writeSpectrum", "Unable to open output file J.dat".

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest import run
from rhtest.cli import parse
from rhtest.workdir import WorkDir

a = parse(required=("twosolves", "rhf1d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

os.environ["RH_TWO_SOLVES"] = "solve"
os.environ["RH_TWO_SOLVES_STORE"] = "memory"


def produced(d):
    """The files of d that are not its inputs, with those of run1/ and run2/
    (the driver's copies of what each run wrote)."""
    out = set()
    for root, dirs, files in os.walk(d):
        for f in files:
            rel = os.path.relpath(os.path.join(root, f), d)
            if os.path.basename(rel) not in tomlcases.INPUT_FILES:
                out.add(rel)
    return out


def twosolves(name):
    d = tomlcases.setup(work, name, "1d_nofield", "legacy")
    r = run.execute(a.twosolves, d, [])
    ck.check(r.ran, f"{name}: twosolves ran", f"(status {r.returncode})\n{r.stdout[-600:]}")
    return d


os.environ["RH_TWO_SOLVES_WRITERS"] = "none"
d = twosolves("no_writers")
left = {f for f in produced(d) if os.path.basename(f) != "time.out"}
ck.check(not left, "a client with no writer attached leaves no output file (time.out apart)",
         "found: " + ", ".join(sorted(left)))

os.environ["RH_TWO_SOLVES_WRITERS"] = "all"
d = twosolves("writers")
there = produced(d)
want = {"metals.out", "molecules.out", "spectrum.out", "J.dat", "atmos.out", "input.out", "flux.out",
        "geometry.out", "atom.CA.out", "pops.CA.out", "opacity.out", "asrs.out"}
ck.check(want <= there, "the same run with the writers attached writes them",
         "missing: " + ", ".join(sorted(want - there)))

# --- writeJ keeps the routine name of its messages (a J.dat that cannot be opened)
d = tomlcases.setup(work, "j_is_dir", "1d_nofield", "legacy")
os.mkdir(os.path.join(d, "J.dat"))
r = run.execute(a.rhf1d, d, [])
text = " ".join(r.stdout.split())
ck.check(r.returncode == run.EXIT_FATAL and "TERMINATING_ERROR in routine writeSpectrum" in text
         and "Unable to open output file J.dat" in text,
         "a J.dat that cannot be opened stops the run in routine writeSpectrum (status 70)",
         f"(status {r.returncode})\n{r.stdout[-600:]}")
ck.finish("output_writers", work)
