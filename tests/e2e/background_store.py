#!/usr/bin/env python3
"""End-to-end test of the memory store of the background (Q-75 a2).

usage: background_store.py --rh PATH [--src DIR] [--work DIR] [-v]

The TOML front end keeps the background opacities in memory unless
storage.background.store = "file". The 1-D TOML twin of tests/rhtest/tomlcases.py
(the file store, as the keyword file has it) and the same run with the memory
store:

 1. N = 1: every file the file-store run writes is identical in the memory run,
    byte for byte, except background.dat and brs.out, which the memory run does
    not write; the log says the background is kept in memory;
 2. N = 3: the spectrum of the memory run equals the file run's within 1e-9
    (the order of the summation over wavelengths changes with the threads);
 3. chemistry.solve_ne = "iteration" (the background computed again at every
    iteration, in double): the same as 1;

The memory store has nothing to reuse: the TOML reader refuses reuse with it
(toml_errors).

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.compare import compare_dirs, compare_spectra
from rhtest.cli import parse
from rhtest.run import RAN, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

FILE_STORE = '[storage.background]\nstore = "file"\nfile = "background.dat"\n'
NOT_WRITTEN = ("background.dat", "brs.out")
EXCLUDE = ("log.log", "out.log", "time.out", "stats.toml", "run.toml")


def variants(*edits):
    """The twin with the edits applied to its TOML text."""
    def apply(text):
        for old, new in edits:
            assert old in text, old
            text = text.replace(old, new, 1)
        return text
    return dict(toml=apply)


def run(name, *edits):
    d = tomlcases.setup(work, name, "1d", "toml", variant=variants(*edits))
    r = execute(a.rhf1d, d, args=("-i", "run.toml"), timeout=600)
    ck.check(r.returncode in RAN, f"{name}: completes", f"(status {r.returncode})\n{r.tail(15)}")
    return d, r


def compare(label, base, cand):
    ok, summary, lines = compare_dirs(base, cand, exclude=EXCLUDE, allow_missing=NOT_WRITTEN)
    ck.check(ok, f"{label}: every file but background.dat and brs.out identical ({summary})", "\n".join(lines))
    ck.check(not any(os.path.exists(os.path.join(cand, f)) for f in NOT_WRITTEN),
             f"{label}: the memory run writes no background.dat and no brs.out")


MEMORY = (FILE_STORE, "")
THREADS = [("threads = 1", "threads = 3")]
ITERATION = [("[wavelengths]", '[chemistry]\nsolve_ne = "iteration"\n\n[wavelengths]')]

# 1
file1, _ = run("file_n1")
mem1, r = run("memory_n1", MEMORY)
compare("N=1", file1, mem1)
ck.check("Background opacities kept in memory" in r.stdout, "N=1: the log reports the memory store")

# 2
mem3, _ = run("memory_n3", MEMORY, *THREADS)
status, text = compare_spectra(os.path.join(file1, "spectrum.out"), os.path.join(mem3, "spectrum.out"), tol=1e-9)
ck.check(status == 0, "N=3: the spectrum of the memory run matches the file run's within 1e-9", text)

# 3
fileI, _ = run("file_iteration", *ITERATION)
memI, _ = run("memory_iteration", MEMORY, *ITERATION)
compare("solve_ne = iteration", fileI, memI)

ck.finish("background_store", work)
