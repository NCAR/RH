#!/usr/bin/env python3
"""End-to-end test of the memory stores of the background (Q-75 a2) and of the
PRD weights (Q-76 b).

usage: background_store.py --rh PATH [--src DIR] [--work DIR] [-v]

The TOML front end keeps the background opacities in memory unless
storage.background.store = "file", and the PRD weights unless
storage.prd_weights.store = "file". The 1-D TOML twin of tests/rhtest/tomlcases.py
(the file stores, as the keyword file has them) and the same run with the memory
stores:

 1. N = 1: every file the file-store run writes is identical in the memory run,
    byte for byte, except background.dat, brs.out and PRD_*.dat, which the memory
    run does not write; the log says the background and the PRD weights are kept
    in memory; and with only one of the two in memory (each way), the same, with
    the other's files written;
 2. N = 3: the spectrum of the memory run equals the file run's within 1e-9
    (the order of the summation over wavelengths changes with the threads);
 3. chemistry.solve_ne = "iteration" (the background computed again at every
    iteration, in double): the same as 1;

The memory store has nothing to reuse: the TOML reader refuses reuse with it
(toml_errors).

Python 3 standard library only. Exit status 0 = pass.
"""
import glob
import os
import re
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.compare import compare_dirs
from rhtest.cli import parse
from rhtest.run import RAN, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

FILE_STORE = '[storage.background]\nstore = "file"\nfile = "background.dat"\n'
PRD_STORE = '[storage.prd_weights]\nstore = "file"\n'
IMU_STORE = '[storage.imu]\nstore = "file"\n'
NOT_WRITTEN = ("background.dat", "brs.out", "PRD_*.dat", "Imu.dat")
# diagnostics.h5: holds the background opacities of background = true, which the memory twin does not write
EXCLUDE = ("log.log", "out.log", "stats.toml", "run.toml", "diagnostics.h5")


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


def compare(label, base, cand, not_written=NOT_WRITTEN):
    ok, summary, lines = compare_dirs(base, cand, exclude=EXCLUDE, allow_missing=not_written,
                                      required=("result.h5",))
    ck.check(ok, f"{label}: every file but {', '.join(not_written)} identical ({summary})", "\n".join(lines))
    ck.check(not any(glob.glob(os.path.join(cand, f)) for f in not_written),
             f"{label}: the memory run writes no {' and no '.join(not_written)}")


# background = true of the twin asks, since Q-78 c, for the copy of the index also with the memory
# store (output_writers tests that); these runs are of the stores, so it is taken out
NO_BRS = ("background = true\n", "")
MEMORY = (FILE_STORE, ""), (PRD_STORE, ""), (IMU_STORE, ""), NO_BRS
THREADS = [("threads = 1", "threads = 3")]
ITERATION = [("[wavelengths]", '[chemistry]\nsolve_ne = "iteration"\n\n[wavelengths]')]

# 1
file1, _ = run("file_n1")
mem1, r = run("memory_n1", *MEMORY)
compare("N=1", file1, mem1)
ck.check("Background opacities kept in memory" in r.stdout, "N=1: the log reports the memory store")
ck.check(re.search(r"PRD weights of CA 3-0 kept in memory: [0-9.]+ MB", r.stdout) is not None and
         re.search(r"PRD weights of CA 4-0 kept in memory: [0-9.]+ MB", r.stdout) is not None,
         "N=1: the log reports the memory store of each PRD line, once", r.stdout[-300:])
ck.check(len(re.findall(r"PRD weights of CA 3-0 kept in memory", r.stdout)) == 1,
         "N=1: the size of a line's weights is printed once, not at every call")
bgonly, r = run("memory_background_only", MEMORY[0], NO_BRS)
compare("background only", file1, bgonly, ("background.dat", "brs.out"))
prdonly, r = run("memory_prd_only", MEMORY[1])
compare("PRD weights only", file1, prdonly, ("PRD_*.dat",))

# 2
mem3, _ = run("memory_n3", *MEMORY, *THREADS)
import h5py
import numpy as np
with h5py.File(os.path.join(file1, "result.h5")) as f1, h5py.File(os.path.join(mem3, "result.h5")) as f3:
    I1, I3 = f1["spectrum/I"][()], f3["spectrum/I"][()]
rel = float(np.max(np.abs(I3 - I1) / np.abs(I1)))
ck.check(I1.shape == I3.shape and rel <= 1e-9, "N=3: the spectrum of the memory run matches the file run's within 1e-9",
         f"largest relative difference {rel:.3e}")

# 3
fileI, _ = run("file_iteration", *ITERATION)
memI, _ = run("memory_iteration", *MEMORY, *ITERATION)
compare("solve_ne = iteration", fileI, memI)

ck.finish("background_store", work)
