#!/usr/bin/env python3
"""End-to-end test of a failure in the threads of the formal solution (Q-58, Q-76).

usage: formal_failure.py --rh PATH [--src DIR] [--work DIR] [-v]

The formal solution of each wavelength reads its background opacities from
the background file (readBackground in Formal), and with N_THREADS > 1 it
does so in the worker threads of solveSpectrum. Run 1 (1 thread, NEW_J, 2
iterations) writes background.dat; its last record is cut off (the file
then ends inside the block of the last wavelength, and the index brs.out
still points to it). Run 2 reuses it (OLD_BACKGROUND = TRUE): the reference
wavelength's block is intact, so convertScales reads it in the main
thread and the run goes on past it (the log shows the line that initScatter
prints after it); the read of the last wavelength then fails in a worker:
the worker records the error and stops, the other workers stop at their
next wavelength, solveSpectrum returns the recorded error, and the program
stops with its message and status 70. With one thread and with two (the
sequential and the threaded path).

(Until Q-76 the trigger was a J file that was too short, read in Formal
with LIMIT_MEMORY = TRUE, which is gone.)

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import shutil
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

KWS = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("PRINT_CPU", "FALSE"),
       ("KURUCZ_DATA", "none"), ("N_MAX_ITER", "2"), ("N_MAX_SCATTER", "0"),
       ("SOLVER", "NG"), ("WAVETABLE", "../../Atoms/wave_files/FeI_630_1564.wave")]
ATOMS = [("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS")]
COPY = ("molecules.input", "ray.input")
# The wavelength table (FeI_630_1564.wave, 630 nm and longer) puts wavelengths after the reference
# wavelength (500 nm), so that the last record of the file is not the reference wavelength's.
NSPACE = 82         # FAL-C of the example, a block is 3 records (chi, eta, sca) of Nspace floats
BLOCK = 3 * NSPACE * 4

first = execute(a.rhf1d, prepare(work, "first", "rhf1d", KWS + [("N_THREADS", "1"), ("STARTING_J", "NEW_J")],
                                 ATOMS, copy=COPY), timeout=300).require()
bg = os.path.join(first.dir, "background.dat")
size = os.path.getsize(bg)
ck.check(size >= 2 * BLOCK and size % BLOCK == 0, "run 1 wrote background.dat of whole blocks, more than one",
         f"({size} bytes)")
with open(bg, "rb") as f:
    data = f.read()

for nthreads in (1, 2):
    name = f"threads_{nthreads}"
    d = prepare(work, name, "rhf1d", KWS + [("N_THREADS", str(nthreads)), ("STARTING_J", "NEW_J"),
                                            ("OLD_BACKGROUND", "TRUE")], ATOMS, copy=COPY)
    shutil.copy(os.path.join(first.dir, "brs.out"), d)
    with open(os.path.join(d, "background.dat"), "wb") as f:
        f.write(data[:size - NSPACE * 4])           # the last record of the file is gone
    r = execute(a.rhf1d, d, timeout=300)
    flat = " ".join(r.stdout.split())
    ck.check(r.returncode == EXIT_FATAL and "readBackground" in flat and "Error reading file" in flat,
             f"{name}: a background file too short stops the run in the formal solution",
             f"(status {r.returncode})" if r.returncode != EXIT_FATAL else "")
    ck.check("initScatter: Lambda iterating background scattering" in flat,
             f"{name}: the failure comes after convertScales, from the workers")

ck.finish("formal_failure", work)
