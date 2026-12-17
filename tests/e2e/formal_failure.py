#!/usr/bin/env python3
"""End-to-end test of a truncated background file that is reused (Q-58, Q-76; Q-98).

usage: formal_failure.py --rh PATH [--src DIR] [--work DIR] [-v]

Q-58 tested a failure in the worker threads of the formal solution: it reads
its background opacities from the background file (readBackground in
Formal), and with N_THREADS > 1 it does so in the worker threads of
solveSpectrum. A keyword file converted to TOML uses the file store, whose
file has a header (Q-98) that says how long the file must be, so a file that
is cut short is found when the file is attached, before any formal solution:
the worker-thread path of the read failure cannot be reached this way any
more (the keyword-run trigger, a file without a header, is gone with the
keyword reader).

Run 1 (1 thread, NEW_J, 2 iterations) writes background.dat; its last record
is cut off. Run 2 reuses it (OLD_BACKGROUND = TRUE) with 1 and with 2
threads: the program stops at once with status 70 and a message that the
file is inconsistent, damaged or truncated.

(Until Q-76 the trigger was a J file that was too short, read in Formal
with LIMIT_MEMORY = TRUE, which is gone.)

Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import scratch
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
h = scratch.read_header(bg)
ck.check(h is not None and size == scratch.file_end(h) and size - h["headersize"] >= 2 * BLOCK
         and h["recsize"] == NSPACE * 4,
         "run 1 wrote a headed background.dat of whole blocks, more than one", f"({size} bytes)")
with open(bg, "rb") as f:
    data = f.read()

for nthreads in (1, 2):
    name = f"threads_{nthreads}"
    d = prepare(work, name, "rhf1d", KWS + [("N_THREADS", str(nthreads)), ("STARTING_J", "NEW_J"),
                                            ("OLD_BACKGROUND", "TRUE")], ATOMS, copy=COPY)
    with open(os.path.join(d, "background.dat"), "wb") as f:
        f.write(data[:size - NSPACE * 4])           # the last record of the file is gone
    r = execute(a.rhf1d, d, timeout=300)
    flat = " ".join(r.stdout.split())
    ck.check(r.returncode == EXIT_FATAL and "background.dat is inconsistent" in flat
             and "damaged or truncated" in flat,
             f"{name}: a background file too short stops the run at the attach",
             f"(status {r.returncode})" if r.returncode != EXIT_FATAL else "")

ck.finish("formal_failure", work)
