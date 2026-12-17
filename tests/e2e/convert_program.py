#!/usr/bin/env python3
"""End-to-end smoke test of the program rh-convert (Q-116, Q-120): the keyword file to TOML, --to-state, --show-keywords.

usage: convert_program.py --rh PATH --rhconvert PATH [--src DIR] [--work DIR] [-v]

The 1-D keyword case (Ca II active) is run once with rh (which says that keyword files are deprecated). Then:
 1. The command line: --help and -h (usage, the three modes, exit 0), --version ("rh-convert (RH) ..."), a usage error
    (unknown option, --show-config and --convert, which are options of rh: 64), no --geometry (70, names it), --to-state
    with a TOML input (70).
 2. The conversion: `rh-convert --geometry=plane_1d` writes the TOML document to standard output and no file, and it is
    the document of `rh --convert` byte for byte (rh keeps --convert as a call into the same code); the document starts
    with the header and is read by `rh --show-config`; -o FILE writes it there and nothing to standard output; a failed
    conversion leaves no -o file.
 3. --show-keywords and -s print the keyword table (to the log, as rh did) and nothing else, in ray mode too, which needs
    no ray.input for it.
 4. --to-state=cs.h5 writes the document to standard output, cs.h5 and converted_result.h5 and nothing else, and J of the
    file is J.dat bit for bit (h5py and numpy needed, skipped without them); --to-state with --show-keywords is a usage error.
 5. The deprecation message (Q-120): the run of a keyword file with rh says in its log that keyword files are read for
    the last time and names rh-convert; the conversions and the run of the converted document do not say it.

Python 3 standard library only (h5py and numpy for the check of J, skipped without them). Exit status 0 = pass.
"""
import os
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import cli
from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, EXIT_USAGE, RAN, execute
from rhtest.workdir import WorkDir

try:
    import h5py
    import numpy
except ImportError:
    h5py = numpy = None

a = parse(required=("rhf1d", "rhconvert"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
GEOM = "--geometry=plane_1d"
MESSAGE = "keyword files are read for the last time"


def run(program, d, *args):
    r = subprocess.run(cli.argv(program, *args), cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, timeout=300)
    r.log = " ".join(r.stderr.split())[-600:]
    return r


def conv(d, *args):
    return run(a.rhconvert, d, *args)


# --- the keyword case, run once
d = tomlcases.setup(work, "first", "1d", "legacy")
r = execute(a.rhf1d, d, args=("-i", "keyword.input"), timeout=600)
ck.check(r.returncode in RAN, "the first run of the keyword file completes", f"(status {r.returncode})\n{r.tail(10)}")
ck.check(MESSAGE in r.stdout and "rh-convert" in r.stdout, "5: the run of a keyword file says that keyword files are deprecated",
         r.tail(10))
ck.check(r.returncode in (0, 1), "5: the message is not a problem of the run (exit status 0 or 1 as without it)")
before = set(os.listdir(d))

# --- 1. the command line
for opt in ("--help", "-h"):
    r = conv(d, opt)
    ck.check(r.returncode == 0 and all(s in r.stdout for s in ("Usage:", "--geometry=NAME", "--to-state", "--show-keywords", "--output=FILE")) and r.stderr == "",
             f"1: rh-convert {opt}: usage on stdout, exit 0", r.log)
r = conv(d, "--version")
ck.check(r.returncode == 0 and r.stdout.startswith("rh-convert (RH) "), "1: --version", r.stdout)
for label, args in (("an unknown option", ("--frobnicate",)), ("--show-config (an option of rh)", ("--show-config",)),
                    ("--convert (an option of rh)", ("--convert",)), ("--mode=gcheck", ("--mode=gcheck",)),
                    ("--force without --to-state", ("--force",))):
    r = conv(d, GEOM, *args)
    ck.check(r.returncode == EXIT_USAGE and "Try '" in r.stderr and r.stdout == "", f"1: {label}: usage error, exit 64", r.log)
r = conv(d)
ck.check(r.returncode == EXIT_FATAL and "--geometry" in r.stderr and r.stdout == "", "1: no --geometry: exit 70, the message names it", r.log)
r = conv(d, GEOM, "-i", "nonexistent.toml", "--to-state")
ck.check(r.returncode == EXIT_FATAL and "TOML" in r.stderr, "1: --to-state with a TOML input: exit 70", r.log)

# --- 2. the conversion
r = conv(d, GEOM)
ck.check(r.returncode == 0 and r.stdout.startswith("# RH configuration for"), "2: rh-convert writes the document to standard output",
         r.log)
ck.check(set(os.listdir(d)) == before, "2: and no file")
old = run(a.rhf1d, d, "--convert")
ck.check(old.returncode == 0 and old.stdout == r.stdout, "2: the document is that of rh --convert, byte for byte", old.log)
ck.check(MESSAGE not in old.stderr and MESSAGE not in r.stderr, "5: --convert says nothing of the deprecation")
with open(os.path.join(d, "converted.toml"), "w") as f:
    f.write(r.stdout)
shown = run(a.rhf1d, d, "-i", "converted.toml", "--show-config")
ck.check(shown.returncode == 0 and MESSAGE not in shown.stderr, "2: rh reads the document (--show-config)", shown.log)
r2 = conv(d, GEOM, "-o", "out.toml")
ck.check(r2.returncode == 0 and r2.stdout == "" and open(os.path.join(d, "out.toml")).read() == r.stdout,
         "2: -o FILE: the document is in the file, nothing on standard output", r2.log)
r3 = conv(d, GEOM, "-i", "missing.input", "-o", "bad.toml")
ck.check(r3.returncode == EXIT_FATAL and not os.path.exists(os.path.join(d, "bad.toml")),
         "2: a failed conversion leaves no output file", r3.log)
r4 = conv(d, "-i", "keyword.input", GEOM)
ck.check(r4.stdout == r.stdout, "2: the input file after the options: the same", r4.log)

# --- 3. --show-keywords
for opt in ("--show-keywords", "-s"):
    r = conv(d, GEOM, opt)
    ck.check(r.returncode == 0 and "ATMOS_FILE" in r.stderr and "KEYWORD" in r.stderr and r.stdout == "",
             f"3: {opt}: the keyword table, no conversion", r.log)
r = conv(d, GEOM, "--mode=ray", "-s")
ck.check(r.returncode == 0 and "ATMOS_FILE" in r.stderr, "3: ray mode: --show-keywords needs no ray.input", r.log)
r = conv(d, GEOM, "-s", "--to-state")
ck.check(r.returncode == EXIT_USAGE, "4: --to-state with --show-keywords: usage error, exit 64", r.log)

# --- 4. --to-state
r = conv(d, GEOM, "--to-state=cs.h5")
ck.check(r.returncode == 0 and '[restart]\nstate_file = "cs.h5"\nj = true' in r.stdout, "4: --to-state: the document restarts from cs.h5",
         r.log)
new = sorted(set(os.listdir(d)) - before - {"converted.toml", "out.toml"})
ck.check(new == ["converted_result.h5", "cs.h5"], "4: and cs.h5 and converted_result.h5 are the only new files", str(new))
if h5py is not None and "cs.h5" in new:
    with h5py.File(os.path.join(d, "cs.h5"), "r") as h:
        J = h["radiation/J"][...]
    raw = numpy.fromfile(os.path.join(d, "J.dat"), dtype=">f8" if sys.byteorder == "big" else "<f8")
    ck.check(J.size == raw.size and J.tobytes() == raw.tobytes(), "4: /radiation/J of cs.h5 is J.dat, bit for bit")
else:
    print("4: h5py or numpy not available, the check of J is skipped")
oldstate = run(a.rhf1d, d, "--convert", "-i", "keyword.input", "--to-state=cs2.h5")
ck.check(oldstate.returncode == 0 and os.path.exists(os.path.join(d, "cs2.h5")),
         "4: rh --convert --to-state still converts (the same code)", oldstate.log)
if h5py is not None and os.path.exists(os.path.join(d, "cs2.h5")):
    with h5py.File(os.path.join(d, "cs.h5"), "r") as h1, h5py.File(os.path.join(d, "cs2.h5"), "r") as h2:
        ck.check(numpy.array_equal(h1["radiation/J"][...], h2["radiation/J"][...]), "4: with the same J")

# --- 5. the converted document runs without the message
r = execute(a.rhf1d, d, args=("-i", "converted.toml"), timeout=600)
ck.check(r.returncode in RAN and MESSAGE not in r.stdout, "5: the run of the converted document does not say it", r.tail(5))

ck.finish("convert_program", work)
