#!/usr/bin/env python3
"""End-to-end test of the output writers of the program (Q-78).

usage: output_writers.py --rh PATH --twosolves PATH [--src DIR] [--work DIR] [-v]

The core writes no file of its own (Q-78 a): the writers are the program's
(rh_io), and metals.out and molecules.out, which Background wrote itself,
are written by a writer the program attaches (rhAttachAnalysisWriter).

 - a library client that attaches no writer and calls none (the driver
   twosolves with RH_TWO_SOLVES_WRITERS=none and the memory stores) leaves
   nothing in the run directory but its inputs: not metals.out,
   molecules.out, spectrum.out, J.dat, nor any of the files of the end of
   the run, nor time.out or stats.toml (Q-79: the statistics are kept in
   memory and the program writes them);
 - the same run with the writers writes them (the positive control);
 - writeJ (J.dat and J20.out, apart from writeSpectrum since Q-78 a) reports
   its errors as routine writeSpectrum, as before: a run whose J.dat is a
   directory stops with status 70 and "TERMINATING_ERROR in routine
   writeSpectrum", "Unable to open output file J.dat".

Q-78 c: outputs on request, in [output] dir (the TOML twin of the 1-D case, run by rh; a TOML run
writes the HDF5 files and no XDR file, Q-100):
 - dir = "out": every output file lands in out/ with the values of the run without a
   directory, inputs are read from the working directory, and the store scratch files
   (background.dat, PRD_*.dat) go to dir as well (storage.dir, which defaults to it, Q-98);
 - a dir that does not exist, is a file or cannot be written stops the run before anything
   is read or computed (status 70) with a text that names it (output.dir "nodir" does not
   exist / is not a directory / is not writable), and makes no directory;
 - output.j off: no /radiation/J in state.h5 (and the run does not need it);
 - metals and background on and off: the copy of the index brs.out in dir only when asked (the headed
   file store has none of its own); with the memory store background = true writes the index the file
   store writes, byte for byte;
 - ray mode (restart.state_file, no output.j) runs and writes its rays.h5.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5cmp, tomlcases
from rhtest.check import Checker
from rhtest import run
from rhtest.cli import parse
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "solveray1d", "twosolves"), verbose=True)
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
left = produced(d)
ck.check(not left, "a client with no writer attached leaves no output file",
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

# --- Q-78 c: [output] dir and the files on request (TOML twin of the 1-D case)
def rep(old, new):
    def f(text):
        assert text.count(old) == 1, old
        return text.replace(old, new, 1)
    return f


def toml_run(name, edits=(), mkdir=(), program=None):
    d = tomlcases.setup(work, name, "1d_nofield", "toml", edits=list(edits))
    for sub in mkdir:
        os.makedirs(os.path.join(d, sub))
    return d, run.execute(program or a.rhf1d, d, ["-i", "run.toml"])


def listing(d):
    return {f for f in os.listdir(d) if os.path.isfile(os.path.join(d, f))}


OUTPUTS = {"result.h5", "state.h5", "diagnostics.h5", "brs.out"}
SCRATCH = {"background.dat"}

ref, r = toml_run("c_ref")
ck.check(r.ran, "c: the run without a directory ran", f"(status {r.returncode})\n{r.stdout[-600:]}")
ck.check(OUTPUTS <= listing(ref), "c: the run without a directory writes the files",
         "missing: " + ", ".join(sorted(OUTPUTS - listing(ref))))

# dir = "out"
d, r = toml_run("c_dir", [rep("[output]\n", '[output]\ndir = "out"\n')], mkdir=["out"])
ck.check(r.ran, "c: dir = \"out\": the run ran", f"(status {r.returncode})\n{r.stdout[-600:]}")
inside, outside = listing(os.path.join(d, "out")), listing(d)
ck.check(OUTPUTS <= inside, "c: dir = \"out\": the output files are in out/", "missing: " + ", ".join(sorted(OUTPUTS - inside)))
here = (OUTPUTS - {"brs.out"}) & outside
ck.check(not here, "c: dir = \"out\": none of them in the working directory (brs.out is the file store's)",
         "found: " + ", ".join(sorted(here)))
ck.check("background.dat" in inside and "background.dat" not in outside and "time.out" not in outside,
         "c: dir = \"out\": the store files go to dir too (storage.dir defaults to it, Q-98), and there is no time.out")
def same_file(x, y):
    if x.endswith(".h5"):
        return h5cmp.same(x, y)
    return open(x, "rb").read() == open(y, "rb").read()


same = [f for f in sorted(OUTPUTS) if not (os.path.exists(os.path.join(ref, f)) and os.path.exists(os.path.join(d, "out", f)) and
                                           same_file(os.path.join(ref, f), os.path.join(d, "out", f)))]
ck.check(not same, "c: dir = \"out\": the files are those of the run without a directory", "differ: " + ", ".join(same))

# a directory that is not there, is a file, cannot be written: stopped before anything is computed
BAD_DIR = rep("[output]\n", '[output]\ndir = "nodir"\n')
d, r = toml_run("c_nodir", [BAD_DIR])
ck.check(r.returncode == 70 and 'output.dir "nodir" does not exist' in " ".join(r.stdout.split()),
         "c: a missing directory stops the run with its name (status 70)",
         f"(status {r.returncode})\n{r.stdout[-400:]}")
ck.check(not os.path.exists(os.path.join(d, "nodir")), "c: a missing directory is not made")
ck.check(not (listing(d) - tomlcases.INPUT_FILES),
         "c: a missing directory: nothing was computed or written", f"found {sorted(listing(d))}")


def file_dir(d):
    open(os.path.join(d, "nodir"), "w").close()


d = tomlcases.setup(work, "c_filedir", "1d_nofield", "toml", edits=[BAD_DIR])
file_dir(d)
r = run.execute(a.rhf1d, d, ["-i", "run.toml"])
ck.check(r.returncode == 70 and 'output.dir "nodir" is not a directory' in " ".join(r.stdout.split()),
         "c: a dir that is a file stops the run (status 70, \"is not a directory\")", f"(status {r.returncode})\n{r.stdout[-400:]}")
d = tomlcases.setup(work, "c_rodir", "1d_nofield", "toml", edits=[BAD_DIR])
os.mkdir(os.path.join(d, "nodir"), 0o555)
if os.access(os.path.join(d, "nodir"), os.W_OK):
    print("  (a read-only directory stays writable for this user: that case is skipped)")
else:
    r = run.execute(a.rhf1d, d, ["-i", "run.toml"])
    ck.check(r.returncode == 70 and 'output.dir "nodir" is not writable' in " ".join(r.stdout.split()),
             "c: a read-only dir stops the run (status 70, \"is not writable\")", f"(status {r.returncode})\n{r.stdout[-400:]}")
    ck.check(not (listing(d) - tomlcases.INPUT_FILES), "c: a read-only dir: nothing was computed or written",
             f"found {sorted(listing(d))}")

# no J
d, r = toml_run("c_noj", [rep('j = true\n', "")])
import h5py
with h5py.File(os.path.join(d, "state.h5")) as h:
    no_j = "radiation/J" not in h
ck.check(r.ran and no_j and "result.h5" in listing(d), "c: output.j off: no J in state.h5, the run ran",
         f"(status {r.returncode})\n{r.stdout[-400:]}")
mem = [rep('[storage.background]\nstore = "file"\nfile = "background.dat"\n', ""),
       rep('[storage.prd_weights]\nstore = "file"\n', ""), rep('[storage.imu]\nstore = "file"\n', "")]

# the analysis files off, on
d, r = toml_run("c_off", [rep("metals = true\nbackground = true\n", "")])
ck.check(r.ran and "brs.out" not in listing(d) and "result.h5" in listing(d),
         "c: metals and background off: no brs.out; the headed file store has none of its own (Q-98)",
         f"(status {r.returncode}) {sorted(listing(d))}")
d, r = toml_run("c_mem_off", mem + [rep("metals = true\nbackground = true\n", "")])
ck.check(r.ran and not ({"metals.out", "brs.out", "background.dat"} & listing(d)) and "result.h5" in listing(d),
         "c: memory store, nothing asked for: no analysis file, no brs.out", f"(status {r.returncode}) {sorted(listing(d))}")
d, r = toml_run("c_mem_on", mem + [rep("[output]\n", '[output]\ndir = "out"\n')], mkdir=["out"])
ck.check(r.ran and {"brs.out"} <= listing(os.path.join(d, "out")) and "brs.out" not in listing(d),
         "c: memory store, background = true: the index copy is in dir", f"(status {r.returncode}) {sorted(listing(os.path.join(d, 'out')))}")
ck.check(open(os.path.join(d, "out", "brs.out"), "rb").read() == open(os.path.join(ref, "brs.out"), "rb").read(),
         "c: the index copy of the memory store is the file store's brs.out, byte for byte")

# ray mode: restart.state_file, no output.j
main, r = toml_run("c_ray_main")
ray = tomlcases.setup(work, "c_ray", "1d_nofield", "toml", variant=tomlcases.restart("toml"), copy_from=main,
                      copy_names=("state.h5", "background.dat", "*.ray", "brs.out"),
                      edits=[rep('damping = true\nj = true\n', 'damping = true\n'), rep("[output]\n", '[ray]\nmuz = 0.5\n\n[output]\n')])
r = run.execute(a.solveray1d, ray, ["-i", "run.toml"])
ck.check(r.ran and "rays.h5" in listing(ray),
         "c: ray mode with restart.state_file and no output.j runs and writes its rays.h5",
         f"(status {r.returncode})\n{r.stdout[-600:]}")

ck.finish("output_writers", work)
