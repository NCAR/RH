#!/usr/bin/env python3
"""End-to-end test of the order of the HDF5 outputs and of what a failed write takes down (B-159).

usage: output_order.py --rh PATH [--src DIR] [--work DIR] [-v]

state.h5, result.h5 and diagnostics.h5 are written to <name>.tmp and each is renamed when it is complete, in that
order. Made to fail by a directory with the name of the .tmp, so that the file cannot be created:

 - diagnostics.h5: a warning that names the file, the run goes on and ends as a run of the case does; state.h5 and
   result.h5 are published and are valid HDF5, no diagnostics.h5 and no .tmp is left, and no message at the level
   of an error is printed; an older diagnostics.h5 of the same name is removed and the warning says so;
 - result.h5: the run stops (status 70), the message says that state.h5 was written; state.h5 is there and valid,
   no result.h5 (an older one is removed, and the message says so) and no .tmp.

Needs h5py (exit status 77 without). Exit status 0 = pass."""
import os
import sys

try:
    import h5py
except ImportError:
    print("h5py is not installed: skipped")
    sys.exit(77)

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN, execute, fresh_dir  # noqa: F401
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)


def valid(path):
    try:
        with h5py.File(path, "r") as f:
            return len(list(f.keys())) > 0
    except OSError:
        return False


def case(name, blocked, stale=()):
    """A run with a directory in the place of <blocked>.tmp and, of the files in stale, an older file."""
    d = tomlcases.setup(work, name, "1d_nofield", "toml")
    os.mkdir(os.path.join(d, blocked + ".tmp"))
    for f in stale:
        with open(os.path.join(d, f), "w") as g:
            g.write("an older file\n")
    r = execute(a.rhf1d, d, args=("-i", "run.toml"), timeout=900)
    return d, r, " ".join(r.stdout.split())


def leftovers(d):
    return sorted(f for f in os.listdir(d) if f.endswith(".tmp"))


# --- diagnostics.h5 fails: a warning
d, r, text = case("diag_fails", "diagnostics.h5", stale=("diagnostics.h5",))
ck.check(r.returncode in RAN, "diagnostics.h5 fails: the run ends as a run does", f"(status {r.returncode})\n{r.tail(15)}")
for f in ("state.h5", "result.h5"):
    ck.check(os.path.isfile(os.path.join(d, f)) and valid(os.path.join(d, f)), f"diagnostics.h5 fails: {f} is written and is HDF5", "")
ck.check(not os.path.exists(os.path.join(d, "diagnostics.h5")),
         "diagnostics.h5 fails: no diagnostics.h5 (the older one is removed)", "")
ck.check(not leftovers(d), "diagnostics.h5 fails: no .tmp is left", str(leftovers(d)))
warned = "-WARNING in routine" in text and "diagnostics.h5 was not written" in text and "an earlier run with that name was removed" in text
ck.check(warned, "diagnostics.h5 fails: a warning names the file and the removal of the older one", "" if warned else text[-800:])
ck.check("TERMINATING_ERROR" not in text and "ERROR in routine" not in text,
         "diagnostics.h5 fails: no message at the level of an error", "")

# --- result.h5 fails: fatal, state.h5 stays
d, r, text = case("result_fails", "result.h5", stale=("result.h5",))
ck.check(r.returncode == EXIT_FATAL, "result.h5 fails: the run stops with status 70", f"(status {r.returncode})")
p = os.path.join(d, "state.h5")
ck.check(os.path.isfile(p) and valid(p), "result.h5 fails: state.h5 is written and is HDF5", "")
ck.check(not os.path.exists(os.path.join(d, "result.h5")), "result.h5 fails: no result.h5 (the older one is removed)", "")
ck.check(not leftovers(d), "result.h5 fails: no .tmp is left", str(leftovers(d)))
said = "state.h5 was written and is kept" in text and "of an earlier run" in text
ck.check(said, "result.h5 fails: the message says that state.h5 was written, and that the older result.h5 is gone", "" if said else text[-800:])

ck.finish("output_order", work)
