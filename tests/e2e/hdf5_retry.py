#!/usr/bin/env python3
"""End-to-end test of the repeat of a failed HDF5 write, flush or close, and of the message of a failure that lasts (B-160).

usage: hdf5_retry.py --rh PATH --shim LIBRARY [--src DIR] [--work DIR] [-v]

The shim (tests/e2e/failwrite.c, LD_PRELOAD) makes the writes to result.h5.tmp fail with EIO, as a network file system
does under load. On the smallest 1-D case:

 - a counting run: the number T of writes to the file (the shim counts them), and the file to compare with;
 - transient: one write fails, in the flush at the end (T-2): status 0 or 1 (the run), a warning that says that calls failed and succeeded when repeated and
   names the HDF5 call and the error, and a result.h5 whose datasets (outside /provenance) equal those of the
   counting run;
 - persistent: every write from there on fails (and the same from the middle of the file): status 70, the message
   names result.h5 and the errno of the system ("Input/output error"), and no result.h5 and no .tmp is left;
 - the last write, the superblock of the close, fails once: HDF5 does not write it again when the close is repeated, so
   the file would not open. The run fails (status 70) and says so: no file that is not complete is passed on.

Needs h5py and numpy (exit status 77 without), and Linux. Exit status 0 = pass."""
import os
import sys

try:
    import h5py
    import numpy as np
except ImportError:
    print("numpy or h5py is not installed: skipped")
    sys.exit(77)

if not sys.platform.startswith("linux"):
    print("not Linux: skipped")
    sys.exit(77)

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "shim"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

SHIM = ("RH_TEST_FAILWRITE_MATCH", "RH_TEST_FAILWRITE_FROM", "RH_TEST_FAILWRITE_COUNT", "RH_TEST_FAILWRITE_REPORT", "LD_PRELOAD")


def run(label, match="result.h5", frm=0, count=0):
    """The case with the writes to files named match failing: count from number frm (count -1: all the rest)."""
    d = tomlcases.setup(work, label, "1d_nofield", "toml")
    report = os.path.join(d, "writes.txt")
    env = {"LD_PRELOAD": a.shim, "RH_TEST_FAILWRITE_MATCH": match, "RH_TEST_FAILWRITE_FROM": str(frm),
           "RH_TEST_FAILWRITE_COUNT": str(count), "RH_TEST_FAILWRITE_REPORT": report}
    saved = {k: os.environ.get(k) for k in SHIM}
    os.environ.update(env)
    try:
        r = execute(a.rhf1d, d, args=("-i", "run.toml"), timeout=900)
    finally:
        for k, v in saved.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v
    writes = None
    if os.path.exists(report):
        with open(report) as f:
            writes = [int(l) for l in f.read().split()]
    return d, r, writes, " ".join(r.stdout.split())


def datasets(path):
    out = {}
    with h5py.File(path, "r") as f:
        def visit(name, o):
            if isinstance(o, h5py.Dataset) and not name.startswith("provenance"):
                out[name] = o[()]
        f.visititems(visit)
    return out


def same_values(x, y):
    return np.array_equal(x, y, equal_nan=True) if x.dtype.kind in "fc" else np.array_equal(x, y)


def leftovers(d):
    return sorted(f for f in os.listdir(d) if f.endswith(".tmp"))


# --- the counting run
d0, r, writes, text = run("count")
ck.check(r.returncode in RAN, "counting run: the run ends as a run does", f"(status {r.returncode})\n{r.tail(15)}")
ck.check(writes is not None and len(writes) >= 1, "counting run: the shim reports the writes", "" if writes else "(no report: not preloaded?)")
T = max(writes) if writes else 0
print(f"writes to result.h5: T = {T}")
ck.check(T >= 2, "counting run: at least two writes to result.h5", f"(T = {T})")
ref = datasets(os.path.join(d0, "result.h5"))
ck.check(len(ref) > 0, "counting run: result.h5 has datasets", "")
if T < 2:
    ck.finish("hdf5_retry", work)

# --- transient: one write fails, in the flush at the end of the file (T-2: the last one is the superblock, below)
d1, r, writes, text = run("transient", frm=T - 2, count=1)
ck.check(r.returncode in RAN, "transient: the run ends as a run does (status 0 or 1)", f"(status {r.returncode})\n{r.tail(15)}")
ck.check(writes is not None and max(writes) > T - 1, "transient: the call was repeated (one more write than in the counting run)", f"({writes}, T = {T})")
warned = "-WARNING in routine" in text and "failed and succeeded when repeated" in text and "result.h5" in text
ck.check(warned, "transient: a warning says that calls failed and succeeded when repeated", "" if warned else text[-1200:])
named = "Input/output error" in text or "errno = 5" in text
ck.check(named, "transient: the warning has the error of the system", "" if named else text[-1200:])
ck.check("TERMINATING_ERROR" not in text and "Unable to write" not in text, "transient: no failure", "")
ck.check(not leftovers(d1), "transient: no .tmp is left", str(leftovers(d1)))
p = os.path.join(d1, "result.h5")
if ck.check(os.path.isfile(p), "transient: result.h5 is there", ""):
    got = datasets(p)
    same = set(got) == set(ref) and all(same_values(got[k], ref[k]) for k in ref)
    ck.check(same, "transient: the datasets of result.h5 equal those of the counting run", "")


def persistent(label, frm):
    d, r, writes, text = run(label, frm=frm, count=-1)
    ck.check(r.returncode == EXIT_FATAL, f"{label}: the run stops with status 70", f"(status {r.returncode})\n{r.tail(15)}")
    said = "Unable to write the HDF5 file result.h5" in text and ("Input/output error" in text or "errno = 5" in text)
    ck.check(said, f"{label}: the message names result.h5 and the error of the system", "" if said else text[-1200:])
    ck.check(not os.path.exists(os.path.join(d, "result.h5")), f"{label}: no result.h5", "")
    ck.check(not leftovers(d), f"{label}: no .tmp is left", str(leftovers(d)))


# --- persistent: all the writes from there on fail, in the flush at the end and in the middle of the file
persistent("persistent_end", T - 2)
persistent("persistent_mid", T // 2)

# --- the last write, the superblock of the close, fails once: a close that is repeated does not write it again, and the
# file would not open; that is found (the run fails), not passed on as a complete file
d, r, writes, text = run("superblock", frm=T - 1, count=1)
ck.check(r.returncode == EXIT_FATAL, "superblock: the run stops with status 70", f"(status {r.returncode})\n{r.tail(15)}")
said = "Unable to write the HDF5 file result.h5" in text and "the close had failed" in text
ck.check(said, "superblock: the message says that the close had failed and the file does not open", "" if said else text[-1200:])
ck.check(not os.path.exists(os.path.join(d, "result.h5")) and not leftovers(d), "superblock: no result.h5 and no .tmp", "")

ck.finish("hdf5_retry", work)

# --- transient: the last two writes fail
d1, r, writes, text = run("transient", frm=T - 2, count=2)
ck.check(r.returncode in RAN, "transient: the run ends as a run does (status 0 or 1)", f"(status {r.returncode})\n{r.tail(15)}")
ck.check(writes is not None and max(writes) > T, "transient: the writes were repeated", f"({writes}, T = {T})")
warned = "-WARNING in routine" in text and "failed and succeeded when repeated" in text and "result.h5" in text
ck.check(warned, "transient: a warning says that calls failed and succeeded when repeated", "" if warned else text[-1200:])
named = "Input/output error" in text or "errno = 5" in text
ck.check(named, "transient: the warning has the error of the system", "" if named else text[-1200:])
ck.check("TERMINATING_ERROR" not in text and "Unable to write" not in text, "transient: no failure", "")
ck.check(not leftovers(d1), "transient: no .tmp is left", str(leftovers(d1)))
p = os.path.join(d1, "result.h5")
if ck.check(os.path.isfile(p), "transient: result.h5 is there", ""):
    got = datasets(p)
    same = set(got) == set(ref) and all(same_values(got[k], ref[k]) for k in ref)
    ck.check(same, "transient: the datasets of result.h5 equal those of the counting run", "")

# --- persistent: all the writes from there on fail
d2, r, writes, text = run("persistent", frm=T - 2, count=-1)
ck.check(r.returncode == EXIT_FATAL, "persistent: the run stops with status 70", f"(status {r.returncode})\n{r.tail(15)}")
said = "Unable to write the HDF5 file" in text and "result.h5" in text and ("Input/output error" in text or "errno = 5" in text)
ck.check(said, "persistent: the message names result.h5 and the error of the system", "" if said else text[-1200:])
ck.check(not os.path.exists(os.path.join(d2, "result.h5")), "persistent: no result.h5", "")
ck.check(not leftovers(d2), "persistent: no .tmp is left", str(leftovers(d2)))

ck.finish("hdf5_retry", work)
