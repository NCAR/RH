#!/usr/bin/env python3
"""End-to-end test of the re-run of the column geometry of `rh` (Q-89 part 4: columns.rerun).

usage: columns_rerun.py --rh PATH [--src DIR] [--work DIR] [-v]

The cube is that of columns.py (tests/make_column_cube.py, 3 x 4 columns of FALC_82 perturbed in T and v), with
one column, (1, 2), that fails. The snake of the 12 columns is that of columns_threads.py.

 a. a first run with a low solver.n_max_iter (chosen from the iterations of a complete run, so that some columns
    reach the iteration limit and the others converge) and a re-run with the full limit: the converged columns are
    untouched, bit for bit, in every dataset (the wall time too); the re-run columns equal the columns of a fresh
    run of the whole cube with the full limit (cold), in I and every record but the wall time and the pass; the
    failing column is still failed (NaN); the attribute reruns is 1 and /columns/pass is 1 for the columns that were
    solved again and 0 for the others; the file is published and there is no .tmp;
 b. a run stopped by the stop file, then its published file made into the .tmp of a killed run (renamed and touched
    newer): the re-run resumes it and the result is that of an uninterrupted run, bit for bit; the same with a .tmp
    (a copy) that is newer than a published file that is there;
 c. refusals, each naming the first difference, and the file untouched: another cube (the same path, other
    bytes), another atom list, a background key, a line key (which changes the wavelength grid), the selection in x, the snapshot, the precision, a changed
    solver.iter_limit (which changes the derived background.scattering.iter_limit), a file without the records of a
    re-run, no file at all; a message for warm_start, which a re-run ignores;
 (Q-113: the segments of the run are checked in a, d and e, and for a file without the table)
 d. keys that may differ are accepted: solver.n_max_iter and run.threads (in a, e), and a re-run with nothing to
    re-run says so and changes nothing;
 e. a re-run with 3 solvers equals a re-run with 1, bit for bit.

Needs h5py and numpy (exit status 77, ctest: skipped, without). Exit status 0 = pass."""
import argparse
import hashlib
import os
import shutil
import sys
import time

try:
    import h5py
    import numpy as np
except ImportError:
    print("numpy or h5py is not installed: skipped")
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.dirname(HERE))

from rhtest import h5cmp
from rhtest.check import Checker
from rhtest.run import EXIT_FATAL, EXIT_NOT_CONVERGED, EXIT_OK, execute, execute_streaming, fresh_dir
from rhtest.workdir import WorkDir

ap = argparse.ArgumentParser()
ap.add_argument("--rh", required=True)
ap.add_argument("--src", default=os.path.dirname(os.path.dirname(HERE)))
ap.add_argument("--work")
ap.add_argument("-v", "--verbose", action="store_true")
a = ap.parse_args()
a.src, a.rh = os.path.abspath(a.src), os.path.abspath(a.rh)
sys.path.insert(0, os.path.join(a.src, "tests"))
import make_column_cube as mcc  # noqa: E402

work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
FALC = os.path.join(a.src, "Atmos", "FALC_82.atmos")
NX, NY, NT = 3, 4, 2
ITER_LIMIT = 1.0e-4
FULL = 60
BAD = (1, 2)
SNAKE = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 3), (1, 2), (1, 1), (1, 0), (2, 0), (2, 1), (2, 2), (2, 3)]

ATOMS = [("H_6.atom", ""), ("C.atom", ""), ("O.atom", ""), ("Si.atom", ""), ("Al.atom", ""),
         ("CaII.atom", ', active = true, initial = "zero_radiation"'), ("Fe.atom", ""), ("He.atom", ""), ("Mg.atom", ""),
         ("N.atom", ""), ("Na.atom", ""), ("S.atom", "")]
MOLECULES = ["H2", "H2+", "C2", "N2", "O2", "CH", "CO", "CN", "NH", "NO", "OH", "H2O"]


def species(atoms=ATOMS):
    t = "\n[species]\natoms = [\n"
    for f, extra in atoms:
        t += '  { file = "../../Atoms/%s"%s },\n' % (f, extra)
    t += "]\nmolecules = [\n"
    for m in MOLECULES:
        t += '  { file = "../../Molecules/%s.molecule" },\n' % m
    return t + "]\n"


def toml(columns="", threads=1, nmax=FULL, scatter=2, vmicro=3.0, solver_extra="", atoms=ATOMS, run_extra=""):
    """The columns run of columns_threads.py with the keys that this test changes as arguments."""
    t = '[run]\ngeometry = "columns"\nstop_file = "STOP_RH"\nthreads = %d\n%s\n' % (threads, run_extra)
    t += '[atmosphere]\nfile = "cube.h5"\n\n[columns]\nprecision = "double"\n%s\n\n' % columns.strip()
    t += """[abundances]
file = "../../Atoms/abundance.input"

[angles]
n_rays = 5

[background.scattering]
n_max_scatter = %d

[data]
dir = "../../Atoms"

[formal_solution]
source = "bezier3"
source_stokes = "delo_bezier3"

[lines]
vmicro_kms = %g
vmacro_threshold_kms = 0

[wavelengths]
vacuum_to_air = true

[prd]
n_max_iter = 3
angle_dependence = "averaged"

[solver]
n_max_iter = %d
iter_limit = %g
%s

[output]
stats = true
""" % (scatter, vmicro, nmax, ITER_LIMIT, solver_extra)
    return t + species(atoms)


def setup(name, cube, text=None):
    d = fresh_dir(work, name)
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text if text is not None else toml())
    os.symlink(cube, os.path.join(d, "cube.h5"))
    return d


def run(d, text, timeout=1800):
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text)
    return execute(a.rh, d, args=("-i", "run.toml"), timeout=timeout)


def make_cube(name, **kw):
    path = work.join(name + ".h5")
    mcc.write_cube(path, FALC, NX, NY, NT, **kw)
    return path


RECORDS = ("status", "error_code", "niter", "last_change", "previous", "seconds", "pass")


def read(path):
    with h5py.File(path, "r") as f:
        out = {"I": f["I"][()], "x_index": f["x_index"][()], "y_index": f["y_index"][()], "message": f["columns/message"][()]}
        for k in RECORDS:
            out[k] = f["columns/" + k][()]
        out["complete"] = int(f.attrs["complete"])
        out["reruns"] = int(f.attrs["reruns"])
    return out


def same(x, y):
    if x.dtype.kind in "fc":
        return np.array_equal(x, y, equal_nan=True)
    return np.array_equal(x, y)


def digest(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def differs(r1, r2, cols, skip=("seconds", "pass")):
    """The datasets in which the columns `cols` (a list of (x, y)) of the two results are not bit for bit the same."""
    bad = []
    for k in ("I", "message") + RECORDS:
        if k in skip:
            continue
        if any(not same(r1[k][c], r2[k][c]) for c in cols):
            bad.append(k)
    return bad


def st(res):
    return [int(res["status"][c]) for c in SNAKE]


cube = make_cube("cube", bad=(BAD,))

# --- the complete run with the full limit: the reference, and the iterations of each column ---------------------

dref = setup("ref", cube)
r = run(dref, toml())
ck.check(r.returncode == EXIT_NOT_CONVERGED, "reference: the exit status is 1 (one column failed)", f"(status {r.returncode})\n{r.tail(10)}")
ref = read(os.path.join(dref, "columns.h5"))
ck.check(st(ref) == [1] * 5 + [3] + [1] * 6 and ref["reruns"] == 0 and bool(np.all(ref["pass"] == 0)),
         "reference: 11 columns converged, (1, 2) failed, reruns = 0, pass = 0 everywhere", str(st(ref)))
conv = [c for c in SNAKE if ref["status"][c] == 1]
iters = sorted(int(ref["niter"][c]) for c in conv)
LOW = iters[0] + 1                      # the columns that need more iterations than that reach the limit, the others converge
ck.check(iters[-1] > LOW, "the columns need different numbers of iterations", str(iters))
print("iterations of the converged columns: %s; n_max_iter of the first run: %d" % (iters, LOW))

# --- a. the first run with the low limit, and the re-run --------------------------------------------------------

dA = setup("first_low", cube)
r = run(dA, toml(nmax=LOW))
first = read(os.path.join(dA, "columns.h5"))
lim = [c for c in SNAKE if first["status"][c] == 2]
okc = [c for c in SNAKE if first["status"][c] == 1]
ck.check(r.returncode == EXIT_NOT_CONVERGED and len(lim) >= 1 and len(okc) >= 1 and first["status"][BAD] == 3,
         "first run (n_max_iter = %d): some columns converged, some reached the iteration limit, (1, 2) failed" % LOW, f"{st(first)}")
ck.check(first["reruns"] == 0 and first["complete"] == 1, "first run: reruns = 0, complete = 1", "")
for c in lim:
    ck.check(int(first["niter"][c]) == LOW, "first run: column %s ended at the limit (%d iterations)" % (c, LOW), "")
    break
shutil.copy2(os.path.join(dA, "columns.h5"), work.join("first_low.h5"))     # for e
pub_before = digest(os.path.join(dA, "columns.h5"))
n, rows, exact = h5cmp.segments(os.path.join(dA, "columns.h5"))
ck.check(n == 1 and len(rows) == 1 and rows[0][-1] == "fresh" and rows[0][:2] == ["0", "0"] and exact == 1,
         "first run: /provenance/segments has one fresh row with iterations 0 and 0, exact = 1 (Q-113)", str((n, rows, exact)))

r = run(dA, toml(columns="rerun = true", nmax=FULL))
path = os.path.join(dA, "columns.h5")
ck.check(r.returncode == EXIT_NOT_CONVERGED and not os.path.exists(path + ".tmp") and os.path.isfile(path),
         "re-run: the exit status is 1 (a column is still failed), columns.h5 is published, no .tmp is left", f"(status {r.returncode})\n{r.tail(12)}")
ck.check("re-run, pass 1" in r.stdout and ("%d of the 12 columns did not converge" % (12 - len(okc))) in r.stdout,
         "re-run: the log says the pass and how many columns are solved again", r.tail(14))
after = read(path)
bad = differs(first, after, okc, skip=())
ck.check(not bad, "re-run: the %d converged columns are untouched in every dataset (seconds too)" % len(okc), str(bad))
redo = [c for c in SNAKE if c not in okc]
bad = differs(ref, after, redo)
ck.check(not bad, "re-run: the %d re-run columns equal the fresh run of the whole cube (cold, full limit) in I and every record but seconds and pass" % len(redo), str(bad))
ck.check(after["status"][BAD] == 3 and bool(np.all(np.isnan(after["I"][BAD]))), "re-run: the failing column (1, 2) is still failed, its I is NaN", "")
ck.check(after["reruns"] == 1 and after["complete"] == 1, "re-run: reruns = 1, complete = 1", "")
n, rows, exact = h5cmp.segments(path)
ck.check(n == 2 and [x[-1] for x in rows] == ["fresh", "rerun"] and all(x[:2] == ["0", "0"] for x in rows) and exact == 1,
         "re-run that solves something: the table is rewritten, fresh and rerun rows (0 and 0), exact = 1", str((n, rows, exact)))
ck.check(all(after["pass"][c] == (0 if c in okc else 1) for c in SNAKE), "re-run: pass is 0 for the converged columns and 1 for the re-run ones",
         str([int(after["pass"][c]) for c in SNAKE]))
ck.check(all(int(after["previous"][c]) == -1 for c in SNAKE), "re-run: previous is -1 (cold starts)", "")
fresh_I = all(same(after["x_index"], first["x_index"]) and same(after["y_index"], first["y_index"]) for _ in (0,))
ck.check(fresh_I, "re-run: the selection is unchanged", "")
# the limit column now converged, so the pass of the file is documented in the attribute and the dataset; run the re-run again
dAA = work.join("runs", "first_low")
r2 = run(dA, toml(columns="rerun = true", nmax=FULL))
ck.check(r2.returncode == EXIT_NOT_CONVERGED, "second re-run (only the failed column is left): exit status 1", f"(status {r2.returncode})\n{r2.tail(8)}")
after2 = read(path)
n2, rows2, exact2 = h5cmp.segments(path)
ck.check(n2 == 3 and [x[-1] for x in rows2] == ["fresh", "rerun", "rerun"] and exact2 == 1, "second re-run: a third row, rerun", str((n2, rows2, exact2)))
ck.check(after2["reruns"] == 2 and int(after2["pass"][BAD]) == 2 and all(int(after2["pass"][c]) == int(after["pass"][c]) for c in SNAKE if c != BAD),
         "second re-run: reruns = 2, only the failed column has pass 2", str([int(after2["pass"][c]) for c in SNAKE]))
ck.check(not differs(after, after2, [c for c in SNAKE if c != BAD], skip=("pass",)) and same(after["seconds"][okc[0]], after2["seconds"][okc[0]]),
         "second re-run: the others are untouched", "")

# --- e. T = 3 equals T = 1 ----------------------------------------------------------------------------------------

d3 = setup("rerun_t3", cube)
shutil.copy2(work.join("first_low.h5"), os.path.join(d3, "columns.h5"))
r = run(d3, toml(columns="rerun = true", nmax=FULL, threads=3))
ck.check(r.returncode == EXIT_NOT_CONVERGED and "3 solvers" in r.stdout, "re-run with run.threads = 3 (a changed whitelisted key): accepted, says 3 solvers", f"(status {r.returncode})\n{r.tail(12)}")
a3 = read(os.path.join(d3, "columns.h5"))
bad = differs(after, a3, SNAKE, skip=("seconds",))
ck.check(not bad, "re-run: T = 3 equals T = 1 bit for bit (I, pass and every record but seconds)", str(bad))
ck.check(a3["reruns"] == 1, "re-run T = 3: reruns = 1", "")
n, rows, exact = h5cmp.segments(os.path.join(d3, "columns.h5"))
ck.check(n == 2 and [x[-1] for x in rows] == ["fresh", "rerun"] and [x[2] for x in rows] == ["1", "3"] and exact == 0,
         "re-run T = 3 of a T = 1 file: the segments have the thread counts 1 and 3, exact = 0", str((n, rows, exact)))

# a file from before the table (no /provenance/segments): the re-run adds a synthetic fresh row first
dP = setup("rerun_pretable", cube)
shutil.copy2(work.join("first_low.h5"), os.path.join(dP, "columns.h5"))
with h5py.File(os.path.join(dP, "columns.h5"), "r+") as f:
    del f["provenance/segments"]
r = run(dP, toml(columns="rerun = true", nmax=FULL))
n, rows, exact = h5cmp.segments(os.path.join(dP, "columns.h5"))
ck.check(r.returncode == EXIT_NOT_CONVERGED and n == 2 and [x[-1] for x in rows] == ["fresh", "rerun"] and all(x[:2] == ["0", "0"] for x in rows) and exact == 1,
         "re-run of a file without /provenance/segments: a fresh row is added first, then rerun", f"(status {r.returncode}) {(n, rows, exact)}\n{r.tail(8)}")

# warm_start is ignored, with a message
dw = setup("rerun_warm", cube)
shutil.copy2(work.join("first_low.h5"), os.path.join(dw, "columns.h5"))
r = run(dw, toml(columns="rerun = true\nwarm_start = true", nmax=FULL, threads=2))
aw = read(os.path.join(dw, "columns.h5"))
ck.check("warm_start is ignored in a re-run" in r.stdout and not differs(after, aw, SNAKE, skip=("seconds",)),
         "re-run with warm_start = true: ignored with a message, the result is the cold one", r.tail(10))

# --- b. a killed run is resumed ----------------------------------------------------------------------------------

dS = setup("stopped", cube)
with open(os.path.join(dS, "run.toml"), "w") as f:
    f.write(toml())
stopfile = os.path.join(dS, "STOP_RH")


def on_line(line):
    if line.startswith("Column 4 of") and not os.path.exists(stopfile):
        open(stopfile, "w").close()


r = execute_streaming(a.rh, dS, args=("-i", "run.toml"), timeout=1800, on_line=on_line)
pub = os.path.join(dS, "columns.h5")
stopped = read(pub)
ck.check(r.returncode == EXIT_NOT_CONVERGED and stopped["complete"] == 0 and sum(1 for s in st(stopped) if s in (0, 4)) >= 1,
         "stopped run: published, complete = 0, some columns not run", f"{st(stopped)}")
os.remove(stopfile)
shutil.copy2(pub, work.join("stopped.h5"))
os.rename(pub, pub + ".tmp")                    # a killed run leaves the .tmp (the published file does not exist)
os.utime(pub + ".tmp", None)
r = run(dS, toml(columns="rerun = true"))
res = read(pub)
ck.check(r.returncode == EXIT_NOT_CONVERGED and "resuming the run that left it" in r.stdout and not os.path.exists(pub + ".tmp"),
         "resume (no published file): the .tmp is resumed and published", f"(status {r.returncode})\n{r.tail(12)}")
bad = differs(ref, res, SNAKE)
ck.check(not bad, "resume: the result is that of an uninterrupted run, bit for bit (I and every record but seconds and pass)", str(bad))
# done before the stop: the converged columns only. A re-run solves the failed ones (status 3, the bad column
# (1, 2) when the stop comes after it, e.g. under a sanitizer) again, as those of the iteration limit (B-149)
done0 = [c for c in SNAKE if stopped["status"][c] == 1]
ck.check(res["complete"] == 1 and res["reruns"] == 1 and all(int(res["pass"][c]) == (0 if c in done0 else 1) for c in SNAKE),
         "resume: complete = 1, reruns = 1, pass 0 for the columns of the first run and 1 for the others", str([int(res["pass"][c]) for c in SNAKE]))
ck.check(all(same(res["seconds"][c], stopped["seconds"][c]) for c in done0), "resume: the columns done before the stop are untouched (seconds too)", "")

# a .tmp that is newer than a published file that is there wins
dT = setup("stopped_tmp", cube)
shutil.copy2(work.join("stopped.h5"), os.path.join(dT, "columns.h5"))
time.sleep(0.05)
shutil.copy(os.path.join(dT, "columns.h5"), os.path.join(dT, "columns.h5.tmp"))
r = run(dT, toml(columns="rerun = true"))
res = read(os.path.join(dT, "columns.h5"))
ck.check("resuming the run that left it" in r.stdout and not os.path.exists(os.path.join(dT, "columns.h5.tmp")) and not differs(ref, res, SNAKE),
         "resume (a .tmp newer than the published file): the .tmp is resumed, the result is the uninterrupted run's", r.tail(10))
# and a .tmp that is older is replaced by a copy of the published file
dO = setup("stopped_old_tmp", cube)
shutil.copy(work.join("stopped.h5"), os.path.join(dO, "columns.h5.tmp"))
os.utime(os.path.join(dO, "columns.h5.tmp"), (1000000000, 1000000000))
shutil.copy2(work.join("stopped.h5"), os.path.join(dO, "columns.h5"))
r = run(dO, toml(columns="rerun = true"))
ck.check("is older than" in r.stdout and not os.path.exists(os.path.join(dO, "columns.h5.tmp")) and not differs(ref, read(os.path.join(dO, "columns.h5")), SNAKE),
         "re-run with an older .tmp: replaced by a copy of the published file, same result", r.tail(10))

# --- d. nothing to re-run -----------------------------------------------------------------------------------------

dN = setup("nothing", make_cube("cube_ok"))
r = run(dN, toml())
ok_before = digest(os.path.join(dN, "columns.h5"))
ck.check(r.returncode == EXIT_OK, "all-converged file: the first run converges everything", f"(status {r.returncode})\n{r.tail(6)}")
r = run(dN, toml(columns="rerun = true"))
ck.check(r.returncode == EXIT_OK and "nothing to re-run" in r.stdout and digest(os.path.join(dN, "columns.h5")) == ok_before and not os.path.exists(os.path.join(dN, "columns.h5.tmp")),
         "nothing to re-run: says so, the file is byte for byte the same, no .tmp", f"(status {r.returncode})\n{r.tail(8)}")
n, rows, exact = h5cmp.segments(os.path.join(dN, "columns.h5"))
ck.check(n == 1 and [x[-1] for x in rows] == ["fresh"] and exact == 1, "nothing to re-run: the table is that of the first run (one fresh row)", str((n, rows, exact)))

# --- c. refusals --------------------------------------------------------------------------------------------------


def refuse(name, what, text, expect, cube_path=cube, prepare=None):
    d = setup("refuse_" + name, cube_path)
    shutil.copy2(os.path.join(dref, "columns.h5"), os.path.join(d, "columns.h5"))
    if prepare:
        prepare(os.path.join(d, "columns.h5"))
    before = digest(os.path.join(d, "columns.h5"))
    r = run(d, text)
    ok = (r.returncode == EXIT_FATAL and all(e in r.stdout for e in expect) and "Column 1 of" not in r.stdout
          and digest(os.path.join(d, "columns.h5")) == before and not os.path.exists(os.path.join(d, "columns.h5.tmp")))
    ck.check(ok, "refused: " + what, f"(status {r.returncode}, expected {expect})\n{r.tail(8)}")
    return r


RR = "rerun = true"
refuse("cube", "another cube (same path, other bytes): names the atmosphere", toml(columns=RR), ["cannot be re-run", "the input atmosphere differs"],
       cube_path=make_cube("cube_other", bad=((0, 0),)))
refuse("atoms", "another atom list: names the atom", toml(columns=RR, atoms=ATOMS[:-1]), ["cannot be re-run", "differs", "atom"])
refuse("scatter", "a background key (n_max_scatter)", toml(columns=RR, scatter=3), ["the configuration differs at background.scattering.n_max_scatter"])
refuse("vmicro", "a line key (vmicro_kms: it changes the wavelength grid, which is named)", toml(columns=RR, vmicro=4.0), ["the wavelength grid differs"])
refuse("selection", "another selection (x_end = 2)", toml(columns=RR + "\nx_end = 2"), ["the selection differs", "x"])
refuse("snapshot", "another snapshot", toml(columns=RR + "\nsnapshot = 1"), ["the snapshot differs"])
refuse("precision", "another precision", toml(columns=RR).replace('precision = "double"', 'precision = "single"'), ["the precision differs"])
refuse("iterlimit", "a changed solver.iter_limit (the derived background.scattering.iter_limit changes with it)",
       toml(columns=RR).replace("iter_limit = 0.0001", "iter_limit = 0.0002"), ["background.scattering.iter_limit", "set it to the value of the first run"])


def drop_pass(p):
    with h5py.File(p, "r+") as f:
        del f["columns/pass"]


refuse("oldfile", "a file without the records of a re-run", toml(columns=RR), ["no record of the pass", "without re-runs"], prepare=drop_pass)
d = setup("refuse_nofile", cube)
r = run(d, toml(columns=RR))
ck.check(r.returncode == EXIT_FATAL and "no columns file to re-run" in r.stdout and "Column 1 of" not in r.stdout and not os.path.exists(os.path.join(d, "columns.h5")),
         "refused: no file to re-run", f"(status {r.returncode})\n{r.tail(8)}")

# a refusal leaves a .tmp that was there alone
dK = setup("refuse_keep_tmp", make_cube("cube_other2", bad=((0, 0),)))
shutil.copy2(work.join("stopped.h5"), os.path.join(dK, "columns.h5.tmp"))
before = digest(os.path.join(dK, "columns.h5.tmp"))
r = run(dK, toml(columns=RR))
ck.check(r.returncode == EXIT_FATAL and os.path.isfile(os.path.join(dK, "columns.h5.tmp")) and digest(os.path.join(dK, "columns.h5.tmp")) == before and not os.path.exists(os.path.join(dK, "columns.h5")),
         "refused re-run of a .tmp (killed run): the .tmp is kept as it was", f"(status {r.returncode})\n{r.tail(6)}")

ck.finish("columns_rerun", work)
