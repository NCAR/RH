#!/usr/bin/env python3
"""End-to-end test of the threads and the warm chain of the column geometry of `rh` (Q-89 part 2).

usage: columns_threads.py --rh PATH [--src DIR] [--work DIR] [-v]

The cube is that of columns.py (tests/make_column_cube.py, 3 x 4 columns of FALC_82 perturbed in T and v); the
snake of the 12 columns is (0,0) (0,1) (0,2) (0,3) (1,3) (1,2) (1,1) (1,0) (2,0) (2,1) (2,2) (2,3), cut for T
solvers into T contiguous blocks.

 a. run.threads = 3 and T = 1 give the same result, bit for bit: I and every record of /columns except `seconds`
    (a cube with one column that fails; the failed column is in the middle of a block); T = 20 is cut to the
    12 columns of the selection, with a message, and gives the same;
 b. the warm chain (columns.warm_start = true, T = 2): two runs are bit-identical; /columns/previous is the
    chain of the blocks (-1 for a cold start: the first column of a block, a column after a failed one, and
    all of it with warm_start = false); the column after a failed one equals the cold run bit for bit; the
    others agree with the cold run to a few times the convergence limit (10 x iter_limit in I; the worst difference is printed: it is about 5 x);
 c. a stop file during a run with 3 solvers: the file is published and valid, every column is converged,
    stopped or not run, none is half written (I is NaN or a full spectrum), complete = 0;
 d. columns.max_failures = 2 with 2 solvers and two failing columns: the run stops (shared count), with a
    published file, the columns after the second failure are not run or stopped;
 e. warm_start = true with prd.angle_dependence = "full" is refused at the start.

Needs h5py and numpy (exit status 77, ctest: skipped, without). Exit status 0 = pass."""
import os
import sys

try:
    import h5py
    import numpy as np
except ImportError:
    print("numpy or h5py is not installed: skipped")
    sys.exit(77)

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(os.path.dirname(HERE))

from rhtest.check import Checker
from rhtest.run import EXIT_FATAL, EXIT_NOT_CONVERGED, EXIT_OK, execute, execute_streaming, fresh_dir
from rhtest.workdir import WorkDir

import argparse  # noqa: E402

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
ITER_LIMIT = 1.0e-2
SNAKE = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 3), (1, 2), (1, 1), (1, 0), (2, 0), (2, 1), (2, 2), (2, 3)]

SPECIES = """
[species]
atoms = [
  { file = "../../Atoms/H_6.atom" },
  { file = "../../Atoms/C.atom" },
  { file = "../../Atoms/O.atom" },
  { file = "../../Atoms/Si.atom" },
  { file = "../../Atoms/Al.atom" },
  { file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" },
  { file = "../../Atoms/Fe.atom" },
  { file = "../../Atoms/He.atom" },
  { file = "../../Atoms/Mg.atom" },
  { file = "../../Atoms/N.atom" },
  { file = "../../Atoms/Na.atom" },
  { file = "../../Atoms/S.atom" },
]
molecules = [
  { file = "../../Molecules/H2.molecule" },
  { file = "../../Molecules/H2+.molecule" },
  { file = "../../Molecules/C2.molecule" },
  { file = "../../Molecules/N2.molecule" },
  { file = "../../Molecules/O2.molecule" },
  { file = "../../Molecules/CH.molecule" },
  { file = "../../Molecules/CO.molecule" },
  { file = "../../Molecules/CN.molecule" },
  { file = "../../Molecules/NH.molecule" },
  { file = "../../Molecules/NO.molecule" },
  { file = "../../Molecules/OH.molecule" },
  { file = "../../Molecules/H2O.molecule" },
]
"""


def toml(geometry, atmos, run_extra="", columns="", background="", polarization="", output_extra=""):
    """The run of this test: the 1-D toy case of the harness without stores in files (as the column run), the
    columns run (geometry "columns", atmosphere = the cube) or the 1-D run of one column (plane_1d)."""
    t = '[run]\ngeometry = "%s"\nthreads = 1\nstop_file = "STOP_RH"\n%s\n' % (geometry, run_extra)
    t += '[atmosphere]\nfile = "%s"\n\n' % atmos
    if columns:
        t += "[columns]\n%s\n\n" % columns.strip()
    t += """[abundances]
file = "../../Atoms/abundance.input"

[angles]
n_rays = 5

[background.scattering]
n_max_scatter = 2
%s
[data]
dir = "../../Atoms"

[formal_solution]
source = "bezier3"
source_stokes = "delo_bezier3"

[lines]
vmicro_kms = 3.0
vmacro_threshold_kms = 0

[wavelengths]
vacuum_to_air = true

%s
[prd]
n_max_iter = 3
angle_dependence = "averaged"

[solver]
n_max_iter = 60
iter_limit = 1.0e-2

[output]
stats = true
%s
""" % (("\n[background]\n" + background.strip() + "\n") if background else "",
       ("[polarization]\n" + polarization.strip() + "\n") if polarization else "", output_extra)
    return t + SPECIES




def toml(geometry, atmos, run_extra="", columns="", prd="averaged"):
    """The 1-D toy case of the harness without stores in files (as columns.py), the columns run."""
    t = '[run]\ngeometry = "%s"\nstop_file = "STOP_RH"\n%s\n' % (geometry, run_extra)
    t += '[atmosphere]\nfile = "%s"\n\n' % atmos
    t += "[columns]\n%s\n\n" % columns.strip()
    t += """[abundances]
file = "../../Atoms/abundance.input"

[angles]
n_rays = 5

[background.scattering]
n_max_scatter = 2

[data]
dir = "../../Atoms"

[formal_solution]
source = "bezier3"
source_stokes = "delo_bezier3"

[lines]
vmicro_kms = 3.0
vmacro_threshold_kms = 0

[wavelengths]
vacuum_to_air = true

[prd]
n_max_iter = 3
angle_dependence = "%s"

[solver]
n_max_iter = 60
iter_limit = %g

[output]
stats = true
""" % (prd, ITER_LIMIT)
    return t + SPECIES


def setup(name, text, cube):
    d = fresh_dir(work, name)
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text)
    os.symlink(cube, os.path.join(d, "cube.h5"))
    return d


def run(d, threads, columns="", args=(), prd="averaged", timeout=1800):
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(toml("columns", "cube.h5", run_extra="threads = %d" % threads, columns='precision = "double"\n' + columns, prd=prd))
    return execute(a.rh, d, args=("-i", "run.toml") + tuple(args), timeout=timeout)


def make_cube(name, **kw):
    path = work.join(name + ".h5")
    mcc.write_cube(path, FALC, NX, NY, NT, **kw)
    return path


RECORDS = ("status", "error_code", "niter", "last_change", "previous", "seconds")


def read(path):
    with h5py.File(path, "r") as f:
        out = {"I": f["I"][()], "x_index": f["x_index"][()], "y_index": f["y_index"][()]}
        for k in RECORDS:
            out[k] = f["columns/" + k][()]
        out["message"] = f["columns/message"][()]
        out["complete"] = int(f.attrs["complete"])
    return out


def same(x, y):
    if x.dtype.kind in "fc":
        return np.array_equal(x, y, equal_nan=True)
    return np.array_equal(x, y)


def identical(r1, r2):
    """Everything but the wall time, bit for bit; the names of the differing datasets."""
    bad = [k for k in ("I", "x_index", "y_index", "message") + tuple(k for k in RECORDS if k != "seconds") if not same(r1[k], r2[k])]
    return bad


def snake_status(res):
    return [int(res["status"][i]) for i in SNAKE]


# --- a. threads are invisible with cold starts -----------------------------------------------------------------

cubeF = make_cube("cubeF", bad=((1, 2),))      # snake position 5: the second column of the block of 4..7 for T = 3
d1 = setup("cold_t1", "", cubeF)
r1 = run(d1, 1)
ck.check(r1.returncode == EXIT_NOT_CONVERGED, "cold T=1: the exit status is 1 (one column failed)", f"(status {r1.returncode})\n{r1.tail(10)}")
c1 = read(os.path.join(d1, "columns.h5"))
ck.check(snake_status(c1) == [1] * 5 + [3] + [1] * 6, "cold T=1: column (1, 2) failed, the other 11 converged", str(snake_status(c1)))
ck.check(bool(np.all(c1["previous"] == -1)), "cold T=1: previous is -1 everywhere", "")

d3 = setup("cold_t3", "", cubeF)
r3 = run(d3, 3)
ck.check(r3.returncode == EXIT_NOT_CONVERGED and "3 solvers" in r3.stdout, "cold T=3: the exit status is 1, the log says 3 solvers", f"(status {r3.returncode})\n{r3.tail(10)}")
c3 = read(os.path.join(d3, "columns.h5"))
bad = identical(c1, c3)
ck.check(not bad, "cold T=3 is bit for bit the run with T=1 (I and every record but seconds)", str(bad))
lines = [l for l in r3.stdout.splitlines() if l.startswith("Column ")]
ck.check(len(lines) == 12 and all(l.split(":")[1].strip().split(",")[0] in ("converged", "failed") for l in lines),
         "cold T=3: 12 column lines in the log, each whole", str(len(lines)))

d20 = setup("cold_t20", "", cubeF)
r20 = run(d20, 20)
ck.check("using 12 solvers" in r20.stdout, "T=20 is cut to the 12 columns, with a message", r20.tail(6))
c20 = read(os.path.join(d20, "columns.h5"))
bad = identical(c1, c20)
ck.check(not bad, "cold T=20 (12 solvers of one column) is bit for bit the run with T=1", str(bad))

# --- b. the warm chain -----------------------------------------------------------------------------------------

cubeW = make_cube("cubeW", bad=((0, 1),))      # snake position 1: the middle of the block 0..5 for T = 2
dc = setup("cold_w", "", cubeW)
rc = run(dc, 1)
cc = read(os.path.join(dc, "columns.h5"))
ck.check(snake_status(cc) == [1, 3] + [1] * 10, "warm: the cold run of this cube has column (0, 1) failed", str(snake_status(cc)))
runs = []
for n in (1, 2):
    d = setup("warm_t2_%d" % n, "", cubeW)
    r = run(d, 2, columns="warm_start = true")
    ck.check(r.returncode == EXIT_NOT_CONVERGED, f"warm T=2 run {n}: exit status 1 (one column failed)", f"(status {r.returncode})\n{r.tail(10)}")
    runs.append(read(os.path.join(d, "columns.h5")))
w1, w2 = runs
bad = identical(w1, w2)
ck.check(not bad, "warm T=2 twice: bit-identical (I and every record but seconds)", str(bad))
# the chain: blocks of 6; the first column of a block, and a column after a failed one, start cold
pos = {c: p for p, c in enumerate(SNAKE)}
expect = np.full((NX, NY), -1, dtype=np.int32)
for block in (range(0, 6), range(6, 12)):
    prev = None
    for p in block:
        cx, cy = SNAKE[p]
        if prev is not None:
            expect[cx, cy] = prev[0] * NY + prev[1]
        failed = cc["status"][cx, cy] == 3
        prev = None if failed else (cx, cy)
ck.check(same(w1["previous"], expect), "warm T=2: previous is the chain of the two blocks (cx * ny + cy, -1: cold)",
         "got %s expected %s" % ([int(w1["previous"][c]) for c in SNAKE], [int(expect[c]) for c in SNAKE]))
ck.check(snake_status(w1)[1] == 3 and int(w1["previous"][0, 1]) == 0 and int(w1["previous"][0, 2]) == -1,
         "warm T=2: the failed column (0, 1) was warm from (0, 0); the column after it starts cold (-1)", "")
ck.check(same(w1["I"][0, 2], cc["I"][0, 2]), "warm T=2: the column after the failed one equals the cold run bit for bit", "")
# the first column of each block is cold: equal to the cold run
ck.check(same(w1["I"][0, 0], cc["I"][0, 0]) and same(w1["I"][1, 1], cc["I"][1, 1]), "warm T=2: the first column of each block (cold) equals the cold run bit for bit", "")
warm_cols = [c for c in SNAKE if expect[c] >= 0 and cc["status"][c] == 1 and w1["status"][c] in (1, 2)]
ck.check(w1["status"][0, 1] == 3 and all(int(w1["status"][c]) in (1, 2) for c in SNAKE if cc["status"][c] == 1),
         "warm T=2: every column that converges cold converges or reaches the limit warm", str(snake_status(w1)))
worst = 0.0
for c in warm_cols:
    worst = max(worst, float(np.max(np.abs(w1["I"][c] - cc["I"][c]) / np.abs(cc["I"][c]))))
print("warm: %d warm columns, worst relative difference in I against the cold run: %.3e (iter_limit %g)" % (len(warm_cols), worst, ITER_LIMIT))
ck.check(worst < 10 * ITER_LIMIT, "warm T=2: the warm columns agree with the cold run to within 10 x iter_limit in I", "(%.3e)" % worst)
ck.check(bool(np.all(cc["previous"] == -1)), "warm: the cold run has previous = -1 everywhere", "")
niter_w = sum(int(w1["niter"][c]) for c in warm_cols)
niter_c = sum(int(cc["niter"][c]) for c in warm_cols)
print("warm: iterations of the %d warm columns: %d (cold: %d)" % (len(warm_cols), niter_w, niter_c))

# --- c. a stop with three solvers ------------------------------------------------------------------------------

cubeA = make_cube("cubeS", units=True)
d = setup("stop_t3", "", cubeA)
with open(os.path.join(d, "run.toml"), "w") as f:
    f.write(toml("columns", "cube.h5", run_extra="threads = 3", columns='precision = "double"\nsnapshot = 1'))
stopfile = os.path.join(d, "STOP_RH")


def on_line(line):
    if line.startswith("Column 3 of") and not os.path.exists(stopfile):
        open(stopfile, "w").close()


r = execute_streaming(a.rh, d, args=("-i", "run.toml"), timeout=1800, on_line=on_line)
ck.check(r.returncode == EXIT_NOT_CONVERGED, "stop T=3: the exit status is 1", f"(status {r.returncode})\n{r.tail(8)}")
path = os.path.join(d, "columns.h5")
ck.check(os.path.isfile(path) and not os.path.exists(path + ".tmp"), "stop T=3: columns.h5 is published, no .tmp file is left", "")
if os.path.isfile(path):
    res = read(path)
    st = res["status"].flatten()
    ck.check(all(int(s) in (0, 1, 2, 4) for s in st) and int(np.sum(st == 1)) >= 3, "stop T=3: every column is converged, stopped or not run (at least the first three done)",
             str(snake_status(res)))
    ok = True
    for c in SNAKE:
        v = res["I"][c]
        n = int(np.sum(np.isnan(v)))
        if int(res["status"][c]) == 1:
            ok &= (n == 0)
        else:
            ok &= (n == v.size)
    ck.check(ok, "stop T=3: no column is half written (I is a full spectrum when converged, all NaN otherwise)", str(snake_status(res)))
    ck.check(res["complete"] == 0 and int(np.sum(st == 0)) + int(np.sum(st == 4)) >= 1, "stop T=3: complete = 0, some columns did not run", "")
ck.check("Stopped on request" in r.stdout, "stop T=3: the log says that the run was stopped", "")

# --- d. max_failures across threads ----------------------------------------------------------------------------

cubeM = make_cube("cubeM", bad=((0, 0), (2, 0)))     # positions 0 (block 0) and 8 (block 1) for T = 2
d = setup("maxfail_t2", "", cubeM)
r = run(d, 2, columns="max_failures = 2")
res = read(os.path.join(d, "columns.h5"))
st = snake_status(res)
ck.check(r.returncode == EXIT_NOT_CONVERGED and st[0] == 3 and st[8] == 3 and sum(1 for s in st if s == 3) == 2,
         "maxfail T=2: both failing columns (one in each block) failed, exit status 1", f"(status {r.returncode}) {st}")
ck.check(all(s == 0 for s in st[9:]) and res["complete"] == 0 and "max_failures" in r.stdout,
         "maxfail T=2: the second failure (in the other thread) stopped the run: the columns after it are not run, complete = 0", str(st))
ck.check(all(s in (0, 1, 2, 3, 4) for s in st), "maxfail T=2: every status is a valid one", str(st))

# --- e. refusal ------------------------------------------------------------------------------------------------

d = setup("refuse_prd", "", cubeA)
r = run(d, 2, columns="warm_start = true", prd="full")
ck.check(r.returncode == EXIT_FATAL and "warm_start" in r.stdout and "prd.angle_dependence" in r.stdout,
         "refuse: warm_start = true with prd.angle_dependence = full is refused with a message", f"(status {r.returncode})\n{r.tail(8)}")
ck.check("Column 1 of" not in r.stdout and not os.path.exists(os.path.join(d, "columns.h5")), "refuse: no column was run, no file written", "")
d = setup("full_cold", "", cubeA)
r = run(d, 2, columns="x_end = 1\ny_end = 2", prd="full")
ck.check(r.returncode == EXIT_OK, "full PRD with cold starts and threads runs", f"(status {r.returncode})\n{r.tail(8)}")

ck.finish("columns_threads", work)
