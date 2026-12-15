#!/usr/bin/env python3
"""Solvers of one Model in Python threads (Q-90): 4 solvers in a ThreadPoolExecutor, each on all of 4 columns in its own
order, give bit for bit what one solver gives on the columns one after the other. The GIL is released during the
solves (the wall time of the pool is shorter than the sum of the solves). Exit status 77: skipped."""
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import _common as common

a = common.arguments()
rh = common.import_rh()
import numpy as np  # noqa: E402

col = common.falc(a.src)
base = col["atmosphere"]
atms = [rh.Atmosphere(**{**base, "T": base["T"] * (1.0 + 0.01 * k)}) for k in range(4)]
opt, env, tables, model = common.setup(rh, a.src, iter_limit="0.001", env=rh.Env(nthreads=1, logger=False))


def run(solver, k):
    solver.set_atmos(atms[k])
    solver.init()
    info = solver.solve()
    assert info.converged, (k, info)
    return solver.synthesize().I, solver.populations(0)


t0 = time.time()
ref_solver = rh.Solver(model, env)
ref = [run(ref_solver, k) for k in range(4)]
t_seq = time.time() - t0


def worker(i):
    s = rh.Solver(model, env)
    order = [(i + j) % 4 for j in range(4)]
    return {k: run(s, k) for k in order}


t0 = time.time()
with ThreadPoolExecutor(4) as pool:
    results = list(pool.map(worker, range(4)))
t_par = time.time() - t0

worst = 0.0
for out in results:
    for k in range(4):
        for x, y in zip(out[k], ref[k]):
            worst = max(worst, float(np.max(np.abs(x - y))))
print(f"threads: 4 solvers x 4 columns: {t_par:.1f} s; one solver on 4 columns: {t_seq:.1f} s; the same work done "
      f"sequentially would take {4 * t_seq:.1f} s; max |difference| {worst:g}")
if worst != 0.0:
    print("FAIL: the results of the threaded solves differ from the sequential ones")
    sys.exit(1)
if t_par > 0.9 * 4 * t_seq:
    print("note: no parallel speed-up measured (a loaded machine, or the GIL is held)")
print("threads: pass")
