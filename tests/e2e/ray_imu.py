#!/usr/bin/env python3
"""End-to-end test of ray mode after a main run with full angle-dependent PRD (N-78, B-114, B-120), 1-D.

usage: ray_imu.py --rh PATH [--src DIR] [--work DIR] [-v]

The incoming directions of the angle-dependent PRD integral of a ray run are those of the main run (the
quadrature that made its Imu), which the main run writes to state.h5 (/radiation/prd_rays); the ray's own
direction is only the outgoing one. The test (1-D, Ca II, FALC_82, the TOML case):

 1. acceptance: a main run with a Gauss-Legendre set (3 rays) and ray runs at the main run's own directions
    (the cosines of state.h5 written with %.17g) reproduce the main run's emergent intensity of those rays to
    the convergence of the main run: the largest relative difference over the wavelengths, for the main run
    at solver.iter_limit X and at X / 10, must shrink with it (the numbers are printed);
 2. a sweep of ray runs over mu between and beyond the main run's nodes (printed, no criterion): the intensity
    at the core of the line against mu, its smoothness, and the ray runs of a main run with the hybrid
    ("approximate") and the angle-averaged treatment at some of the same mu;
 3. refusals, status 70 with a message: a state file without /radiation/prd_rays, an Imu file of a main run
    with another number of rays than the state file's (the message names the Imu file and the state file),
    an Imu file without a header, one with a record count of 0 (each with the Imu in a file and in memory);
 4. a main run with one ray: ray mode runs (B-120: it took the main run's intensity for its own direction
    before), with the Imu in a file or in memory, and the same spectrum.

Python 3 standard library, h5py and numpy. Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import h5py
import numpy as np

from rhtest import h5cmp, tomlcases
from rhtest.check import Checker
from rhtest.cli import parse, prog
from rhtest.run import EXIT_FATAL, copy_dir, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

LIMIT = 1.0e-3
RAYS = 3
CAII = '{ file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" }'


def squash(text):
    return " ".join(text.split())


def edits(*pairs):
    def apply(text):
        for old, new in pairs:
            assert text.count(old) == 1, old
            text = text.replace(old, new, 1)
        return text
    return apply


def main_run(name, rays, limit, prd="full"):
    """The main run: 1-D, `rays` Gauss-Legendre rays, the Imu in a file (so that a ray run can read it)."""
    e = edits(('angle_dependence = "averaged"', f'angle_dependence = "{prd}"'),
              ("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", f"[solver]\nn_max_iter = 400\niter_limit = {limit:.1e}"),
              ("[angles]\nn_rays = 5", f"[angles]\nn_rays = {rays}"))
    jgas = [edits(("j = true\n", "j = true\njgas = true\n"))] if prd == "approximate" else []   # the hybrid ray needs Jgas
    d = tomlcases.setup(work, name, "1d_nofield", "toml", edits=[e] + jgas)
    r = execute(prog(a.rhf1d, "1d"), d, ["run.toml"], timeout=3000)
    ck.check(r.ran, f"main run {name} ({rays} rays, {prd}, iter_limit {limit:.0e}) ran",
             f"(status {r.returncode})\n{r.tail(15)}")
    return d


def prd_rays(d):
    with h5py.File(os.path.join(d, "state.h5")) as f:
        return {k: f["radiation/prd_rays/" + k][()] for k in ("mux", "muy", "muz", "wmu")}


def main_I(d):
    """The emergent intensity of the rays of the main run, (wavelength, ray)"""
    with h5py.File(os.path.join(d, "result.h5")) as f:
        return f["spectrum/I"][()]


def ray_dir(name, main, mu, store="file"):
    """A copy of the main run set up as a ray run at muz = mu from its state.h5 (the populations of Ca II, J and
    the Imu.dat of the run, which the run reads from a file or into memory)."""
    d = copy_dir(work, name, main)
    for f in ("rays.h5", "result.h5"):
        if os.path.exists(os.path.join(d, f)):
            os.remove(os.path.join(d, f))
    text = open(os.path.join(d, "run.toml")).read()
    text = edits((CAII, CAII.replace("zero_radiation", "old_populations")),
                 ("[run]\n", '[run]\nmode = "ray"\n'),
                 ("[output]\n", '[restart]\nstate_file = "state.h5"\nimu_file = "Imu.dat"\nj = true\n\n'
                                f'[ray]\nmuz = {mu:.17g}\n\n[output]\n'))(text)
    if store == "memory":
        text = edits(('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"'))(text)
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text)
    return d


def run_ray(d):
    return execute(prog(a.rhf1d, "1d"), d, ["run.toml"], timeout=3000)


def ray_I(d):
    path = os.path.join(d, "rays.h5")
    if not os.path.exists(path):
        return None
    with h5py.File(path) as f:
        g = [x for x in f if x.startswith("spectrum")]
        return f[g[0]]["I"][()].reshape(-1) if len(g) == 1 else None


def rel(x, y):
    return float(np.max(np.abs(x - y) / np.abs(y)))


def fails(label, r, d, needles):
    ok = r.returncode == EXIT_FATAL and ray_I(d) is None and all(n in squash(r.stdout) for n in needles)
    ck.check(ok, label, f"(status {r.returncode}, wanted 70 and {needles!r})\n{r.tail(8)}")


# --- 1. acceptance: a ray at a direction of the main run is the main run's ray, to its convergence
mains, diffs = {}, {}
for limit in (LIMIT, LIMIT / 10):
    d = main_run(f"main3_{limit:.0e}", RAYS, limit)
    mains[limit] = d
    q = prd_rays(d)
    with h5py.File(os.path.join(d, "result.h5")) as f:
        mu_z = f["rays/mu_z"][()]
    ck.check(np.array_equal(q["muz"], mu_z) and len(q["wmu"]) == RAYS and abs(q["wmu"].sum() - 1.0) < 1e-12,
             f"iter_limit {limit:.0e}: /radiation/prd_rays of state.h5 is the angle quadrature of the run "
             "(muz equal to rays/mu_z bit for bit, wmu sums to 1)")
    I = main_I(d)
    diffs[limit] = []
    for k in range(RAYS):
        rd = ray_dir(f"ray3_{limit:.0e}_{k}", d, float(q["muz"][k]))
        r = run_ray(rd)
        ck.check(r.ran and ray_I(rd) is not None, f"iter_limit {limit:.0e}: the ray at main direction {k} ran",
                 f"(status {r.returncode})\n{r.tail(10)}")
        if ray_I(rd) is not None:
            diffs[limit].append(rel(ray_I(rd), I[:, k]))
print("acceptance: largest relative difference of the ray run from the main run's ray, over the wavelengths")
print("  ray  mu_z       iter_limit %.0e   iter_limit %.0e   ratio" % (LIMIT, LIMIT / 10))
mu0 = prd_rays(mains[LIMIT])["muz"]
if all(len(v) == RAYS for v in diffs.values()):
    for k in range(RAYS):
        x, y = diffs[LIMIT][k], diffs[LIMIT / 10][k]
        print("  %d    %.6f   %.3e         %.3e         %.2f" % (k, mu0[k], x, y, y / x))
        ck.check(y < x, f"ray {k}: the difference from the main run shrinks with the main run's iter_limit "
                        f"({x:.2e} -> {y:.2e})")

# --- 2. the sweep, a report
main = mains[LIMIT / 10]
I = main_I(main)
with h5py.File(os.path.join(main, "result.h5")) as f:
    lam = f["lambda"][()]
core = int(np.argmin(np.abs(lam - 393.366)))    # the wavelength nearest to the core of Ca II K (nm)
nodes = [float(m) for m in prd_rays(main)["muz"]]
sweep = [0.05, 0.15, 0.3, 0.4, 0.6, 0.7, 0.85, 0.97]
full = {m: I[core, k] for k, m in enumerate(nodes)}
for i, mu in enumerate(sweep):
    rd = ray_dir(f"sweep_full_{i}", main, mu)
    r = run_ray(rd)
    ck.check(r.ran and ray_I(rd) is not None, f"sweep: the ray at mu = {mu} ran", f"(status {r.returncode})\n{r.tail(10)}")
    if ray_I(rd) is not None:
        full[mu] = float(ray_I(rd)[core])
others = {}
for prd in ("approximate", "averaged"):
    dm = main_run(f"main3_{prd}", RAYS, LIMIT, prd=prd)
    others[prd] = {}
    for mu in sorted(full):
        rd = copy_dir(work, f"sweep_{prd}_{mu}", dm)
        text = open(os.path.join(rd, "run.toml")).read()
        text = edits((CAII, CAII.replace("zero_radiation", "old_populations")),
                     ("[run]\n", '[run]\nmode = "ray"\n'),
                     ("[output]\n", f'[restart]\nstate_file = "state.h5"\nj = true\njgas = {"true" if prd == "approximate" else "false"}\n\n'
                                    f'[ray]\nmuz = {mu:.17g}\n\n[output]\n'))(text)
        with open(os.path.join(rd, "run.toml"), "w") as f:
            f.write(text)
        r = run_ray(rd)
        if r.ran and ray_I(rd) is not None:
            others[prd][mu] = float(ray_I(rd)[core])
        else:
            others[prd][mu] = float("nan")
            ck.check(False, f"sweep: the {prd} ray at mu = {mu} ran", f"(status {r.returncode})\n{r.tail(10)}")
print(f"sweep: Ca II K, wavelength index {core} ({lam[core]:.4f} nm), I in W m^-2 Hz^-1 sr^-1; full = the ray runs and, at the "
      "nodes of the main run, its own rays; approximate and averaged: ray runs after main runs of those treatments "
      "(the same in this static atmosphere: the hybrid treatment differs from the averaged one by the velocities)")
print("  mu        full           approximate    averaged       full/avg   approx/avg")
ms = sorted(full)
ratio = []
for m in ms:
    app, avg = others["approximate"].get(m), others["averaged"].get(m)
    ratio.append(full[m] / avg)
    print("  %.5f   %.6e   %.6e   %.6e   %.5f    %.5f   %s" % (m, full[m], app, avg, full[m] / avg, app / avg,
                                                                "(node)" if m in nodes else ""))
smooth = []
for j in range(1, len(ms) - 1):    # the change of the slope of full/averaged from one interval to the next (nonuniform grid)
    h0, h1 = ms[j] - ms[j - 1], ms[j + 1] - ms[j]
    smooth.append(abs((ratio[j + 1] - ratio[j]) / h1 - (ratio[j] - ratio[j - 1]) / h0) * (h0 + h1) / 2 / abs(ratio[j]))
if smooth:
    print("sweep: largest change of the slope d(full/averaged)/dmu from one interval to the next, relative to the "
          "ratio, times the mean interval: %.3e at mu = %.3f" % (max(smooth), ms[1 + int(np.argmax(smooth))]))
    print("sweep: the same at the nodes of the main run: %s" % ", ".join(
        "%.3e (mu = %.3f)" % (smooth[j - 1], ms[j]) for j in range(1, len(ms) - 1) if ms[j] in nodes))

# --- 3. refusals
main3 = mains[LIMIT]
mu1 = float(prd_rays(main3)["muz"][1])
for store in ("file", "memory"):
    d = ray_dir(f"no_rays_{store}", main3, mu1, store=store)
    with h5py.File(os.path.join(d, "state.h5"), "r+") as f:
        del f["radiation/prd_rays"]
    fails(f"a state file without /radiation/prd_rays, the Imu in a {store} store: status 70, the message names "
          "the dataset and the file", run_ray(d), d, ["radiation/prd_rays", "state.h5"])
other = main_run("main5_loose", 5, 1.0e-2)
for store in ("file", "memory"):
    d = ray_dir(f"count_{store}", main3, mu1, store=store)
    with open(os.path.join(other, "Imu.dat"), "rb") as f_in, open(os.path.join(d, "Imu.dat"), "wb") as f_out:
        f_out.write(f_in.read())
    fails(f"the Imu.dat of a main run with 5 rays and the state.h5 of one with 3, {store} store: status 70, the "
          "message names the Imu file and the state file", run_ray(d), d, ["Imu.dat", "state.h5", "ray mode"])
for store in ("file", "memory"):
    d = ray_dir(f"headerless_{store}", main3, mu1, store=store)
    path = os.path.join(d, "Imu.dat")
    with open(path, "rb") as f:
        raw = f.read()
    assert raw[:9] == b"RHSCRATCH", "the TOML main run writes a header"
    with open(path, "wb") as f:
        f.write(raw[4096:])
    fails(f"a headerless Imu.dat, {store} store: status 70 and a message about the header", run_ray(d), d, ["no header"])
    d = ray_dir(f"count0_{store}", main3, mu1, store=store)
    with open(os.path.join(d, "Imu.dat"), "r+b") as f:
        f.seek(48)
        f.write(bytes(8))
    fails(f"an Imu.dat with a record count of 0, {store} store: status 70 and a message about the count", run_ray(d), d,
          ["record count of 0"])

# --- 4. a main run with one ray (B-120): ray mode runs, the same in a file and in memory
main1 = main_run("main1", 1, 1.0e-2)
ck.check(len(prd_rays(main1)["muz"]) == 1, "the main run with one ray has one direction in /radiation/prd_rays")
res = {}
for store in ("file", "memory"):
    d = ray_dir(f"ray1_{store}", main1, 0.5, store=store)
    r = run_ray(d)
    ck.check(r.ran and ray_I(d) is not None, f"a main run with 1 ray, the Imu in a {store} store: ray mode runs",
             f"(status {r.returncode})\n{r.tail(10)}")
    res[store] = d
if all(ray_I(d) is not None for d in res.values()):
    ck.check(h5cmp.same(os.path.join(res["file"], "rays.h5"), os.path.join(res["memory"], "rays.h5")),
             "1 ray: the spectrum of the file store is that of the memory store")

ck.finish("ray_imu", work)
