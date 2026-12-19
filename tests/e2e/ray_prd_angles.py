#!/usr/bin/env python3
"""End-to-end test of ray mode with full angle-dependent PRD in 2-D, and of the warning about nearly
parallel directions (N-78, N-86).

usage: ray_prd_angles.py --rh PATH [--src DIR] [--work DIR] [-v]

 1. acceptance (2-D, Ca II, FALC_03x82, the angle set A2: two rays): ray runs at the main run's own directions
    (mux and muz of state.h5's /radiation/prd_rays written with %.17g; the ray's muy follows) reproduce the main
    run's emergent intensity of those rays to the convergence of the main run: the largest relative difference
    over the wavelengths and columns, for the main run at solver.iter_limit X and at X / 10, must shrink with it
    (the numbers are printed). A pair of the same direction is left out of the integral (the singular
    theta = 0 term), as in the main run;
 2. the warning of the near-parallel pair (a WARNING, once per run, 2-D and 3-D): a ray run at 5 degrees from a
    direction of the main run has it, naming the angle (5.00 degrees) and the pair; one at 25 degrees has not;
    a main run with 12 directions of which two are 7.8 degrees apart (2-D, SET_GL 6x1) has it (the run is stopped
    when the warning is printed, which is before the integral is computed: the run would take minutes), and the
    main run of 1. (A2: 70.5 degrees) has none. The 3-D sets (SET_GL 4x4: 8.0 degrees, SET_A4: 38.9) are checked
    by hand, not here (a 3-D main run with 64 directions is too long for a test);
 3. a state file of a main run with one direction (made here from the A2 run: its Imu and prd_rays cut to the first
    ray) and a ray at that direction in 2-D: an error that says no incoming direction differs from the outgoing
    one, not a division 0 / 0 (B-121); a ray at another direction runs.

Python 3 standard library, h5py and numpy. Exit status 0 = pass.
"""
import os
import struct
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import h5py
import numpy as np

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.cli import argv, parse, prog
from rhtest.run import EXIT_FATAL, copy_dir, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhsc2d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

LIMIT = 1.0e-3
CAII = '{ file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" }'
NEAR = "degrees apart"


def squash(text):
    return " ".join(text.split())


def edits(*pairs):
    def apply(text):
        for old, new in pairs:
            assert text.count(old) == 1, old
            text = text.replace(old, new, 1)
        return text
    return apply


def main_edits(angles, limit):
    return edits(('angle_dependence = "averaged"', 'angle_dependence = "full"'),
                 ("[solver]\nn_max_iter = 2\niter_limit = 1.0e-2", f"[solver]\nn_max_iter = 400\niter_limit = {limit:.1e}"),
                 ('[angles]\nset = "gl"\nn_inclination = 3\nn_azimuth = 2', f"[angles]\n{angles}"))


def main_run(name, limit, angles='set = "a2"'):
    d = tomlcases.setup(work, name, "2d", "toml", edits=[main_edits(angles, limit)])
    r = execute(prog(a.rhsc2d, "2d"), d, ["run.toml"], timeout=3000)
    ck.check(r.ran, f"2-D main run {name} (iter_limit {limit:.0e}) ran", f"(status {r.returncode})\n{r.tail(15)}")
    return d, r


def prd_rays(d):
    with h5py.File(os.path.join(d, "state.h5")) as f:
        return {k: f["radiation/prd_rays/" + k][()] for k in ("mux", "muy", "muz", "wmu")}


def ray_dir(name, main, mux, muz):
    d = copy_dir(work, name, main)
    for f in ("rays.h5", "result.h5"):
        if os.path.exists(os.path.join(d, f)):
            os.remove(os.path.join(d, f))
    text = open(os.path.join(d, "run.toml")).read()
    text = edits((CAII, CAII.replace("zero_radiation", "old_populations")),
                 ("[run]\n", '[run]\nmode = "ray"\n'),
                 ("[output]\n", '[restart]\nstate_file = "state.h5"\nimu_file = "Imu.dat"\nj = true\n\n'
                                f'[ray]\nmux = {mux:.17g}\nmuz = {muz:.17g}\n\n[output]\n'))(text)
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text)
    return d


def run_ray(d):
    return execute(prog(a.rhsc2d, "2d"), d, ["run.toml"], timeout=3000)


def ray_I(d):
    path = os.path.join(d, "rays.h5")
    if not os.path.exists(path):
        return None
    with h5py.File(path) as f:
        g = [x for x in f if x.startswith("spectrum")]
        return f[g[0]]["I"][()] if len(g) == 1 else None


def rotated(q, k, degrees):
    """A direction `degrees` away from the main run's direction k, towards +x (its muy stays positive)."""
    d = np.array([q["mux"][k], q["muy"][k], q["muz"][k]])
    e = np.array([1.0, 0.0, 0.0]) - d[0] * d
    e /= np.linalg.norm(e)
    t = np.cos(np.radians(degrees)) * d + np.sin(np.radians(degrees)) * e
    assert t[1] > 0
    return float(t[0]), float(t[2])


# --- 1. acceptance
mains, diffs = {}, {}
for limit in (LIMIT, LIMIT / 10):
    d, r = main_run(f"main_{limit:.0e}", limit)
    mains[limit] = d
    q = prd_rays(d)
    with h5py.File(os.path.join(d, "result.h5")) as f:
        I = f["spectrum/I"][()]
        ck.check(np.array_equal(q["mux"], f["rays/mu_x"][()]) and np.array_equal(q["muz"], f["rays/mu_z"][()]) and
                 np.array_equal(q["wmu"], f["rays/wmu"][()]),
                 f"iter_limit {limit:.0e}: /radiation/prd_rays of state.h5 is the angle quadrature of the run (bit for bit)")
    ck.check(NEAR not in r.stdout, f"iter_limit {limit:.0e}: SET_A2 (70.5 degrees apart): no warning of a near-parallel pair")
    diffs[limit] = []
    for k in range(len(q["wmu"])):
        rd = ray_dir(f"ray_{limit:.0e}_{k}", d, q["mux"][k], q["muz"][k])
        rr = run_ray(rd)
        ck.check(rr.ran and ray_I(rd) is not None, f"iter_limit {limit:.0e}: the ray at main direction {k} ran",
                 f"(status {rr.returncode})\n{rr.tail(10)}")
        ck.check(NEAR not in rr.stdout, f"iter_limit {limit:.0e}: the ray at main direction {k} (the same direction, left out) has no warning")
        if ray_I(rd) is not None:
            diffs[limit].append(float(np.max(np.abs(ray_I(rd) - I[:, k]) / np.abs(I[:, k]))))
print("acceptance (2-D, A2): largest relative difference of the ray run from the main run's ray")
print("  ray  (mux, muz)               iter_limit %.0e   iter_limit %.0e   ratio" % (LIMIT, LIMIT / 10))
q = prd_rays(mains[LIMIT])
if all(len(v) == len(q["wmu"]) for v in diffs.values()):
    for k in range(len(q["wmu"])):
        x, y = diffs[LIMIT][k], diffs[LIMIT / 10][k]
        print("  %d    (%+.6f, %.6f)    %.3e         %.3e         %.2f" % (k, q["mux"][k], q["muz"][k], x, y, y / x))
        ck.check(y < x, f"ray {k}: the difference from the main run shrinks with the main run's iter_limit ({x:.2e} -> {y:.2e})")

# --- 2. the warning
main = mains[LIMIT / 10]
q = prd_rays(main)
for degrees, warns in ((5.0, True), (25.0, False)):
    mux, muz = rotated(q, 0, degrees)
    rd = ray_dir(f"near_{degrees:g}", main, mux, muz)
    rr = run_ray(rd)
    ck.check(rr.ran and ray_I(rd) is not None, f"a ray {degrees:g} degrees from main direction 0 ran", f"(status {rr.returncode})\n{rr.tail(10)}")
    text = squash(rr.stdout)
    if warns:
        ck.check(rr.stdout.count(NEAR) == 1 and "only 5.00 degrees apart" in text and "incoming direction 0" in text,
                 "a ray 5 degrees from a main direction: one warning, naming 5.00 degrees and the incoming direction 0",
                 rr.tail(10))
    else:
        ck.check(NEAR not in text, "a ray 25 degrees from a main direction: no warning")
# a main run with a pair 7.8 degrees apart: SET_GL 6x1 (12 directions); stopped at the warning
d = tomlcases.setup(work, "main_gl6x1", "2d", "toml",
                    edits=[edits(('angle_dependence = "averaged"', 'angle_dependence = "full"'),
                                 ('n_inclination = 3\nn_azimuth = 2', "n_inclination = 6\nn_azimuth = 1"))])
cmd = argv(prog(a.rhsc2d, "2d"), "run.toml")
proc = subprocess.Popen([os.path.abspath(a.rhsc2d)] + cmd[1:], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
seen = []
try:
    for line in proc.stdout:
        seen.append(line)
        if NEAR in line:
            break
finally:
    proc.kill()
    proc.wait()
    proc.stdout.close()
text = squash("".join(seen))
ck.check("only 7.8" in text and NEAR in text, "a main run with SET_GL 6x1 (two directions 7.8 degrees apart): the warning, naming the angle",
         "".join(seen[-12:]))

# --- 3. a main run with one direction: forged from the A2 run
one = copy_dir(work, "main_one", main)
with h5py.File(os.path.join(one, "state.h5"), "r+") as f:
    for k in ("mux", "muy", "muz", "wmu"):
        v = f["radiation/prd_rays/" + k][()]
        del f["radiation/prd_rays/" + k]
        f.create_dataset("radiation/prd_rays/" + k, data=v[:1])
path = os.path.join(one, "Imu.dat")
with open(path, "rb") as f:
    raw = f.read()
head, body = bytearray(raw[:4096]), raw[4096:]
recsize, count = struct.unpack_from("<QQ", head, 40)
rows = [body[i * recsize:(i + 1) * recsize] for i in range(count)]
assert count % 4 == 0                           # 2 rays: rows 2 (p * 2 + mu) + t; one ray: rows 2 p + t
keep = [r for i, r in enumerate(rows) if (i // 2) % 2 == 0]
struct.pack_into("<Q", head, 48, len(keep))
with open(path, "wb") as f:
    f.write(bytes(head) + b"".join(keep))
os.environ.pop("RH_H5_CHECK", None)    # the forged state.h5 (datasets cut with h5py) is not a netCDF file any more
rd = ray_dir("one_same", one, float(q["mux"][0]), float(q["muz"][0]))
text = squash(run_ray(rd).stdout)
ck.check("No incoming direction of the angle-dependent PRD integral differs from the outgoing direction" in text,
         "a state with one direction and a ray at it (2-D): the error says no incoming direction differs", text[-400:])
mux, muz = rotated(q, 0, 30.0)
rd = ray_dir("one_other", one, mux, muz)
rr = run_ray(rd)
ck.check(rr.ran and ray_I(rd) is not None, "a state with one direction and a ray 30 degrees from it (2-D): runs",
         f"(status {rr.returncode})\n{rr.tail(10)}")

ck.finish("ray_prd_angles", work)
