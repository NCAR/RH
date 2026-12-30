#!/usr/bin/env python3
"""End-to-end test of formal_solution.source = "bezier2_path" (N-92, N-93).

usage: bezier2_path.py --rh PATH [--src DIR] [--work DIR] [-v]

The G2 step (bezier_g2.c, N-91) in the 2-D and 3-D short characteristics:

  2d  an inhomogeneous 8x82 atmosphere (make_perturbed_atmos.py from
      FALC_03x82, the defaults of the script), H passive in LTE and Ca II
      active, converged to ITER_LIMIT 1e-2 (the run must converge);
  3d  the example FALC_04x04x82, the same atoms, two iterations.

Each is compared with tests/data/bezier2_path_ref.json: populations of Ca II
and J on a grid of strides (fingerprint below), written by the scratch
prototype of G2 (the B-157 experiment, src 148897c + b157.diff, RH_B157=g2,
evidence/s15-b157fix) on the same configurations, which integrated the
moments by quadrature (about 1e-12) where N-91 uses tables (about 1e-9).
On these values the two agree to 2.6e-8 (2d, J; 1.0e-8 for n; 3d 2e-9); the
default "bezier3" differs from the reference by 0.11 (2d, n) to 0.26 (3d, n),
and the prototype's "bezier3" is identical to the bit to this program's. The
tolerance, 1e-6 relative, is 40 times the measured difference and leaves room
for the rounding differences of the compilers (gcc, icx), while a run that
does not take the G2 step fails by five orders of magnitude.

  1d  (N-93) the example rhf1d (FALC_82), the same atoms, converged to
      ITER_LIMIT 1e-3 with "bezier2_path" and with "bezier3" (the run must
      converge; the background scattering is iterated, so the wavelengths of
      high albedo take the linear solver, N-52). No prototype exists in 1-D:
      the G2 run must differ from the "bezier3" one (the step was taken;
      at least DIFF_1D) and agree with it to RTOL_1D, the size of the
      difference of two discretizations of one problem.

Needs numpy and h5py (status 77, skipped, without them). Exit status 0 = pass.
"""
import json
import os
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

try:
    import numpy as np
    import h5py  # noqa: F401
except ImportError:
    print("bezier2_path: numpy or h5py is not installed: skipped")
    sys.exit(77)

from rhtest import h5out
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.keywords import H6_CAII
from rhtest.run import EXIT_OK, convert_keywords, execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d", "rhsc3d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
HERE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(os.path.dirname(HERE), "data", "bezier2_path_ref.json")
RTOL = 1.0e-6

COMMON = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("PRINT_CPU", "FALSE"),
          ("KURUCZ_DATA", "none"), ("N_THREADS", "2"), ("S_INTERPOLATION", "S_BEZIER3"),
          ("OPACITY_OUTPUT", "none"), ("RADRATE_OUTPUT", "none"), ("COLLRATE_OUTPUT", "none"),
          ("DAMPING_OUTPUT", "none")]
CASES = {
    "2d": ("rhsc2d", a.rhsc2d, COMMON + [("ATMOS_FILE", "pert_08x82.atmos"), ("N_MAX_ITER", "60"),
                                         ("ITER_LIMIT", "1.0E-2")]),
    "3d": ("rhsc3d", a.rhsc3d, COMMON + [("N_MAX_ITER", "2")]),
    "1d": ("rhf1d", a.rhf1d, COMMON + [("N_MAX_ITER", "100"), ("ITER_LIMIT", "1.0E-3")]),
}
RTOL_1D, DIFF_1D = 0.1, 1.0e-3  # measured 2.5e-2 (n_CA), 1.4e-2 (J); gcc, 2026-12-30


def fingerprint(d):
    """The values compared: n of Ca II and J, every 9th depth point, every 3rd column (and row), and for J every 23rd
    wavelength; flat lists in C order."""
    n = h5out.array(d, "state/atoms/CA/n")
    J = h5out.array(d, "state/radiation/J")
    sl = (slice(None, None, 9),) + (slice(None, None, 3),) * (n.ndim - 2)
    return {"n_CA": np.asarray(n[(slice(None),) + sl], float).ravel().tolist(),
            "J": np.asarray(J[(slice(None, None, 23),) + sl], float).ravel().tolist()}


def setup(name, source="bezier2_path"):
    geom, prog, kws = CASES[name]
    d = prepare(work, "g2_" + name + ("" if source == "bezier2_path" else "_" + source), geom, kws, H6_CAII)
    if name == "2d":
        r = subprocess.run([sys.executable, "-I", os.path.join(os.path.dirname(HERE), "make_perturbed_atmos.py"),
                            os.path.join(a.src, "Atmos", "FALC_03x82.atmos"), os.path.join(d, "pert_08x82.atmos"), "8"],
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r.returncode != 0:
            sys.exit("make_perturbed_atmos.py failed:\n" + r.stdout)
    convert_keywords(prog, d)
    path = os.path.join(d, "run.toml")
    with open(path) as f:
        text = f.read()
    for old, new in (('source = "bezier3"', f'source = "{source}"'),
                     ("background = true", "background = false")):    # (the background opacities: 100 MB)
        assert text.count(old) == 1, f"run.toml: no single {old}"
        text = text.replace(old, new)
    with open(path, "w") as f:
        f.write(text)
    return prog, d


with open(REF) as f:
    ref = json.load(f)

for name in ("2d", "3d"):
    prog, d = setup(name)
    r = execute(prog, d, ["-i", "run.toml"], timeout=600)
    if name == "2d":
        ck.check(r.returncode == EXIT_OK and "Converged in" in r.stdout,
                 "2d: the run with bezier2_path converges", f"(status {r.returncode})")
    else:
        ck.check(r.ran, "3d: the run with bezier2_path runs its two iterations", f"(status {r.returncode})")
    if not r.ran:
        continue
    fp = fingerprint(d)
    for q in ("n_CA", "J"):
        x, y = np.array(fp[q]), np.array(ref[name][q])
        if x.shape != y.shape:
            ck.check(False, f"{name}: {q} has the shape of the reference", f"({x.shape} against {y.shape})")
            continue
        rel = float(np.max(np.abs(x - y) / np.abs(y))) if np.all(y != 0) else float("inf")
        ck.check(rel <= RTOL, f"{name}: {q} agrees with the G2 prototype to {RTOL:g}",
                 f"(largest relative difference {rel:.3e} over {x.size} values)")

# --- 1-D (N-93): converges, differs from "bezier3", close to it -- --
fp = {}
for source in ("bezier2_path", "bezier3"):
    prog, d = setup("1d", source)
    r = execute(prog, d, ["-i", "run.toml"], timeout=600)
    ck.check(r.returncode == EXIT_OK and "Converged in" in r.stdout,
             f"1d: the run with {source} converges", f"(status {r.returncode})")
    if r.ran:
        fp[source] = fingerprint(d)
if len(fp) == 2:
    for q in ("n_CA", "J"):
        x, y = np.array(fp["bezier2_path"][q]), np.array(fp["bezier3"][q])
        ok = x.shape == y.shape and np.all(np.isfinite(x)) and np.all(x > 0) and np.all(y > 0)
        rel = float(np.max(np.abs(x - y) / y)) if ok else float("inf")
        ck.check(ok and DIFF_1D <= rel <= RTOL_1D,
                 f"1d: {q} of bezier2_path differs from bezier3 by {DIFF_1D:g} to {RTOL_1D:g}",
                 f"(largest relative difference {rel:.3e} over {x.size} values)")

ck.finish("bezier2_path", work)
