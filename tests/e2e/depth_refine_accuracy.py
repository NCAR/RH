#!/usr/bin/env python3
"""End-to-end test of the accuracy of the refinement of the depth grid of `rh` (Q-172): atmosphere.depth_refine, plane_1d.

usage: depth_refine_accuracy.py --rh PATH [--src DIR] [--work DIR] [-v]

The input is FALC_82 resampled (PCHIP, as the refinement interpolates: log T, log ne, log nH, v and vturb linear) onto N = 82 points uniform in height,
as a simulation column is. The reference is that input interpolated onto 16 N uniform points (it agrees with 32 N to about 5e-4 at >= 100 nm);
U is the input, B(M) its refinement to M points (tau_max beyond the bottom), U2 the input on 2 N uniform points. At the ray with the largest mu,
everything converged to 1e-5 (and with 2 rays, which is what makes the test affordable), largest relative |dI| against the reference:
 a. B(N) has less than half of U's error at >= 100 nm;
 b. B(N) has less than 1e-3 times U's error below 100 nm (the transition region, which the uniform column does not resolve);
 c. B(2N) has less error than U2 at >= 100 nm.
All the numbers are printed.

Needs h5py and numpy (exit status 77, ctest: skipped, without). Exit status 0 = pass."""
import argparse
import os
import re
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
from rhtest.run import EXIT_FATAL, EXIT_NOT_CONVERGED, EXIT_OK, execute, fresh_dir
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
NX, NY, NT, HOT = 2, 3, 1, 4
TMAX = 9.08e4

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


def refine_lines(points=None, tau_max=None, enabled=True, cut=None):
    """The lines of [atmosphere]: the refinement (None: the key is left out) and the cut."""
    t = ""
    if cut is not None:
        t += "depth_cut.t_max = %r\n" % cut
    if enabled is not None:
        t += "depth_refine.enabled = %s\n" % ("true" if enabled else "false")
    if points is not None:
        t += "depth_refine.points = %d\n" % points
    if tau_max is not None:
        t += "depth_refine.tau_max = %r\n" % tau_max
    return t


def toml(geometry, atmos, atm="", columns="", threads=1, atoms=ATOMS, extra="", tight=False):
    """The 1-D toy case of the harness as a columns run (geometry "columns", atmosphere = the cube) or a plane_1d run (atmosphere = a
    MULTI file); atm: more lines of [atmosphere]."""
    t = '[run]\ngeometry = "%s"\nthreads = %d\nstop_file = "STOP_RH"\n\n[atmosphere]\nfile = "%s"\n%s' % (geometry, threads, atmos, atm)
    if columns:
        t += "\n[columns]\n%s\n" % columns.strip()
    t += """
[abundances]
file = "../../Atoms/abundance.input"

[angles]
n_rays = 5

[background.scattering]
n_max_scatter = 2

[data]
dir = "../../Atoms"

[formal_solution]
source = "bezier3"

[lines]
vmicro_kms = 3.0
vmacro_threshold_kms = 0

[wavelengths]
vacuum_to_air = true

[prd]
n_max_iter = 3
angle_dependence = "averaged"

[solver]
n_max_iter = 60
iter_limit = 1.0e-2

[output]
stats = true
"""
    if tight:  # (the iteration error must be far below the error of the grids; 2 rays: the cost)
        t = t.replace("iter_limit = 1.0e-2", "iter_limit = 1.0e-5").replace("n_max_iter = 60", "n_max_iter = 300").replace("n_rays = 5", "n_rays = 2")
    return t + species(atoms) + extra


def setup(name, text, cube=None, files=()):
    d = fresh_dir(work, name)
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text)
    if cube:
        os.symlink(cube, os.path.join(d, "cube.h5"))
    for fn, content in files:
        with open(os.path.join(d, fn), "w") as f:
            f.write(content)
    return d


def run(d, args=(), timeout=1800):
    return execute(a.rh, d, args=("-i", "run.toml") + tuple(args), timeout=timeout)


def same(x, y):
    if x.dtype.kind in "fc":
        return np.array_equal(x, y, equal_nan=True)
    return np.array_equal(x, y)


# --- the MULTI atmosphere: read, and written again (a subsample, a velocity) ------------------------------------------

def read_multi(path):
    lines = [l.split() for l in open(path) if l.strip() and not l.lstrip().startswith("*")]
    n = int(lines[3][0])
    rows = np.array([[float(x) for x in l] for l in lines[4:4 + n]])
    nh = np.array([[float(x) for x in l] for l in lines[4 + n:4 + 2 * n]])
    return dict(id=lines[0][0], scale=" ".join(lines[1]), g=lines[2][0], dscale=rows[:, 0], T=rows[:, 1], ne=rows[:, 2], v=rows[:, 3], vt=rows[:, 4], nh=nh)


def write_multi(m, idx=None):
    idx = np.arange(m["dscale"].size) if idx is None else np.asarray(idx)
    s = "%s\n  %s\n*\n* lg g\n  %s\n*\n* Ndep\n  %d\n*\n*\n" % (m["id"], m["scale"], m["g"], idx.size)
    for k in idx:
        s += "  %.10E %.10E %.10E %.10E %.10E\n" % (m["dscale"][k], m["T"][k], m["ne"][k], m["v"][k], m["vt"][k])
    s += "*\n* Hydrogen populations\n"
    for k in idx:
        s += "  " + " ".join("%.10E" % x for x in m["nh"][k]) + "\n"
    return s


def result(d):
    with h5py.File(os.path.join(d, "result.h5"), "r") as f:
        at = f["atmosphere"]
        return dict(I=f["spectrum/I"][()], lam=f["lambda_air"][()], tau=at["tau_ref"][()], T=at["T"][()], ne=at["ne"][()], v=at["v_z"][()],
                    cmass=at["cmass"][()], z=f["depth"][()], attrs=dict(at.attrs), mu=f["rays/mu_z"][()])


def oned(name, m, atm, idx=None, timeout=1800, tight=False):
    """A plane_1d run of the MULTI atmosphere m; returns (directory, run result)."""
    d = setup(name, toml("plane_1d", "atm.atmos", atm=atm, tight=tight), files=(("atm.atmos", write_multi(m, idx)),))
    return d, run(d, timeout=timeout)


def relmax(I, Iref, ray, lam=None, lam_min=0.0):
    s = slice(None) if lam is None else (lam >= lam_min)
    return float(np.max(np.abs(I[s, ray] - Iref[s, ray]) / np.abs(Iref[s, ray])))


def prelim_seconds(text):
    m = re.search(r"the preliminary set-up took ([0-9.]+) s", text)
    return float(m.group(1)) if m else None


M0 = read_multi(FALC)
N = M0["dscale"].size
d0, r0 = oned("base", M0, "", tight=True)
ck.check(r0.returncode == EXIT_OK, "plane_1d, FALC_82: ends with status 0", f"(status {r0.returncode})\n{r0.tail(10)}")
B0 = result(d0)
RAY = int(np.argmax(np.abs(B0["mu"])))   # disk centre

# --- the accuracy ---------------------------------------------------------------------------------------------------------

def pchip(x, y, xn):
    """Monotone cubic Hermite interpolation (Fritsch-Butland slopes, the end slopes of Moler), x ascending; the values outside are the end values."""
    h, dl = np.diff(x), np.diff(y) / np.diff(x)
    d = np.zeros(x.size)
    w1, w2 = 2 * h[1:] + h[:-1], h[1:] + 2 * h[:-1]
    ok = dl[:-1] * dl[1:] > 0
    d[1:-1][ok] = ((w1 + w2) / (w1 / np.where(ok, dl[:-1], 1) + w2 / np.where(ok, dl[1:], 1)))[ok]

    def end(h0, h1, d0, d1):
        e = ((2 * h0 + h1) * d0 - h0 * d1) / (h0 + h1)
        return 0.0 if e * d0 <= 0 else (3 * d0 if d0 * d1 < 0 and abs(e) > abs(3 * d0) else e)

    d[0], d[-1] = end(h[0], h[1], dl[0], dl[1]), end(h[-1], h[-2], dl[-1], dl[-2])
    k = np.clip(np.searchsorted(x, xn) - 1, 0, x.size - 2)
    t = np.clip((xn - x[k]) / h[k], 0.0, 1.0)
    return ((2 * t**3 - 3 * t**2 + 1) * y[k] + (t**3 - 2 * t**2 + t) * h[k] * d[k] + (-2 * t**3 + 3 * t**2) * y[k + 1] + (t**3 - t**2) * h[k] * d[k + 1])


def on_height(m, n, name):
    """The column m (a MULTI atmosphere on a height scale, top first) on n points uniform in height: log T, log ne and log nH, v and vturb linear."""
    h = m["dscale"]
    hu = np.linspace(h[0], h[-1], n)
    f = lambda y, log: (np.exp if log else (lambda v: v))(pchip(h[::-1], (np.log if log else (lambda v: v))(y[::-1]), hu[::-1]))[::-1]  # noqa: E731
    return dict(m, id=name, scale="Height scale", dscale=hu, T=f(m["T"], 1), ne=f(m["ne"], 1), v=f(m["v"], 0), vt=f(m["vt"], 0),
                nh=np.array([f(m["nh"][:, j], 1) for j in range(6)]).T)


hF = B0["z"] / 1000.0                                   # the height of the points of FALC_82 [km], top first
UIN = on_height(dict(M0, dscale=hF), N, "uniform%d" % N)
runs = {}
for tag, m, atm in (("ref", on_height(UIN, 16 * N, "ref"), ""), ("U", UIN, ""), ("U2", on_height(UIN, 2 * N, "u2"), ""), ("BN", UIN, refine_lines(N, 1.0e12)),
                    ("B2N", UIN, refine_lines(2 * N, 1.0e12))):
    d, r = oned("acc_" + tag, m, atm, tight=True)
    ck.check(r.returncode == EXIT_OK, "accuracy, %s: ends with status 0" % tag, f"({r.returncode})\n{r.tail(10)}")
    runs[tag] = result(d)
Rf = runs["ref"]
ck.check(all(same(Rf["lam"], runs[t]["lam"]) for t in runs), "accuracy: the wavelength grid is the same in all runs", "")
lo = Rf["lam"] < 100.0


def errs(X):
    e = np.abs(X["I"][:, RAY] - Rf["I"][:, RAY]) / np.abs(Rf["I"][:, RAY])
    return float(e[~lo].max()), float(e[lo].max()), float(np.median(e[~lo]))


E = {t: errs(runs[t]) for t in runs if t != "ref"}
print("accuracy (input: FALC_82 on N = %d points uniform in height; reference %d points; disk-centre ray %d, mu = %.3f; converged to 1e-5):" % (N, 16 * N, RAY, abs(B0["mu"][RAY])))
print("   relative |dI|                        points  hot(>1e4 K)  max >= 100 nm  max < 100 nm  median >= 100 nm")
for t, label in (("U", "U   the input"), ("U2", "U2  input on 2N uniform points"), ("BN", "B(N)  refined to N"), ("B2N", "B(2N) refined to 2N")):
    print("   %-36s %5d  %8d     %.3e    %.3e    %.3e" % ((label, runs[t]["T"].size, int((runs[t]["T"] > 1e4).sum())) + E[t]))
ck.check(E["BN"][0] < 0.5 * E["U"][0], "accuracy: B(N) has less than half of U's error at >= 100 nm", "%.3e vs %.3e (ratio %.3f)" % (E["BN"][0], E["U"][0], E["BN"][0] / E["U"][0]))
ck.check(E["BN"][1] < 1e-3 * E["U"][1], "accuracy: B(N) has less than 1e-3 of U's error below 100 nm", "%.3e vs %.3e (ratio %.3g)" % (E["BN"][1], E["U"][1], E["BN"][1] / E["U"][1]))
ck.check(E["B2N"][0] < E["U2"][0], "accuracy: B(2N) has less error at >= 100 nm than 2N uniform points (U2)", "%.3e vs %.3e (ratio %.3f)" % (E["B2N"][0], E["U2"][0], E["B2N"][0] / E["U2"][0]))

ck.finish("depth_refine_accuracy", work)
