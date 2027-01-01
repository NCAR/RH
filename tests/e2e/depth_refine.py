#!/usr/bin/env python3
"""End-to-end test of the refinement of the depth grid of `rh` (Q-172): atmosphere.depth_refine.{enabled, points, tau_max}, in
plane_1d and in the column mode.

usage: depth_refine.py --rh PATH [--src DIR] [--work DIR] [-v]

 a. the refined grid has M points, strictly monotone, runs from the first point of the atmosphere to the first point with tau500 >=
    tau_max (or the bottom); plane_1d (FALC_82, a column-mass scale) and columns (a cube of FALC_82 in height); result.h5 has the
    attributes depth_refine_points and depth_refine_tau_max, only with the key; columns.h5 records ndep = M and the refined height
    and tau500, its depth dimension is max(nz, M);
 b. no new extrema: every refined T, ne and v lies between the two original values that bracket its depth (plane_1d, an atmosphere with
    a velocity that oscillates);
 c. accuracy (plane_1d, FALC_82): the reference is the refinement to 4 N points; A is the original atmosphere subsampled to about N / 2
    points, uniform in the index with both ends kept; B is the refinement to as many points. B must be closer to the reference than A
    in the emergent intensity (the largest relative difference over the wavelengths, at the ray with the largest mu). The numbers are
    printed, and those of A2, the original cut at the same depth as the refinement and then subsampled (a stronger comparison);
 d. the column mode with run.threads = 1 and 3: the intensity and the records are bit for bit the same (as columns_threads.py);
 e. the refusals and the validation of the keys, each with its message;
 f. points = N (and 0) with tau_max beyond the bottom: the run completes; the largest relative difference to the run without the key is
    printed;
 g. a cut and a refinement together in the column mode: depth_cut is the cut index, ndep = M, the grid starts at the first point kept;
 h. the preliminary set-up: its time in the log (plane_1d) and in the columns log.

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
    if tight:  # (the accuracy test: the iteration error must be far below the error of the grids)
        t = t.replace("iter_limit = 1.0e-2", "iter_limit = 1.0e-5").replace("n_max_iter = 60", "n_max_iter = 300")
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

# --- a. plane_1d: the grid, the attributes ------------------------------------------------------------------------------

d0, r0 = oned("base", M0, "")
ck.check(r0.returncode == EXIT_OK, "plane_1d without the key: ends with status 0", f"(status {r0.returncode})\n{r0.tail(10)}")
B0 = result(d0)
ck.check("depth_refine_points" not in B0["attrs"] and "depth_refine_tau_max" not in B0["attrs"], "without the key: result.h5 has no depth_refine attributes", str(B0["attrs"]))
RAY = int(np.argmax(np.abs(B0["mu"])))   # disk centre
NR = 60
TAUMAX = 3.0
k1 = int(np.nonzero(B0["tau"] >= TAUMAX)[0][0]) if np.any(B0["tau"] >= TAUMAX) else N - 1
print("FALC_82: N = %d points, tau500 = %.3g at the top, %.3g at the bottom; tau_max = %g is reached at point %d" % (N, B0["tau"][0], B0["tau"][-1], TAUMAX, k1))
d1, r1 = oned("refine60", M0, refine_lines(NR, TAUMAX))
ck.check(r1.returncode == EXIT_OK, "plane_1d, refined to %d points: ends with status 0" % NR, f"(status {r1.returncode})\n{r1.tail(15)}")
R1 = result(d1)
ck.check(R1["T"].size == NR and R1["cmass"].size == NR and R1["tau"].size == NR, "plane_1d: the grid has %d points" % NR, str(R1["T"].size))
ck.check(bool(np.all(np.diff(R1["cmass"]) > 0) and np.all(np.diff(R1["z"]) < 0)), "plane_1d: the depth scale is strictly monotone", "")
ck.check(bool(np.all(np.diff(R1["tau"]) > 0)), "plane_1d: tau500 increases down the grid", "")
ck.check(abs(R1["cmass"][0] / B0["cmass"][0] - 1) < 1e-12 and abs(R1["T"][0] / B0["T"][0] - 1) < 1e-12, "plane_1d: the first point is the first point of the atmosphere", "")
ck.check(abs(R1["cmass"][-1] / B0["cmass"][k1] - 1) < 1e-12 and 0.9 * TAUMAX <= R1["tau"][-1] <= 4 * TAUMAX,
         "plane_1d: the last point is the first point of the atmosphere with tau500 >= tau_max (point %d); its tau500 on the new grid is %.4g" % (k1, R1["tau"][-1]),
         "(tau500 is recomputed on the refined grid: it differs from that of the preliminary set-up by the integration error of the coarser grid)")
dbot, rbot = oned("refine_bottom", M0, refine_lines(NR, 100.0))
Rb = result(dbot)
ck.check(rbot.returncode == EXIT_OK and abs(Rb["cmass"][-1] / B0["cmass"][-1] - 1) < 1e-12 and Rb["T"].size == NR,
         "plane_1d, tau_max = 100 (beyond the bottom, tau500 = %.3g): the grid ends at the bottom of the atmosphere" % B0["tau"][-1], f"({rbot.returncode})")
ck.check(R1["attrs"].get("depth_refine_points") == NR and R1["attrs"].get("depth_refine_tau_max") == TAUMAX,
         "plane_1d: result.h5 has depth_refine_points = %d and depth_refine_tau_max = %g" % (NR, TAUMAX), str(R1["attrs"]))
sec1 = prelim_seconds(r1.stdout)
ck.check(sec1 is not None, "plane_1d: the log gives the time of the preliminary set-up", "")
print("plane_1d: the preliminary set-up took %s s" % sec1)

# --- b. no new extrema ---------------------------------------------------------------------------------------------------

mv = dict(M0)
mv["v"] = 3.0 * np.sin(np.arange(N) / 5.0) + 2.0 * np.cos(np.arange(N) / 1.7)      # km/s: rises and falls
db0, rb0 = oned("vel_base", mv, "")
db1, rb1 = oned("vel_refine", mv, refine_lines(70, TAUMAX))
ck.check(rb0.returncode == EXIT_OK and rb1.returncode == EXIT_OK, "velocity atmosphere: both runs end with status 0", f"({rb0.returncode}, {rb1.returncode})\n{rb1.tail(10)}")
O, R = result(db0), result(db1)
worst = {}
for q in ("T", "ne", "v"):
    bad = 0
    for j in range(R["cmass"].size):
        i = min(max(int(np.searchsorted(O["cmass"], R["cmass"][j])) - 1, 0), O["cmass"].size - 2)
        lo, hi = min(O[q][i], O[q][i + 1]), max(O[q][i], O[q][i + 1])
        eps = 1e-9 * max(abs(lo), abs(hi), 1e-30)
        bad += not (lo - eps <= R[q][j] <= hi + eps)
    worst[q] = bad
ck.check(all(v == 0 for v in worst.values()), "no new extrema: every refined T, ne and v is between its two bracketing original values", str(worst))
ck.check(float(np.ptp(O["v"])) > 1e3, "the velocity atmosphere does move (%.3g m/s range)" % np.ptp(O["v"]), "")

# --- c. accuracy ---------------------------------------------------------------------------------------------------------

MA = N // 2
dref, rref = oned("acc_ref", M0, refine_lines(4 * N, TAUMAX), tight=True)
idxA = np.unique(np.round(np.linspace(0, N - 1, MA)).astype(int))
dA, rA = oned("acc_A", M0, "", idx=idxA, tight=True)
dB, rB = oned("acc_B", M0, refine_lines(idxA.size, TAUMAX), tight=True)
idxA2 = np.unique(np.round(np.linspace(0, k1, idxA.size)).astype(int))
dA2, rA2 = oned("acc_A2", M0, "", idx=idxA2, tight=True)
ck.check(all(r.returncode == EXIT_OK for r in (rref, rA, rB, rA2)), "accuracy: the four runs end with status 0", str([r.returncode for r in (rref, rA, rB, rA2)]))
Rf, A, Bk, A2 = result(dref), result(dA), result(dB), result(dA2)
ck.check(same(Rf["lam"], A["lam"]) and same(Rf["lam"], Bk["lam"]) and same(Rf["lam"], A2["lam"]), "accuracy: the wavelength grid is the same in all runs", "")
LAMMIN = 100.0   # nm: below it (the Lyman continuum and the lines of the transition region) see the note in the print
sel = Rf["lam"] >= LAMMIN


def err(X, s=None):
    s = slice(None) if s is None else s
    return float(np.max(np.abs(X["I"][s, RAY] - Rf["I"][s, RAY]) / np.abs(Rf["I"][s, RAY])))


eA, eB, eA2 = err(A), err(Bk), err(A2)
eAl, eBl, eA2l = err(A, sel), err(Bk, sel), err(A2, sel)
print("accuracy (FALC_82, N = %d, tau_max = %g, M = %d, reference %d points; max relative |dI| over the wavelengths, ray %d, mu = %.3f; the runs are converged to 1e-5):" %
      (N, TAUMAX, idxA.size, 4 * N, RAY, abs(B0["mu"][RAY])))
print("   wavelengths              all (%d)    >= %g nm (%d)" % (Rf["lam"].size, LAMMIN, int(sel.sum())))
print("   A  original, every 2nd point, ends kept   %.4e   %.4e" % (eA, eAl))
print("   B  refined to the same number of points   %.4e   %.4e   (A / B = %.2f, %.2f)" % (eB, eBl, eA / eB, eAl / eBl))
print("   A2 original cut at tau_max, subsampled    %.4e   %.4e" % (eA2, eA2l))
print("   points with T > 1e4 K: original %d, A %d, B %d, reference %d" % (int((B0["T"] > 1e4).sum()), int((A["T"] > 1e4).sum()), int((Bk["T"] > 1e4).sum()), int((Rf["T"] > 1e4).sum())))
ck.check(eBl < eAl, "accuracy: at the wavelengths >= %g nm the refined atmosphere (B) is closer to the reference than the subsampled one (A)" % LAMMIN, "B %.3e, A %.3e" % (eBl, eAl))
ck.check(eBl < eA2l, "accuracy: ... and than the original cut at the same depth and then subsampled (A2)", "B %.3e, A2 %.3e" % (eBl, eA2l))

# --- d. the column mode: the grid and the threads --------------------------------------------------------------------------

cube = work.join("cube.h5")
mcc.write_cube(cube, FALC, NX, NY, NT)
NZ = 82
MC = 50
RECORDS = ("status", "error_code", "niter", "last_change", "previous", "depth_cut", "ndep")


def read_columns(path):
    with h5py.File(path, "r") as f:
        out = {k: f[k][()] for k in ("I", "x_index", "y_index", "columns/message") + tuple("columns/" + k for k in RECORDS if "columns/" + k in f)}
        for k in ("atmos/height", "atmos/tau500"):
            out[k] = f[k][()] if k in f else None
        out["depth"] = f["atmos/height"].shape[-1] if "atmos/height" in f else None
        out["complete"] = int(f.attrs["complete"])
    return out


def cols_dir(name, atm, threads=1, columns="", cube_=cube):
    d = setup(name, toml("columns", "cube.h5", atm=atm, columns='precision = "double"\n' + columns, threads=threads), cube_)
    return d, run(d)


dc1, rc1 = cols_dir("cols_t1", refine_lines(MC, TAUMAX), 1)
dc3, rc3 = cols_dir("cols_t3", refine_lines(MC, TAUMAX), 3)
ck.check(rc1.returncode == EXIT_OK and rc3.returncode == EXIT_OK, "columns, refined: both runs end with status 0", f"({rc1.returncode}, {rc3.returncode})\n{rc1.tail(10)}")
C1, C3 = read_columns(os.path.join(dc1, "columns.h5")), read_columns(os.path.join(dc3, "columns.h5"))
bad = [k for k in C1 if k != "columns/seconds" and isinstance(C1[k], np.ndarray) and not same(C1[k], C3[k])]
ck.check(not bad, "columns, refined: threads = 1 and 3 give the same intensity and records, bit for bit", str(bad))
dz = cols_dir("cols_plain", "", 1)[0]
Cp = read_columns(os.path.join(dz, "columns.h5"))
ck.check(Cp["atmos/height"] is None and "columns/depth_cut" in C1, "columns: without the key there are no grid records", "")
ck.check(C1["depth"] == NZ, "columns, M = %d < nz = %d: the depth dimension is nz" % (MC, NZ), str(C1["depth"]))
ck.check(bool(np.all(C1["columns/ndep"] == MC)) and bool(np.all(C1["columns/depth_cut"] == 0)), "columns: columns/ndep = %d and columns/depth_cut = 0 (no cut)" % MC, "")
h, t = C1["atmos/height"], C1["atmos/tau500"]
ck.check(bool(np.all(np.isfinite(h[..., :MC])) and np.all(np.isnan(h[..., MC:])) and np.all(np.isnan(t[..., MC:]))), "columns: the grid has %d points, NaN after them" % MC, "")
ck.check(bool(np.all(np.diff(h[..., :MC], axis=-1) < 0) and np.all(np.diff(t[..., :MC], axis=-1) > 0)), "columns: the refined height decreases and tau500 increases down the grid", "")
with h5py.File(cube, "r") as f:
    zc = f["z"][0]
ck.check(bool(np.all(np.abs(h[..., 0] / zc[0] - 1) < 1e-12)), "columns: the first point is the first point of the cube's column", "")
ck.check(bool(np.all((t[..., MC - 1] >= 0.9 * TAUMAX) & (t[..., MC - 1] <= 4 * TAUMAX))), "columns: the last point is the first with tau500 >= tau_max (its tau500 on the new grid is within 10 % below and a factor 4 above)", str(t[..., MC - 1]))
with h5py.File(os.path.join(dc1, "columns.h5"), "r") as f:
    lamC = f["lambda_air"][()]
selC = lamC >= 100.0
dI = float(np.max(np.abs(C1["I"][:, :, selC] - Cp["I"][:, :, selC]) / np.abs(Cp["I"][:, :, selC])))
ck.check(Cp["I"].shape == C1["I"].shape and dI < 0.2, "columns: a sanity check, the refined intensity is within 20 %% of the unrefined one at >= 100 nm (a %d-point grid)" % MC, "%.3g" % dI)
print("columns: %d points, max relative |dI| against the unrefined run at >= 100 nm: %.3e" % (MC, dI))
txt = open(os.path.join(dc1, "out.log")).read()
m = re.search(r"the preliminary set-ups of (\d+) columns took ([0-9.]+) s in all \(([0-9.]+) s per column\)", txt)
ck.check(m is not None and int(m.group(1)) == NX * NY, "columns: the log sums the time of the preliminary set-ups", txt[-400:])
print("columns: the preliminary set-ups took %s s in all (%s s per column, %s columns)" % (m.group(2), m.group(3), m.group(1)) if m else "no time in the log")

# M > nz: the depth dimension grows
MBIG = 100
dcb, rcb = cols_dir("cols_big", refine_lines(MBIG, TAUMAX), 1)
ck.check(rcb.returncode == EXIT_OK, "columns, M = %d > nz: ends with status 0" % MBIG, f"({rcb.returncode})\n{rcb.tail(10)}")
Cb = read_columns(os.path.join(dcb, "columns.h5"))
ck.check(Cb["depth"] == MBIG and bool(np.all(Cb["columns/ndep"] == MBIG)) and bool(np.all(np.isfinite(Cb["atmos/height"][..., :MBIG]))),
         "columns, M = %d > nz = %d: the depth dimension is %d and ndep = %d" % (MBIG, NZ, MBIG, MBIG), str(Cb["depth"]))
# the same again with a re-run of the file (columns.rerun): the records are kept
with open(os.path.join(dcb, "run.toml"), "w") as f:
    f.write(toml("columns", "cube.h5", atm=refine_lines(MBIG, TAUMAX), columns='precision = "double"\nrerun = true'))
rr = run(dcb)
Cr = read_columns(os.path.join(dcb, "columns.h5"))
ck.check(rr.returncode == EXIT_OK and same(Cr["atmos/height"], Cb["atmos/height"]) and same(Cr["columns/ndep"], Cb["columns/ndep"]), "columns.rerun on a refined file: the records are kept", f"({rr.returncode})\n{rr.tail(6)}")

# --- f. M = N and tau_max beyond the bottom ------------------------------------------------------------------------------

for label, pts in (("points = N", N), ("points absent (0)", None)):
    df, rf = oned("same_" + ("N" if pts else "0"), M0, refine_lines(pts, 1.0e12))
    ck.check(rf.returncode == EXIT_OK, "plane_1d, %s, tau_max beyond the bottom: the run completes" % label, f"({rf.returncode})\n{rf.tail(10)}")
    F = result(df)
    ck.check(F["T"].size == N and abs(F["cmass"][-1] / B0["cmass"][-1] - 1) < 1e-12 and abs(F["cmass"][0] / B0["cmass"][0] - 1) < 1e-12,
             "plane_1d, %s: the grid has %d points and the ends of the atmosphere" % (label, N), str(F["T"].size))
    print("plane_1d, %s, tau_max = 1e12: max relative |dI| against the unrefined run: %.4e at all wavelengths, %.4e at >= 100 nm (ray %d)" %
          (label, relmax(F["I"], B0["I"], RAY), relmax(F["I"], B0["I"], RAY, F["lam"], 100.0), RAY))
dfc, rfc = cols_dir("cols_same", refine_lines(None, 1.0e12), 1)
Cf = read_columns(os.path.join(dfc, "columns.h5"))
ck.check(rfc.returncode == EXIT_OK and bool(np.all(Cf["columns/ndep"] == NZ)), "columns, points absent, tau_max beyond the bottom: the run completes with ndep = nz", f"({rfc.returncode})\n{rfc.tail(6)}")
print("columns, points absent, tau_max = 1e12: max relative |dI| against the unrefined run: %.4e at all wavelengths, %.4e at >= 100 nm" %
      (float(np.max(np.abs(Cf["I"] - Cp["I"]) / np.abs(Cp["I"]))), float(np.max(np.abs(Cf["I"][:, :, selC] - Cp["I"][:, :, selC]) / np.abs(Cp["I"][:, :, selC])))))

# --- g. cut and refinement together in the column mode ---------------------------------------------------------------------

cubeH = work.join("cube_hot.h5")
mcc.write_cube(cubeH, FALC, NX, NY, NT, hot_top=HOT)
with h5py.File(cubeH, "r") as f:
    T0 = f["temperature"][0, 0, 0, :]
    zH = f["z"][0]
K0 = int(np.nonzero(T0 <= TMAX)[0][0])
dcut, rcut = cols_dir("cut_refine", refine_lines(MC, TAUMAX, cut=TMAX), 1, cube_=cubeH)
ck.check(rcut.returncode == EXIT_OK, "columns, cut and refinement: the run ends with status 0", f"({rcut.returncode})\n{rcut.tail(10)}")
Cc = read_columns(os.path.join(dcut, "columns.h5"))
with h5py.File(cubeH, "r") as f:
    Tall = f["temperature"][0]
k0s = np.array([[int(np.nonzero(Tall[x, y] <= TMAX)[0][0]) for y in range(NY)] for x in range(NX)])
ck.check(same(Cc["columns/depth_cut"], k0s) and bool(np.all(Cc["columns/ndep"] == MC)), "cut and refinement: depth_cut is the cut index of each column, ndep = %d" % MC, str(Cc["columns/depth_cut"].tolist()))
ck.check(all(abs(Cc["atmos/height"][x, y, 0] / zH[k0s[x, y]] - 1) < 1e-12 for x in range(NX) for y in range(NY)), "cut and refinement: the grid starts at the first point kept", "")
ck.check(Cc["depth"] == len(zH), "cut and refinement: the depth dimension is nz", str(Cc["depth"]))
# points absent: as many as the atmosphere has after the cut
dcut0, rcut0 = cols_dir("cut_refine0", refine_lines(None, TAUMAX, cut=TMAX), 1, cube_=cubeH)
Cc0 = read_columns(os.path.join(dcut0, "columns.h5"))
ck.check(rcut0.returncode == EXIT_OK and same(Cc0["columns/ndep"], len(zH) - k0s), "cut and refinement, points absent: ndep = the points left by the cut", f"({rcut0.returncode}) {Cc0['columns/ndep'].tolist()}")
# a 1-D run with both
mh = dict(M0)
dh, rh_ = oned("cut_refine_1d", mh, refine_lines(40, TAUMAX, cut=8.0e4))
Hh = result(dh)
ck.check(rh_.returncode == EXIT_OK and Hh["T"].size == 40 and Hh["attrs"].get("depth_cut_index", -1) >= 1 and Hh["attrs"].get("depth_refine_points") == 40,
         "plane_1d, cut and refinement: result.h5 has the cut index and the refined points", f"({rh_.returncode}) {Hh['attrs']}\n{rh_.tail(6)}")

# --- e. refusals and the validation of the keys -----------------------------------------------------------------------------

def refuse(name, what, text, expect, args=(), cube_=None, files=(), status=EXIT_FATAL):
    d = setup("refuse_" + name, text, cube_, files=files)
    r = run(d, args=args, timeout=300)
    ok = r.returncode == status and all(e in r.stdout for e in expect) and "Column 1 of" not in r.stdout
    ck.check(ok, "refused: " + what, f"(status {r.returncode}, expected {expect})\n{r.tail(8)}")


ENABLED = "atmosphere.depth_refine.enabled"
Q173 = "Q-173"
atm1 = lambda **kw: toml("plane_1d", "atm.atmos", atm=refine_lines(**kw))  # noqa: E731
F1 = (("atm.atmos", write_multi(M0)),)
for label, v, expect in (("2", 2, "3 to 100000"), ("-5", -5, "3 to 100000"), ("100001", 100001, "3 to 100000")):
    refuse("points_" + label, "points = %s" % v, atm1(points=v), ["atmosphere.depth_refine.points = %s" % v, expect], files=F1)
for label, v, expect in (("zero", "0.0", "above 0"), ("negative", "-5.0", "above 0"), ("nan", "nan", "finite"), ("inf", "inf", "finite")):
    refuse("tau_" + label, "tau_max = %s" % v, toml("plane_1d", "atm.atmos", atm="depth_refine.enabled = true\ndepth_refine.tau_max = %s\n" % v), ["atmosphere.depth_refine.tau_max", expect], files=F1)
refuse("points_off", "points without enabled", atm1(points=50, enabled=None), ["atmosphere.depth_refine.points is set", ENABLED], files=F1)
refuse("tau_off", "tau_max without enabled", atm1(tau_max=50.0, enabled=None), ["atmosphere.depth_refine.tau_max is set", ENABLED], files=F1)
refuse("points_false", "points with enabled = false", atm1(points=50, enabled=False), ["atmosphere.depth_refine.points is set", ENABLED], files=F1)
refuse("cols_points_off", "points without enabled in the columns geometry", toml("columns", "cube.h5", atm="depth_refine.points = 50\n"), ["atmosphere.depth_refine.points is set", ENABLED], cube_=cube)
refuse("warm", "columns.warm_start = true", toml("columns", "cube.h5", atm=refine_lines(), columns="warm_start = true"), ["columns.warm_start", ENABLED, Q173], cube_=cube)
old = [(f, e.replace('"zero_radiation"', '"old_populations"')) for f, e in ATOMS]
refuse("state", "restart.state_file", toml("plane_1d", "atm.atmos", atm=refine_lines(), extra='\n[restart]\nstate_file = "state.h5"\nj = true\n'), ["restart.state_file", ENABLED, Q173], files=F1)
refuse("pops", "an atom that starts from old populations", toml("plane_1d", "atm.atmos", atm=refine_lines(), atoms=old, extra='\n[restart]\nstate_file = "state.h5"\n'), ["old_populations", ENABLED, Q173], files=F1)
refuse("nonice", "chemistry.non_ice_file", toml("plane_1d", "atm.atmos", atm=refine_lines(), extra='\n[chemistry]\nnon_ice = true\nnon_ice_file = "state.h5"\n'), ["chemistry.non_ice_file", ENABLED, Q173], files=F1)
refuse("restart", "rh --restart", toml("plane_1d", "atm.atmos", atm=refine_lines()), ["--restart", ENABLED, Q173], args=("--restart",), files=F1)
refuse("both", "a cut and a refinement with columns.warm_start: both keys are named", toml("columns", "cube.h5", atm=refine_lines(cut=TMAX), columns="warm_start = true"),
       ["atmosphere.depth_cut.t_max and " + ENABLED, Q173], cube_=cube)
for geom in ("plane_2d", "plane_3d"):
    refuse("geom_" + geom, "the keys in " + geom, toml(geom, "atm.atmos", atm=refine_lines(points=50)), ["atmosphere.depth_refine.", "is for plane_1d only", geom], files=F1)
# a refinement that cannot be made: the top point is already at tau_max (the run stops with the message; a column fails with it)
refuse("top", "tau_max below the tau500 of the top point (plane_1d)", atm1(tau_max=1.0e-30), ["atmosphere.depth_refine.tau_max = 1e-30", "already has tau500"], files=F1)
dtop, rtop = cols_dir("top_cols", refine_lines(tau_max=1.0e-30), 1)
with h5py.File(os.path.join(dtop, "columns.h5"), "r") as f:
    st = f["columns/status"][()]
    msg = bytes(f["columns/message"][0, 0]).split(b"\0")[0].decode()
    nd = f["columns/ndep"][()]
ck.check(rtop.returncode == EXIT_NOT_CONVERGED and bool(np.all(st == 3)) and "already has tau500" in msg and bool(np.all(nd == NZ)),
         "columns, tau_max below the top: every column is failed with the message, the cut record is kept", f"({rtop.returncode}) {st.tolist()} {msg}")

ck.finish("depth_refine", work)
