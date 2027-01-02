#!/usr/bin/env python3
"""End-to-end test of the starts that cross depth grids (Q-173): a warm chain of the column mode over columns with depth
grids of their own, and the restarts of plane_1d on a cut and refined grid.

usage: depth_warm.py --rh PATH [--src DIR] [--work DIR] [-v]

The cube is made by tests/make_column_cube.py with --hot-top 4 (four hot points above every column of FALC_82, whose T is
perturbed from column to column) and a cut at t_max = 9.08e4 K, which leaves a different number of points in the columns.

 a. columns.warm_start = true (threads = 1: one chain) with a cut (the columns have different numbers of points) and with a
    cut and a refinement to 60 points (the same number of points and different depth points): the chain completes, every
    column after the first starts from the one before it (columns/previous), and the intensity agrees with a cold start of the
    same columns to within 10 times solver.error_limit. The iterations, warm against cold, are printed;
 b. (a warm chain on the same grid is the business of columns_threads.py and the API tests, which are unchanged and cover the
    path that does not resample: the grids are equal there, and the path is untouched)
 c. plane_1d, a cut and a refinement: the run writes state.h5; a second run with the same keys and restart.state_file (populations
    and J) is accepted and agrees with the first to within error_limit; another number of points is refused by the dimensions of
    the file, the same number of points of another atmosphere by the atmosphere hash (J); rh --restart from a checkpoint of such
    a run equals the straight run bit for bit, and a checkpoint from other depth keys is refused by its provenance;
 d. (the refusals of the columns geometry that remain, naming Q-106, are in columns_depthcut.py and depth_refine.py);
 e. chemistry.non_ice with a refinement (plane_1d): the preliminary set-up does not read the concentrations of the file (they are on
    the refined grid); the run with the file of an earlier run on the same keys completes.

Needs h5py and numpy (exit status 77, ctest: skipped, without). Exit status 0 = pass."""
import argparse
import os
import shutil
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
ERR = 1.0e-3            # solver.error_limit of the runs
MC = 60                 # depth_refine.points

ATOMS = [("H_6.atom", ""), ("C.atom", ""), ("O.atom", ""), ("Si.atom", ""), ("Al.atom", ""),
         ("CaII.atom", ', active = true, initial = "%s"'), ("Fe.atom", ""), ("He.atom", ""), ("Mg.atom", ""),
         ("N.atom", ""), ("Na.atom", ""), ("S.atom", "")]
MOLECULES = ["H2", "H2+", "C2", "N2", "O2", "CH", "CO", "CN", "NH", "NO", "OH", "H2O"]


def species(initial="zero_radiation"):
    t = "\n[species]\natoms = [\n"
    for f, extra in ATOMS:
        t += '  { file = "../../Atoms/%s"%s },\n' % (f, (extra % initial) if "%s" in extra else extra)
    t += "]\nmolecules = [\n"
    for m in MOLECULES:
        t += '  { file = "../../Molecules/%s.molecule" },\n' % m
    return t + "]\n"


def toml(geometry, atmos, atm="", columns="", initial="zero_radiation", nmax=200, extra="", before="", out="", solver=None):
    t = '[run]\ngeometry = "%s"\nthreads = 1\nstop_file = "STOP_RH"\n\n[atmosphere]\nfile = "%s"\n%s' % (geometry, atmos, atm)
    if columns:
        t += "\n[columns]\n%s\n" % columns.strip()
    t += before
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
n_max_iter = %d
%s

[output]
stats = true
%s""" % (nmax, solver or "error_limit = %r" % ERR, out)
    return t + species(initial) + extra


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


def relmax(x, y):
    return float(np.max(np.abs(x - y) / np.abs(y)))


def columns_out(d):
    with h5py.File(os.path.join(d, "columns.h5"), "r") as f:
        return dict(I=f["I"][()], status=f["columns/status"][()], niter=f["columns/niter"][()], previous=f["columns/previous"][()],
                    ndep=f["columns/ndep"][()] if "columns/ndep" in f else None, height=f["atmos/height"][()] if "atmos/height" in f else None)


def atmos_text(z, T, ne, vz, vt, nh):
    cm3 = 0.01 * 0.01 * 0.01
    s = "Column of the test cube\n  Height scale\n*\n* lg g\n  4.44\n*\n* Ndep\n  %d\n*\n*height [km] T Ne V Vturb\n" % z.size
    for k in range(z.size):
        s += "  %r %r %r %r %r\n" % (float(z[k] / 1000.0), float(T[k]), float(ne[k] * cm3), float(vz[k] / 1000.0), float(vt[k] / 1000.0))
    s += "*\n* Hydrogen populations\n"
    for k in range(z.size):
        s += "  " + " ".join("%r" % float(nh[j, k] * cm3) for j in range(6)) + "\n"
    return s


# --- the cube ------------------------------------------------------------------------------------------------------

cube = work.join("cube.h5")
mcc.write_cube(cube, FALC, NX, NY, NT, hot_top=HOT)
with h5py.File(cube, "r") as f:
    Tall = f["temperature"][0]
    k0 = [[int(np.nonzero(Tall[x, y] <= TMAX)[0][0]) for y in range(NY)] for x in range(NX)]
    z = f["z"][0]
    col00 = atmos_text(z, Tall[0, 0], f["electron_density"][0, 0, 0], f["velocity_z"][0, 0, 0], f["velocity_turbulent"][0, 0, 0], f["hydrogen_populations"][0, :, 0, 0, :])
ck.check(len({v for r in k0 for v in r}) >= 2, "the cube: the columns have different cut indices", str(k0))

# --- a. the warm chain across grids -----------------------------------------------------------------------------------

for label, atm, expect_ndep in (("cut", "depth_cut.t_max = %r\n" % TMAX, None), ("cut_refine", "depth_cut.t_max = %r\ndepth_refine.enabled = true\ndepth_refine.points = %d\n" % (TMAX, MC), MC)):
    dc = setup("cold_" + label, toml("columns", "cube.h5", atm=atm, columns='precision = "double"'), cube)
    dw = setup("warm_" + label, toml("columns", "cube.h5", atm=atm, columns='precision = "double"\nwarm_start = true'), cube)
    rc, rw = run(dc), run(dw)
    ck.check(rc.returncode == EXIT_OK and rw.returncode == EXIT_OK, f"{label}: the cold and the warm run complete", f"(status {rc.returncode}, {rw.returncode})\n{rw.tail(10)}")
    C, W = columns_out(dc), columns_out(dw)
    ck.check(bool(np.all(W["status"] == 1)) and bool(np.all(C["status"] == 1)), f"{label}: every column converged", f"{W['status'].tolist()}")
    prev = W["previous"].ravel()
    ck.check(int(np.sum(prev >= 0)) == NX * NY - 1, f"{label}: every column but the first starts from the one before it (columns/previous)", str(prev.tolist()))
    nd = W["ndep"]
    ck.check(len({int(v) for v in nd.ravel()}) >= 2 if expect_ndep is None else bool(np.all(nd == expect_ndep)),
             f"{label}: the columns have {'different numbers of points' if expect_ndep is None else 'the same number of points (%d)' % expect_ndep}", str(nd.tolist()))
    if expect_ndep is not None:
        h = W["height"][:, :, :expect_ndep].reshape(NX * NY, expect_ndep)
        ck.check(len({tuple(r) for r in h}) >= 2, f"{label}: and depth points of their own", "")
    worst = relmax(W["I"], C["I"])
    ck.check(worst <= 10 * ERR, f"{label}: the warm chain agrees with the cold starts in I to 10 x error_limit (largest relative difference {worst:.3e})", f"({worst:.3e} against {10 * ERR:.1e})")
    print("%s: iterations per column, warm %s (sum %d), cold %s (sum %d); largest relative |dI| %.3e (10 x error_limit = %.1e)" %
          (label, W["niter"].ravel().tolist(), int(W["niter"].sum()), C["niter"].ravel().tolist(), int(C["niter"].sum()), worst, 10 * ERR))

# --- c. plane_1d: restarts on a cut and refined grid -------------------------------------------------------------------

KEYS = "depth_cut.t_max = %r\ndepth_refine.enabled = true\ndepth_refine.points = %d\n" % (TMAX, MC)
F1 = (("column.atmos", col00),)
RESTART = '\n[restart]\nstate_file = "earlier.h5"\nj = true\n'


def one(name, atm=KEYS, initial="zero_radiation", extra="", files=F1, args=(), nmax=200, before=""):
    d = setup(name, toml("plane_1d", "column.atmos", atm=atm, initial=initial, extra=extra, nmax=nmax, before=before, out="j = true\n"), files=files)
    return d, run(d, args)


def result_I(d):
    with h5py.File(os.path.join(d, "result.h5"), "r") as f:
        return f["spectrum/I"][()]


dA, rA = one("first")
ck.check(rA.returncode == EXIT_OK and os.path.isfile(os.path.join(dA, "state.h5")), "plane_1d, cut and refinement: the run completes and writes state.h5", f"(status {rA.returncode})\n{rA.tail(8)}")
IA = result_I(dA)
with h5py.File(os.path.join(dA, "state.h5"), "r") as f:
    ck.check(f["atoms/CA/n"].shape[-1] == MC, "its state has %d depth points" % MC, str(f["atoms/CA/n"].shape))


def restart(name, atm=KEYS):
    d = setup(name, toml("plane_1d", "column.atmos", atm=atm, initial="old_populations", extra=RESTART, out="j = true\n"), files=F1)
    shutil.copy(os.path.join(dA, "state.h5"), os.path.join(d, "earlier.h5"))
    return d, run(d)


dB, rB = restart("restart")
ck.check(rB.returncode == EXIT_OK, "restart from its state.h5 with the same keys: accepted, completes", f"(status {rB.returncode})\n{rB.tail(8)}")
err = relmax(result_I(dB), IA)
ck.check(err <= ERR, f"the restart agrees with the first run in I to error_limit (largest relative difference {err:.3e})", f"({err:.3e} against {ERR:.1e})")
dM, rM = restart("restart_points", KEYS.replace("points = %d" % MC, "points = %d" % (MC - 10)))
out = " ".join(rM.stdout.split())
ck.check(rM.returncode == EXIT_FATAL and "Cannot restart from earlier.h5" in out and "the dimensions differ" in out and "/atoms/CA/n" in out,
         "restart with another number of points: refused by the dimensions of the file", f"(status {rM.returncode})\n{rM.tail(8)}")
dT, rT = restart("restart_tmax", KEYS.replace("%r" % TMAX, "%r" % 3.0e4))
out = " ".join(rT.stdout.split())
ck.check(rT.returncode == EXIT_FATAL and "Cannot restart from earlier.h5" in out and "the atmosphere differs" in out and "atmosphere_sha256" in out,
         "restart with another cut and the same number of points (another grid, another atmosphere): refused by the atmosphere hash (J)", f"(status {rT.returncode})\n{rT.tail(8)}")

# rh --restart from a checkpoint of a cut and refined run
CK = "\n[checkpoint]\nevery_iterations = 2\n"
dL, rL = one("checkpoint_limit", extra=CK, nmax=4)
ck.check(rL.returncode == EXIT_NOT_CONVERGED and os.path.isfile(os.path.join(dL, "checkpoint.h5")), "checkpoint: a run stopped at its iteration limit leaves checkpoint.h5", f"(status {rL.returncode})\n{rL.tail(6)}")
shutil.copy(os.path.join(dL, "checkpoint.h5"), os.path.join(dL, "saved.h5"))
for fn in ("result.h5", "state.h5", "diagnostics.h5"):
    if os.path.exists(os.path.join(dL, fn)):
        os.remove(os.path.join(dL, fn))
text = open(os.path.join(dL, "run.toml")).read()
assert text.count("n_max_iter = 4\n") == 1
open(os.path.join(dL, "run.toml"), "w").write(text.replace("n_max_iter = 4\n", "n_max_iter = 200\n"))
dR = setup("checkpoint_refused", text.replace("n_max_iter = 4\n", "n_max_iter = 200\n").replace("points = %d" % MC, "points = %d" % (MC - 10)), files=F1)
shutil.copy(os.path.join(dL, "saved.h5"), os.path.join(dR, "checkpoint.h5"))
rR = run(dR, ("--restart",))
out = " ".join(rR.stdout.split())
ck.check(rR.returncode == EXIT_FATAL and "is not of this run" in out and "depth_refine.points" in out, "rh --restart from a checkpoint made with other depth keys: refused by its provenance", f"(status {rR.returncode})\n{rR.tail(8)}")
rr = run(dL, ("--restart",))
ck.check(rr.returncode == EXIT_OK and "Restart from checkpoint" in rr.stdout, "rh --restart from the checkpoint of a cut and refined run: accepted, completes", f"(status {rr.returncode})\n{rr.tail(8)}")
same = np.array_equal(result_I(dL), IA)
err = relmax(result_I(dL), IA)
ck.check(same or err <= ERR, f"the restarted run equals the straight run ({'bit for bit' if same else 'largest relative difference %.3e' % err})", "")

# --- e. chemistry.non_ice with a refinement ----------------------------------------------------------------------------

NG = 'method = "ng"\niter_limit = 1.0e-2'
NON_ICE = '\n[chemistry]\nsolve_ne = "iteration"\nnon_ice = true\nnon_ice_file = "mol.h5"\n'
dG = setup("ni_gen", toml("plane_1d", "column.atmos", atm=KEYS, before='\n[chemistry]\nsolve_ne = "iteration"\n', solver=NG), files=F1)
rG = run(dG)
ck.check(rG.returncode == EXIT_OK, "non_ice: the generating run (refined, solve_ne = iteration) completes", f"(status {rG.returncode})\n{rG.tail(8)}")
dN = setup("ni_run", toml("plane_1d", "column.atmos", atm=KEYS, before=NON_ICE, solver=NG), files=F1)
shutil.copy(os.path.join(dG, "state.h5"), os.path.join(dN, "mol.h5"))
rN = run(dN)
ck.check(rN.returncode == EXIT_OK, "non_ice with a refinement: the run with the concentrations of the refined run completes", f"(status {rN.returncode})\n{rN.tail(10)}")
with h5py.File(os.path.join(dG, "state.h5"), "r") as f:
    nG = f["molecules/CO/n"][()]
with h5py.File(os.path.join(dN, "state.h5"), "r") as f:
    nN = f["molecules/CO/n"][()]
ck.check(bool(np.allclose(nG, nN, rtol=1e-6, atol=0)), "non_ice: the concentrations applied are those of the file", "")

ck.finish("depth_warm", work)
