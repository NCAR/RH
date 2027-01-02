#!/usr/bin/env python3
"""End-to-end test of the depth cut of `rh` (Q-171): atmosphere.depth_cut.t_max, in the column mode and in plane_1d.

usage: columns_depthcut.py --rh PATH [--src DIR] [--work DIR] [-v]

The cube is made by tests/make_column_cube.py with --hot-top 4 (four hot points, T > 1.2e5 K, above every column of
FALC_82, whose T is perturbed from column to column) and t_max = 9.08e4 K, which cuts the four hot points and then
two or three of the points of the transition region, according to the column (the first point, from the top, with
T <= t_max: the test finds it with numpy). Two columns are changed after the cube is written: one is hot all the way
down, one has only two points at or below t_max, and one is the jagged column that cannot converge.

 a. every good column of the cut run is bit for bit the 1-D run (plane_1d, no key) of the same column with its top
    removed by hand: the intensity, the wavelengths, and the height and tau500 that columns.h5 records for it (those
    of the result.h5 of the 1-D run); the columns differ in their cut index;
 b. a plane_1d run with the key on the atmosphere file with the hot top is bit for bit the run on the file with the
    top cut by hand; result.h5 records the cut index and the original number of depth points (and the hand-cut
    run, which has no key, has neither);
 c. a column without a point at or below t_max, and a column with fewer than 3 points left, are failed (COLUMN_FAILED, RH_E_DATA)
    with a message that names t_max and the T range of the column; the jagged column fails after its cut and keeps its cut
    index and its grid; the other columns are solved; columns.max_failures counts the failures of the cut;
 d. the records of columns.h5: columns/depth_cut and columns/ndep (int32, -1 where there is none), atmos/height and
    atmos/tau500 (float64, NaN after the last point and for a column that was not set); a column run without the key has
    none of them (and the same cube with a t_max above every T, which cuts nothing, has them with k0 = 0 and the intensity of the run
    without the key, bit for bit); a columns.rerun of the cut file keeps them;
 e. in the columns geometry, a depth cut with a start that reads depth-indexed data of files is refused at the reading of
    the configuration, naming Q-106: restart.state_file (populations, J), old_populations, chemistry.non_ice_file
    (rh --restart is refused in the columns geometry whatever the keys are).
    (columns.warm_start is not refused since Q-173, and in plane_1d none of them is: tests/e2e/depth_warm.py);
 f. t_max <= 0 and not finite, and the key in plane_2d and plane_3d, are refused.

Needs h5py and numpy (exit status 77, ctest: skipped, without). Exit status 0 = pass."""
import argparse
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
NX, NY, NT, HOT = 2, 4, 1, 4
TMAX = 9.08e4
JAGGED, ALLHOT, TWOLEFT = (0, 3), (1, 1), (1, 2)
GOOD = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 3)]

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


def toml(geometry, atmos, cut=TMAX, columns="", extra="", atoms=ATOMS, cut_text=None):
    """The 1-D toy case of the harness as a columns run (geometry "columns", atmosphere = the cube) or a plane_1d run
    (atmosphere = a MULTI file); cut: the value of atmosphere.depth_cut.t_max (None: no key), cut_text: the whole line."""
    t = '[run]\ngeometry = "%s"\nthreads = 1\nstop_file = "STOP_RH"\n\n[atmosphere]\nfile = "%s"\n' % (geometry, atmos)
    if cut_text is not None:
        t += cut_text + "\n"
    elif cut is not None:
        t += "depth_cut.t_max = %r\n" % cut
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


def run(d, args=(), timeout=900):
    return execute(a.rh, d, args=("-i", "run.toml") + tuple(args), timeout=timeout)


def same(x, y):
    return np.array_equal(x, y, equal_nan=True)


def column_of(cube, t, x, y):
    with h5py.File(cube, "r") as f:
        g = lambda n: f[n][t, x, y, :]  # noqa: E731
        return dict(z=np.asarray(f["z"][t]), T=g("temperature"), vz=g("velocity_z"), vt=g("velocity_turbulent"),
                    ne=g("electron_density"), nh=f["hydrogen_populations"][t, :, x, y, :])


def atmos_text(c, k0=0):
    """The MULTI file of a column without its first k0 points, in the conversions of the reader of the cube (the same
    floating-point operations, in the same order as tests/e2e/columns.py)."""
    nz = c["z"].size - k0
    cm3 = 0.01 * 0.01 * 0.01
    s = "Column of the test cube\n  Height scale\n*\n* lg g\n  4.44\n*\n* Ndep\n  %d\n*\n*height [km] T Ne V Vturb\n" % nz
    for k in range(k0, k0 + nz):
        s += "  %r %r %r %r %r\n" % (float(c["z"][k] / 1000.0), float(c["T"][k]), float(c["ne"][k] * cm3), float(c["vz"][k] / 1000.0),
                                     float(c["vt"][k] / 1000.0))
    s += "*\n* Hydrogen populations\n"
    for k in range(k0, k0 + nz):
        s += "  " + " ".join("%r" % float(c["nh"][j, k] * cm3) for j in range(6)) + "\n"
    return s


def first_cool(T, tmax):
    ok = np.nonzero(T <= tmax)[0]
    return int(ok[0]) if ok.size else -1


# --- the cube -------------------------------------------------------------------------------------------------

cube = work.join("cube.h5")
mcc.write_cube(cube, FALC, NX, NY, NT, hot_top=HOT, bad=(JAGGED,))
with h5py.File(cube, "r+") as f:
    nz = f["z"].shape[1]
    f["temperature"][0, ALLHOT[0], ALLHOT[1], :] = 2.0e5
    f["temperature"][0, TWOLEFT[0], TWOLEFT[1], : nz - 2] = 2.0e5
NZ = nz
K0 = {c: first_cool(column_of(cube, 0, *c)["T"], TMAX) for c in GOOD + [JAGGED, ALLHOT, TWOLEFT]}
ck.check(all(K0[c] >= HOT for c in GOOD) and K0[ALLHOT] == -1 and K0[TWOLEFT] == NZ - 2,
         "the cube: the hot points are above every cut; one column has no point at or below t_max, one only two", str(K0))
ck.check(len({K0[c] for c in GOOD}) >= 2, "the cube: the good columns have different cut indices", str([K0[c] for c in GOOD]))
print("cut indices of the good columns: %s (nz = %d)" % ([K0[c] for c in GOOD], NZ))

# --- a. the cut run, and the 1-D run of each column cut by hand ---------------------------------------------------

dA = setup("cut", toml("columns", "cube.h5", columns='precision = "double"'), cube)
r = run(dA)
ck.check(r.returncode == EXIT_NOT_CONVERGED, "cut run: exit status 1 (three columns failed)", f"(status {r.returncode})\n{r.tail(20)}")
with h5py.File(os.path.join(dA, "columns.h5"), "r") as f:
    col = {k: f["columns/" + k][()] for k in ("status", "error_code", "niter", "depth_cut", "ndep", "message")}
    I, lam = f["I"][()], f["lambda_air"][()]
    hgt, tau = f["atmos/height"][()], f["atmos/tau500"][()]
    dtypes = {k: f[k].dtype for k in ("columns/depth_cut", "columns/ndep", "atmos/height", "atmos/tau500")}
    units = {k: f[k].attrs.get("units") for k in ("atmos/height", "atmos/tau500")}
    msg = np.array([[bytes(col["message"][i, j]).split(b"\0")[0].decode() for j in range(NY)] for i in range(NX)])
print(r.tail(12))
ck.check(all(int(col["status"][c]) == 1 for c in GOOD), "cut run: the good columns converged", str(col["status"].tolist()))
for c, what in ((JAGGED, "jagged"), (ALLHOT, "hot all the way"), (TWOLEFT, "two points left")):
    ck.check(int(col["status"][c]) == 3 and int(col["error_code"][c]) != 0, f"cut run: the {what} column {c} is failed with an error code", f"{col['status'][c]} {col['error_code'][c]}")

hand = {}
nbad = 0
for c in GOOD:
    x, y = c
    cc = column_of(cube, 0, x, y)
    k0 = K0[c]
    d1 = setup("hand_%d_%d" % c, toml("plane_1d", "column.atmos", cut=None), files=(("column.atmos", atmos_text(cc, k0)),))
    r1 = run(d1)
    ck.check(r1.returncode == EXIT_OK, f"hand-cut 1-D run of column {c} ends with status 0", f"(status {r1.returncode})\n{r1.tail(15)}")
    with h5py.File(os.path.join(d1, "result.h5"), "r") as f:
        I1, lam1, tau1, z1 = f["spectrum/I"][()], f["lambda_air"][()], f["atmosphere/tau_ref"][()], f["depth"][()]
        has_attr = "depth_cut_index" in f["atmosphere"].attrs or "depth_cut_ndep_original" in f["atmosphere"].attrs
    hand[c] = d1
    n = NZ - k0
    nbad += not same(I[c], I1)
    ck.check(same(lam, lam1), f"column {c}: the wavelengths are those of the hand-cut run", "")
    ck.check(int(col["depth_cut"][c]) == k0 and int(col["ndep"][c]) == n, f"column {c}: columns/depth_cut = {k0}, columns/ndep = {n}", f"{col['depth_cut'][c]} {col['ndep'][c]}")
    ck.check(same(hgt[c][:n], z1) and same(tau[c][:n], tau1), f"column {c}: atmos/height and atmos/tau500 are those of the hand-cut run, bit for bit", "")
    ck.check(bool(np.all(np.isnan(hgt[c][n:])) and np.all(np.isnan(tau[c][n:]))), f"column {c}: height and tau500 are NaN after the last point", "")
    ck.check(np.allclose(hgt[c][:n], column_of(cube, 0, x, y)["z"][k0:], rtol=1e-13), f"column {c}: the height is that of the cube from point {k0} down", "")
    ck.check(not has_attr, f"column {c}: the result of a run without the key has no depth_cut attributes", "")
ck.check(nbad == 0, "the intensity of every good column is that of its hand-cut 1-D run, bit for bit", f"({nbad} of {len(GOOD)} differ)")

# --- b. plane_1d with the key ---------------------------------------------------------------------------------------

c0 = (0, 0)
cc = column_of(cube, 0, *c0)
d = setup("oned_cut", toml("plane_1d", "column.atmos"), files=(("column.atmos", atmos_text(cc, 0)),))
r = run(d)
ck.check(r.returncode == EXIT_OK, "plane_1d with the key: ends with status 0", f"(status {r.returncode})\n{r.tail(15)}")
with h5py.File(os.path.join(d, "result.h5"), "r") as f, h5py.File(os.path.join(hand[c0], "result.h5"), "r") as g:
    ck.check(same(f["spectrum/I"][()], g["spectrum/I"][()]) and same(f["lambda_air"][()], g["lambda_air"][()]),
             "plane_1d with the key: the intensity and wavelengths are those of the run on the file cut by hand, bit for bit", "")
    ck.check(all(same(f[k][()], g[k][()]) for k in ("depth", "atmosphere/T", "atmosphere/ne", "atmosphere/tau_ref", "atmosphere/cmass", "atmosphere/v_z")),
             "plane_1d with the key: the atmosphere of the result is that of the file cut by hand, bit for bit", "")
    at = f["atmosphere"].attrs
    ck.check(int(at.get("depth_cut_index", -1)) == K0[c0] and int(at.get("depth_cut_ndep_original", -1)) == NZ,
             "plane_1d with the key: result.h5 has depth_cut_index = %d and depth_cut_ndep_original = %d" % (K0[c0], NZ), str(dict(at)))

# --- c. the failures of the cut --------------------------------------------------------------------------------------

m = msg[ALLHOT]
ck.check("atmosphere.depth_cut.t_max = 90800 K" in m and "no depth point" in m and "T is 200000 to 200000 K" in m,
         "the column that is hot all the way: the message names t_max and the T range", m)
m = msg[TWOLEFT]
ck.check("atmosphere.depth_cut.t_max = 90800 K" in m and "only 2 of the %d depth points" % NZ in m and "at least 3" in m,
         "the column with two points left: the message names t_max, the points left and the T range", m)
ck.check(all(int(col["depth_cut"][c]) == -1 and int(col["ndep"][c]) == -1 and bool(np.all(np.isnan(hgt[c]))) and bool(np.all(np.isnan(tau[c]))) for c in (ALLHOT, TWOLEFT)),
         "the columns that failed in the cut: depth_cut = ndep = -1, height and tau500 are NaN", "")
ck.check(int(col["depth_cut"][JAGGED]) == K0[JAGGED] and int(col["ndep"][JAGGED]) == NZ - K0[JAGGED] and not np.isnan(hgt[JAGGED][0]) and not np.isnan(tau[JAGGED][0]),
         "the jagged column failed after its cut: it keeps its cut index, its number of points and its grid", f"{col['depth_cut'][JAGGED]} {col['ndep'][JAGGED]}")
ck.check(dtypes["columns/depth_cut"] == np.int32 and dtypes["columns/ndep"] == np.int32 and dtypes["atmos/height"] == np.float64 and dtypes["atmos/tau500"] == np.float64
         and hgt.shape == (NX, NY, NZ) and tau.shape == (NX, NY, NZ),
         "records: depth_cut and ndep are int32, height and tau500 float64 with shape (x, y, nz)", str((dtypes, hgt.shape)))
ck.check(all(str(units[k]).strip("b'") in ("m", "1") for k in units) and str(units["atmos/height"]).strip("b'") == "m", "records: the units are m and 1", str(units))
# max_failures: the failures of the cut count (x = 1 only: the snake runs (1, 0), (1, 1) fails, and the run stops before (1, 2))
d = setup("maxfail", toml("columns", "cube.h5", columns='precision = "double"\nx_start = 1\nx_end = 2\ny_end = 3\nmax_failures = 1'), cube)
r = run(d)
with h5py.File(os.path.join(d, "columns.h5"), "r") as f:
    st = f["columns/status"][()]
ck.check(r.returncode == EXIT_NOT_CONVERGED and st.tolist() == [[1, 3, 0]] and "max_failures" in r.stdout,
         "columns.max_failures = 1: the cut failure of (1, 1) stops the run before (1, 2)", f"(status {r.returncode}) {st.tolist()}\n{r.tail(8)}")

# a re-run of the file (columns.rerun): the three failed columns are solved again, the records are what they were

KEYS = ("I", "atmos/height", "atmos/tau500", "columns/depth_cut", "columns/ndep")
with h5py.File(os.path.join(dA, "columns.h5"), "r") as f:
    before = {k: f[k][()] for k in KEYS}
with open(os.path.join(dA, "run.toml"), "w") as f:
    f.write(toml("columns", "cube.h5", columns='precision = "double"\nrerun = true'))
r = run(dA)
with h5py.File(os.path.join(dA, "columns.h5"), "r") as f:
    after = {k: f[k][()] for k in KEYS}
    reruns = int(f.attrs["reruns"])
ck.check(r.returncode == EXIT_NOT_CONVERGED and reruns == 1 and all(same(before[k], after[k]) for k in KEYS),
         "columns.rerun on a cut file: the grid records (and I) are what they were, the file has reruns = 1", f"(status {r.returncode}, reruns {reruns})\n{r.tail(10)}")

# --- d. without the key, and with a t_max that cuts nothing --------------------------------------------------------

plain = work.join("plain.h5")
mcc.write_cube(plain, FALC, 1, 1, 1)
d0 = setup("nocut", toml("columns", "cube.h5", cut=None, columns='precision = "double"'), plain)
r = run(d0)
ck.check(r.returncode == EXIT_OK, "without the key: the run ends with status 0", f"(status {r.returncode})\n{r.tail(10)}")
with h5py.File(os.path.join(d0, "columns.h5"), "r") as f:
    names = set()
    f.visit(names.add)
    I0 = f["I"][()]
ck.check(not any(n in names for n in ("columns/depth_cut", "columns/ndep", "atmos", "atmos/height", "atmos/tau500")),
         "without the key: columns.h5 has no depth_cut, ndep, height or tau500", str(sorted(names)))
d1 = setup("nocut_key", toml("columns", "cube.h5", cut=1.0e7, columns='precision = "double"'), plain)
r = run(d1)
ck.check(r.returncode == EXIT_OK, "t_max above every T: the run ends with status 0", f"(status {r.returncode})\n{r.tail(10)}")
with h5py.File(os.path.join(d1, "columns.h5"), "r") as f:
    ck.check(same(f["I"][()], I0), "t_max above every T: the intensity is that of the run without the key, bit for bit", "")
    ck.check(int(f["columns/depth_cut"][0, 0]) == 0 and int(f["columns/ndep"][0, 0]) == 82 and not np.isnan(f["atmos/height"][0, 0, 81]),
             "t_max above every T: depth_cut = 0, ndep = 82 (nothing dropped), the grid is recorded", "")

# --- e. refusals: a start that reads depth-indexed data ---------------------------------------------------------------

def refuse(name, what, text, expect, args=(), cube_=None):
    d = setup("refuse_" + name, text, cube_)
    r = run(d, args=args, timeout=120)
    ok = r.returncode == EXIT_FATAL and all(e in r.stdout for e in expect) and "Column 1 of" not in r.stdout
    ck.check(ok, "refused: " + what, f"(status {r.returncode}, expected {expect})\n{r.tail(8)}")


Q106 = "Q-106"
refuse("state", "restart.state_file with restart.j (J and populations from a file), columns",
       toml("columns", "cube.h5", atoms=[(f, e.replace('"zero_radiation"', '"old_populations"')) for f, e in ATOMS],
            extra='\n[restart]\nstate_file = "state.h5"\nj = true\n'), ["restart.state_file", "atmosphere.depth_cut.t_max", Q106], cube_=plain)
refuse("pops", "an atom that starts from old populations, columns",
       toml("columns", "cube.h5", atoms=[(f, e.replace('"zero_radiation"', '"old_populations"')) for f, e in ATOMS], extra='\n[restart]\nstate_file = "state.h5"\n'),
       ["old_populations", "atmosphere.depth_cut.t_max", Q106], cube_=plain)
refuse("nonice", "chemistry.non_ice_file, columns", toml("columns", "cube.h5", extra='\n[chemistry]\nnon_ice = true\nnon_ice_file = "state.h5"\n'),
       ["chemistry.non_ice_file", "atmosphere.depth_cut.t_max", Q106], cube_=plain)

# --- f. the key itself -------------------------------------------------------------------------------------------------

for label, value in (("zero", "0.0"), ("negative", "-5.0"), ("nan", "nan"), ("inf", "inf")):
    refuse("value_" + label, "t_max = %s" % value, toml("plane_1d", "column.atmos", cut_text="depth_cut.t_max = %s" % value), ["atmosphere.depth_cut.t_max", "above 0" if label in ("zero", "negative") else "finite"])
refuse("cols_value", "t_max = 0 in the columns geometry", toml("columns", "cube.h5", cut_text="depth_cut.t_max = 0.0"), ["atmosphere.depth_cut.t_max", "above 0"], cube_=plain)
for geom in ("plane_2d", "plane_3d"):
    refuse("geom_" + geom, "the key in " + geom, toml(geom, "column.atmos"), ["atmosphere.depth_cut.t_max is for plane_1d only", geom])

ck.finish("columns_depthcut", work)
