#!/usr/bin/env python3
"""End-to-end test of the column geometry of `rh` (Q-89 part 1): run.geometry = "columns".

usage: columns.py --rh PATH [--src DIR] [--work DIR] [-v]

The cube is made by tests/make_column_cube.py from Atmos/FALC_82.atmos (SI, helita layout, 3 x 4 columns, 2
snapshots, every column moving, T and v perturbed); the species are those of the 1-D toy case (Ca II active),
5 rays, converged to 1e-2, precision "double" (so that the file holds what the solver produced).

 1. every column of the run equals the 1-D run (`rh`, plane_1d) of the same column written as a MULTI file
    (height scale, km, km/s, cm^-3): the intensity bit for bit, so that the units and the sign of the velocity
    of the reader are checked (a flipped velocity or a wrong factor shows at once); the wavelengths and the
    directions too. Snapshot 1, with the units attributes on. A cube with the total hydrogen density only
    (nhydr = 1) and background.hydrogen_lte gives the 1-D run with hydrogen_lte on the same columns; a cube with
    a field (has_B) and polarization.mode = "full_stokes" gives the Stokes parameters of the 1-D run with the
    field file (to 1e-9: the angles of the field come from different libm calls);
 2. a column that does not converge (jagged temperature) is NaN with status failed, error code and message;
    the others are converged; the exit status is 1 (not converged), as for a run that ends at its iteration
    limit; with columns.max_failures = 1 the run stops after it and the columns after it are not run;
 3. columns.snapshot and the ranges: the columns selected are those of the Python slices, in snake order (x
    outer, y forward on even rows of x, backward on odd rows), recorded in x_index and y_index; the values are
    those of the same columns in the full run;
 4. refusals, each with its message and no iteration run: z bottom first, no electron density, nhydr = 1 without
    hydrogen_lte, polarization on without a field in the cube, units attributes that are not SI, boundary
    attributes that the 1-D solver cannot take, a keyword file (rh reads TOML only, Q-123: the hint to convert it), a column key for another
    geometry, stores in files, a mode other than "run", a range outside the cube;
 5. a stop (the file STOP_RH) before a column ends the run with a published file: the columns done are complete,
    the others have status "not run", exit status 1.

Needs h5py and numpy (exit status 77, ctest: skipped, without). Exit status 0 = pass."""
import math
import os
import struct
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


def setup(name, text, cube=None, extra_files=()):
    d = fresh_dir(work, name)
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text)
    if cube:
        os.symlink(cube, os.path.join(d, "cube.h5"))
    for fn, content in extra_files:
        with open(os.path.join(d, fn), "w") as f:
            f.write(content)
    return d


def run_columns(d, args=(), timeout=900):
    return execute(a.rh, d, args=("-i", "run.toml") + tuple(args), timeout=timeout)


def make_cube(name, **kw):
    path = work.join(name + ".h5")
    mcc.write_cube(path, FALC, NX, NY, NT, **kw)
    return path


def read(path):
    with h5py.File(path, "r") as f:
        out = {k: f[k][()] for k in ("I", "lambda_air", "x_index", "y_index")}
        for k in ("Q", "U", "V"):
            if k in f:
                out[k] = f[k][()]
        for k in ("status", "error_code", "niter", "last_change", "seconds"):
            out[k] = f["columns/" + k][()]
        msg = f["columns/message"][()]       # (x, y, strlen_256) characters
        out["message"] = np.array([[bytes(msg[i, j]).split(b"\0")[0].decode() for j in range(msg.shape[1])] for i in range(msg.shape[0])])
        out["mu"] = f["rays/mu_z"][()]
        out["wmu"] = f["rays/wmu"][()]
        out["attrs"] = dict(f.attrs)
        out["x"], out["y"] = f["x"][()], f["y"][()]
    return out


# --- the 1-D twin of a column ----------------------------------------------------------------------------------

def column_of(cube, t, x, y):
    with h5py.File(cube, "r") as f:
        g = lambda n: f[n][t, x, y, :] if f[n].ndim == 4 else None  # noqa: E731
        z = f["z"][t] if f["z"].ndim == 2 else f["z"][t, x, y]
        out = dict(z=np.asarray(z), T=g("temperature"), vz=g("velocity_z"), vt=g("velocity_turbulent"), ne=g("electron_density"))
        nh = f["hydrogen_populations"][t, :, x, y, :]
        out["nh"] = nh
        if "B_x" in f:
            out["B"] = (g("B_x"), g("B_y"), g("B_z"))
    return out


def atmos_text(c, nhydr, mult=1.0):
    """The MULTI file of a column, in the conversions of the reader of the cube (the same floating-point
    operations, in the same order)."""
    nz = c["z"].size
    cm3 = 0.01 * 0.01 * 0.01
    s = "Column of the test cube\n  Height scale\n*\n* lg g\n  4.44\n*\n* Ndep\n  %d\n*\n*height [km] T Ne V Vturb\n" % nz
    for k in range(nz):
        s += "  %r %r %r %r %r\n" % (float(c["z"][k] / 1000.0), float(c["T"][k]), float(c["ne"][k] * cm3), float(c["vz"][k] / 1000.0),
                                     float(c["vt"][k] * mult / 1000.0))
    s += "*\n* Hydrogen populations\n"
    for k in range(nz):
        if nhydr == 6:
            row = [float(c["nh"][j, k] * cm3) for j in range(6)]
        else:
            row = [float(c["nh"][0, k] * cm3)] + [0.0] * 5
        s += "  " + " ".join("%r" % v for v in row) + "\n"
    return s


def field_file(c):
    """The .B file (XDR doubles: B, gamma_B, chi_B)."""
    bx, by, bz = (np.asarray(v, dtype=float) for v in c["B"])
    bh = np.hypot(bx, by)
    b = np.hypot(bh, bz)
    gam = np.where(b > 0, np.arccos(bz / np.where(b > 0, b, 1.0)), 0.0)
    chi = np.where(bh > 0, np.arctan2(by, bx), 0.0)
    return b"".join(struct.pack(">%dd" % len(v), *map(float, v)) for v in (b, gam, chi))


def same(x, y):
    return np.array_equal(x, y, equal_nan=True)


def check_against_1d(label, cube, cols, t, nhydr, background="", polarization="", field=False, tol=None, nxs=NX, nys=NY):
    """One run of the columns, and the 1-D run of each column; True if every I agrees (bit for bit, or to tol)."""
    d = setup(label, toml("columns", "cube.h5", columns='snapshot = %d\nprecision = "double"\nx_end = %d\ny_end = %d' % (t, nxs, nys), background=background,
                          polarization=polarization), cube)
    r = run_columns(d)
    ck.check(r.returncode == EXIT_OK, f"{label}: the run of the columns ends with status 0", f"(status {r.returncode})\n{r.tail(15)}")
    if r.returncode != EXIT_OK:
        return
    res = read(os.path.join(d, "columns.h5"))
    ck.check(bool(np.all(res["status"] == 1)), f"{label}: every column converged", str(res["status"].tolist()))
    worst, nbad = 0.0, 0
    for x in range(nxs):
        for y in range(nys):
            c = column_of(cube, t, x, y)
            extra = ()
            if field:
                extra = (("column.B", field_file(c)),)
            one = fresh_dir(work, "%s_1d_%d_%d" % (label, x, y))
            with open(os.path.join(one, "run.toml"), "w") as f:
                f.write(toml("plane_1d", "column.atmos", background=background, polarization=(polarization + '\nfield_file = "column.B"') if field else polarization))
            with open(os.path.join(one, "column.atmos"), "w") as f:
                f.write(atmos_text(c, nhydr))
            if field:
                with open(os.path.join(one, "column.B"), "wb") as f:
                    f.write(field_file(c))
            r1 = execute(a.rh, one, args=("-i", "run.toml"), timeout=900)
            ok = r1.returncode == EXIT_OK
            ck.check(ok, f"{label}: the 1-D run of column ({x}, {y}) ends with status 0", f"(status {r1.returncode})\n{r1.tail(15)}")
            if not ok:
                continue
            with h5py.File(os.path.join(one, "result.h5"), "r") as f:
                I1 = f["spectrum/I"][()]
                lam1 = f["lambda_air"][()]
                st = {k: f["spectrum/" + k][()] for k in ("Q", "U", "V") if "spectrum/" + k in f}
            i = (x, y)
            if tol is None:
                same_I = same(res["I"][i], I1)
            else:
                same_I = np.max(np.abs(res["I"][i] - I1) / np.abs(I1)) < tol
            if not same_I:
                nbad += 1
            worst = max(worst, float(np.max(np.abs(res["I"][i] - I1) / np.abs(I1))))
            if x == 0 and y == 0:
                ck.check(same(res["lambda_air"], lam1), f"{label}: the wavelengths are those of the 1-D run", "")
            for k, v in st.items():
                ref = np.max(np.abs(v)) if np.any(v) else 1.0
                dev = float(np.max(np.abs(res[k][i] - v))) / (ref if ref > 0 else 1.0)
                ck.check(dev < 1e-9 or tol is None and same(res[k][i], v), f"{label}: Stokes {k} of column ({x}, {y}) agrees with the 1-D run",
                         "(%.2e)" % dev)
    ck.check(nbad == 0, f"{label}: the intensity of every column is that of its 1-D run %s" % ("bit for bit" if tol is None else "to %g" % tol),
             f"({nbad} of {nxs * nys} differ, largest relative difference {worst:.3e})")
    print(f"{label}: largest relative difference between a column and its 1-D run: {worst:.3e}")
    return res


# --- 1. columns against 1-D runs -------------------------------------------------------------------------------

cubeA = make_cube("cubeA", units=True)
resA = check_against_1d("units", cubeA, None, 1, 6)
if resA is not None:
    ck.check(resA["I"].shape[:2] == (NX, NY) and resA["I"].shape[3] == 5, "units: I is (x, y, lambda, ray)", str(resA["I"].shape))
    ck.check(int(resA["attrs"]["snapshot"]) == 1 and int(resA["attrs"]["snapshot_number"]) == 105,
             "units: the snapshot (index and number) is in the file", str({k: resA["attrs"][k] for k in ("snapshot", "snapshot_number")}))
    ck.check(resA["attrs"]["rh_file"] in ("columns", b"columns") and int(resA["attrs"]["complete"]) == 1, "units: rh_file = columns, complete = 1", "")

cube1 = make_cube("cube1", nhydr=1)
check_against_1d("nhydr1", cube1, None, 0, 1, background="hydrogen_lte = true", nxs=2, nys=2)

cubeB = make_cube("cubeB", field=True)
check_against_1d("field", cubeB, None, 0, 6, polarization='mode = "full_stokes"', field=True, tol=1e-9, nxs=2, nys=2)

# --- 1b. the default precision: float32 datasets, the values those of the double run cast to float32 -----------

for label, cube_, t_ in (("units", cubeA, 1), ("field", cubeB, 0)):
    field = label == "field"
    kw = dict(polarization='mode = "full_stokes"') if field else {}
    d = setup("single_" + label, toml("columns", "cube.h5", columns="snapshot = %d\nx_end = 2\ny_end = 2" % t_, **kw), cube_)
    r = run_columns(d)
    ck.check(r.returncode == EXIT_OK, f"single {label}: the run with the default precision ends with status 0", f"(status {r.returncode})\n{r.tail(10)}")
    with h5py.File(os.path.join(d, "columns.h5"), "r") as f1, h5py.File(os.path.join(work.join("runs", label), "columns.h5"), "r") as f8:
        names = ["I"] + (["Q", "U", "V"] if field else [])
        ck.check(f1.attrs["precision"] in ("single", b"single"), f"single {label}: the root attribute precision is single", "")
        for nm in names:
            ck.check(f1[nm].dtype == np.float32 and f8[nm].dtype == np.float64, f"single {label}: {nm} is float32 (f8 run: float64)",
                     f"({f1[nm].dtype}, {f8[nm].dtype})")
            ref = f8[nm][:2, :2].astype(np.float32)
            ck.check(same(f1[nm][()], ref), f"single {label}: {nm} is the float32 cast of the double run, bit for bit", "")
        for nm in ("status", "error_code", "niter", "x_index", "y_index"):
            g = f1[nm] if nm in f1 else f1["columns/" + nm]
            ck.check(g.dtype == np.int32, f"single {label}: {nm} stays int32", str(g.dtype))
        ck.check(f1["columns/last_change"].dtype == np.float64 and f1["lambda"].dtype == np.float64, f"single {label}: last_change and lambda stay float64", "")

# --- 2. a column that fails ------------------------------------------------------------------------------------

cubeF = make_cube("cubeF", bad=((1, 2),))
d = setup("failed", toml("columns", "cube.h5", columns='precision = "double"'), cubeF)
r = run_columns(d)
ck.check(r.returncode == EXIT_NOT_CONVERGED, "failed: the exit status is 1 (a column did not converge)", f"(status {r.returncode})\n{r.tail(10)}")
res = read(os.path.join(d, "columns.h5"))
st = res["status"]
ck.check(int(st[1, 2]) == 3 and int(np.sum(st == 1)) == NX * NY - 1, "failed: column (1, 2) failed, the other 11 converged", str(st.tolist()))
ck.check(bool(np.all(np.isnan(res["I"][1, 2]))) and not np.any(np.isnan(res["I"][0, 0])), "failed: the failed column is NaN, the others are not", "")
ck.check(int(res["error_code"][1, 2]) != 0 and len(res["message"][1, 2]) > 0 and res["message"][0, 0] == "" and int(res["error_code"][0, 0]) == 0,
         "failed: the error code and the message of the failed column are recorded", repr(res["message"][1, 2]))
ck.check("\n" not in res["message"][1, 2],
         "failed: the message is one line", "")
ck.check(os.path.isfile(os.path.join(d, "stats.toml")) and not os.path.exists(os.path.join(d, "columns.h5.tmp")),
         "failed: stats.toml is written and no .tmp file is left", "")
# the converged columns are what they are without the failure (columns do not influence each other: cold start)
d2 = setup("nofail", toml("columns", "cube.h5", columns='precision = "double"\nx_start = 2'), cubeF)
r2 = run_columns(d2)
res2 = read(os.path.join(d2, "columns.h5"))
ck.check(r2.returncode == EXIT_OK and same(res2["I"][0], res["I"][2]), "failed: the columns after it are those of a run without it (no memory of the failure)", "")

d = setup("maxfail", toml("columns", "cube.h5", columns='precision = "double"\nmax_failures = 1'), cubeF)
r = run_columns(d)
res = read(os.path.join(d, "columns.h5"))
snake = [(0, 0), (0, 1), (0, 2), (0, 3), (1, 3), (1, 2), (1, 1), (1, 0), (2, 0), (2, 1), (2, 2), (2, 3)]
st = [int(res["status"][i]) for i in snake]
ck.check(st == [1, 1, 1, 1, 1, 3] + [0] * 6 and r.returncode == EXIT_NOT_CONVERGED,
         "maxfail: max_failures = 1 stops after the first failed column; the rest is not run", f"(status {r.returncode}) {st}")
ck.check(bool(np.all(np.isnan(res["I"][2]))), "maxfail: the columns not run are NaN", "")

# --- 3. ranges and the snake order -----------------------------------------------------------------------------

d = setup("range", toml("columns", "cube.h5", columns='precision = "double"\nsnapshot = 1\nx_start = 1\nx_end = 3\ny_start = 1\ny_step = 2'), cubeA)
r = run_columns(d)
ck.check(r.returncode == EXIT_OK, "range: the run ends with status 0", f"(status {r.returncode})\n{r.tail(10)}")
res = read(os.path.join(d, "columns.h5"))
ck.check(res["I"].shape[:2] == (2, 2) and res["x_index"].tolist() == [1, 2] and res["y_index"].tolist() == [1, 3],
         "range: x = 1, 2 and y = 1, 3 are selected (x_index, y_index)", str((res["I"].shape, res["x_index"].tolist(), res["y_index"].tolist())))
ck.check(bool(np.all(res["x"] == np.array([100.0e3, 200.0e3]))) and bool(np.all(res["y"] == np.array([100.0e3, 300.0e3]))),
         "range: x and y are the coordinates of the selected columns", "")
order = []
for line in r.stdout.splitlines():
    if line.startswith("Column "):
        w = line.replace("(", " ").replace(")", " ").replace(",", " ").split()
        order.append((int(w[6]), int(w[9])))
ck.check(order == [(1, 1), (1, 3), (2, 3), (2, 1)], "range: snake order in the log: y forward on the first row of x, backward on the next", str(order))
fullA = read(os.path.join(work.join("runs", "units"), "columns.h5"))
ck.check(same(res["I"][0, 0], fullA["I"][1, 1]) and same(res["I"][1, 1], fullA["I"][2, 3]) and same(res["I"][0, 1], fullA["I"][1, 3]),
         "range: the selected columns are those of the full run (snapshot 1)", "")
ck.check(int(res["attrs"]["snapshot"]) == 1, "range: the snapshot is recorded", "")

# --- 4. refusals -----------------------------------------------------------------------------------------------


def refused(label, cube_kw=None, text=None, args=(), message="", cube=None, status=EXIT_FATAL, **tkw):
    if cube is None and cube_kw is not None:
        cube = make_cube("cube_" + label, **cube_kw)
    if cube is None:
        cube = cubeA
    if text is None:
        text = toml("columns", "cube.h5", **tkw)
    d = setup("refuse_" + label, text, cube)
    r = run_columns(d, args)
    ck.check(r.returncode == status and message in r.stdout, f"refuse {label}: status {status} and the message \"{message}\"",
             f"(status {r.returncode})\n{r.tail(8)}")
    ck.check("Column 1 of" not in r.stdout and not os.path.exists(os.path.join(d, "columns.h5")),
             f"refuse {label}: no column was run, no file written", "")


refused("bottom_first", dict(bottom_first=True), message="z")
refused("no_ne", dict(no_ne=True), message="electron_density")
refused("nhydr1", dict(nhydr=1), message="hydrogen_lte")
refused("no_field", message="field", polarization='mode = "full_stokes"')
refused("neg_vturb", dict(neg_vturb=True), message="velocity_turbulent of the cube")
refused("boundary", dict(boundary_top=1), message="boundary")
refused("boundary2", dict(boundary_bottom=0), message="boundary")
refused("stores", message="store", text=toml("columns", "cube.h5").replace("[output]", '[storage.background]\nstore = "file"\nfile = "background.dat"\n\n[output]'))
refused("range", message="x_start", columns="x_start = 7")
refused("snapshot", message="snapshot", columns="snapshot = 5")
refused("mode", message="mode", args=("--mode=ray",))
refused("ray", message="ray", text=toml("columns", "cube.h5") + '\n[[output.rays]]\nmuz = 0.5\n')
refused("other_geometry", message="columns", text=toml("plane_1d", "cube.h5", columns="x_start = 1"))
refused("keyword_file", message="looks like a keyword.input file", text="ATMOS_FILE = cube.h5\n", args=("--geometry=columns",))

d = setup("refuse_units_attr", toml("columns", "cube.h5"), None)
bad = work.join("cube_units.h5")
with h5py.File(cubeA, "r") as fi, h5py.File(bad, "w") as fo:
    for k in fi:
        fi.copy(k, fo)
    for k, v in fi.attrs.items():
        fo.attrs[k] = v
    fo["temperature"].attrs["units"] = "keV"
os.symlink(bad, os.path.join(d, "cube.h5"))
r = run_columns(d)
ck.check(r.returncode == EXIT_FATAL and "temperature" in r.stdout and "keV" in r.stdout, "refuse units_attr: units that are not K are refused, naming the dataset",
         f"(status {r.returncode})\n{r.tail(6)}")

# --- 5. a stop before a column ---------------------------------------------------------------------------------

d = setup("stop", toml("columns", "cube.h5", columns='precision = "double"\nsnapshot = 1'), cubeA)
stopfile = os.path.join(d, "STOP_RH")


def on_line(line):
    if line.startswith("Column 3 of") and not os.path.exists(stopfile):
        open(stopfile, "w").close()


r = execute_streaming(a.rh, d, args=("-i", "run.toml"), timeout=900, on_line=on_line)
ck.check(r.returncode == EXIT_NOT_CONVERGED, "stop: the exit status is 1", f"(status {r.returncode})\n{r.tail(8)}")
path = os.path.join(d, "columns.h5")
ck.check(os.path.isfile(path) and not os.path.exists(path + ".tmp"), "stop: columns.h5 is published, no .tmp file is left", "")
if os.path.isfile(path):
    res = read(path)
    st = [int(res["status"][i]) for i in snake]
    # --- the stop file is written when the test reads "Column 3 of" through a pipe, and the run goes on meanwhile, so
    #     under load the stop may be seen a column or more later (B-142); the contract checked is that of the column
    #     mode: a prefix of done columns (at least the three before the stop file), at most one stopped column, the
    #     rest not run, and the stop seen before the last column
    k = next((n for n, s in enumerate(st) if s != 1), len(st))
    rest = st[k + 1:] if k < len(st) and st[k] == 4 else st[k:]
    ck.check(3 <= k < len(st) and all(s == 0 for s in rest) and len(rest) > 0,
             "stop: a prefix of at least three done columns, at most one stopped, the rest not run", str(st))
    ck.check(all(not np.any(np.isnan(res["I"][snake[n]])) for n in range(k)) and
             all(bool(np.all(np.isnan(res["I"][snake[n]]))) for n in range(len(st)) if st[n] == 0),
             "stop: done columns have values, the columns not run are NaN", "")
    ck.check(same(res["I"][0, 0], fullA["I"][0, 0]) and same(res["I"][0, 2], fullA["I"][0, 2]), "stop: the done columns are those of the full run", "")
    ck.check(int(res["attrs"]["complete"]) == 0, "stop: complete = 0 in the file", "")
ck.check("Stopped on request" in r.stdout, "stop: the log says that the run was stopped and how many columns were not run", "")

ck.finish("columns", work)
