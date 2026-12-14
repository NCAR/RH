#!/usr/bin/env python3
"""End-to-end test of the input-atmosphere generators of rhanalyze (Q-102, python/rhanalyze/rhatmosgen.py).

usage: atmos_generators.py --rh PATH [--src DIR] [--work DIR] [-v]

The Python replacements of the IDL routines that idl/ had (split2datmos, split3datmos, resample3datmos, replic_atmos,
replic_atmos_3d, readaake, make2datmos, make3datmos, rotbroad, rotflux, maxwell_avg), without IDL:

  1. Round trips on Atmos/FALC_82.atmos, FALC_03x82.atmos and FALC_04x04x82.atmos: input_atmos.read + write gives the
     2-D and 3-D files byte for byte; replic_atmos and replic_atmos_3d of FALC_82 give the shipped 2-D and 3-D files (to the
     single precision of the IDL that wrote them); split2datmos of a column of FALC_03x82 is FALC_82 again.
  2. A fabricated cube in the XDR layout of readaake.pro (big-endian, x fastest; written here with numpy, not with the
     code under test, with different nx, ny and nz so that axis mix-ups show): readaake reads it back; make2datmos
     and make3datmos give the cuts, the sign of the vertical velocity, LTE hydrogen, dx, micro and the exact
     linear (T) and log-linear (rho, n_e) extrapolation on the new height grid; the 2-D cuts equal split3datmos of the 3-D atmosphere
     of the same cube; resample3datmos takes every stride-th column (also when the stride does not divide the number of
     columns); the field files are cut with the atmosphere.
  3. rotbroad and rotflux against analytic limits (no rotation, mu = 1, a linear profile, the variance of a Gaussian
     line, conservation of the integral) and maxwell_avg (constant cross section: Q (u0 + 1) gi kT / Ryd, with and
     without the part integrated from the table).
  4. The C readers accept the files that were written: gcheck of `rh` in 1-D (a column of FALC_03x82 as split2datmos
     writes it), 2-D (make2datmos, LTE hydrogen, NHydr = 1; split3datmos of a 3-D atmosphere) and 3-D
     (make3datmos), Ca II active; each ends with the line "gcheck: twice ... bit-identical" and status 0.

Exit status 77 (ctest: skipped) when numpy is not installed. 0 = pass."""
import os
import struct
import sys
import warnings

try:
    import numpy as np
except ImportError:
    print("numpy is not installed: skipped")
    sys.exit(77)

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse, prog
from rhtest.keywords import H6_CAII
from rhtest.output import xdr_counted_string
from rhtest.run import EXIT_OK, execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("gcheck1d", "gcheck2d", "gcheck3d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
sys.path.insert(0, os.path.join(a.src, "python"))
sys.dont_write_bytecode = True

from rhanalyze import rhatmosgen as G          # noqa: E402
from rhanalyze.rhatmos import input_atmos      # noqa: E402

ATMOS = os.path.join(a.src, "Atmos")
OUT = work.join("gen")
os.makedirs(OUT, exist_ok=True)


def out(name):
    return os.path.join(OUT, name)


def rel(x, y):
    """The largest |x - y| relative to the largest |x|."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.shape != y.shape:
        return np.inf
    return float(np.max(np.abs(x - y)) / max(np.max(np.abs(x)), 1e-300)) if x.size else 0.0


def relel(x, y):
    """The largest element-wise |x - y| / x for a strictly positive x: not hidden by the large values (n_e and rho span
    two orders of magnitude and more)."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    if x.shape != y.shape or not np.all(x > 0):
        return np.inf
    return float(np.max(np.abs(x - y) / x))


def same_atmos(name, x, y, tol, skip=()):
    """The attributes of two input_atmos objects agree: ck.value of the worst relative difference."""
    worst, worst_name = 0.0, ""
    for k, v in vars(x).items():
        if k in ("atmosfile", "Bfile", "type", "ID", "scale") or k in skip:
            continue
        d = rel(v, getattr(y, k))
        if k in ("T", "n_elec", "nH", "z") and np.all(np.asarray(v) > 0):        # strictly positive: also per element
            d = max(d, relel(v, getattr(y, k)))
        if d > worst:
            worst, worst_name = d, k
    ck.value(f"{name}: all attributes ({worst_name})", worst, tol)


def read_bytes(path):
    with open(path, "rb") as f:
        return f.read()


# --- 1. Round trips on the shipped atmospheres ---------------------------------------------------------------------------
for name, kind in (("FALC_03x82.atmos", "TWO_D_PLANE"), ("FALC_04x04x82.atmos", "THREE_D_PLANE")):
    atm = input_atmos(kind, os.path.join(ATMOS, name))
    atm.write(out("copy_" + name))
    ck.check(read_bytes(out("copy_" + name)) == read_bytes(os.path.join(ATMOS, name)),
             f"input_atmos read + write of {name} is byte-identical")
f1 = input_atmos("ONE_D_PLANE", os.path.join(ATMOS, "FALC_82.atmos"))
f1.write(out("copy_FALC_82.atmos"))
same_atmos("FALC_82.atmos read + write + read", f1, input_atmos("ONE_D_PLANE", out("copy_FALC_82.atmos")), 2e-6)

# replic_atmos* give the shipped files: the IDL that wrote them computed the heights in single precision
r2 = G.replic_atmos(os.path.join(ATMOS, "FALC_82.atmos"), out("r2.atmos"))
shipped2 = input_atmos("TWO_D_PLANE", os.path.join(ATMOS, "FALC_03x82.atmos"))
same_atmos("replic_atmos of FALC_82 against FALC_03x82.atmos", shipped2, input_atmos("TWO_D_PLANE", out("r2.atmos")), 2e-6, skip=("z",))
ck.value("replic_atmos z [km] against FALC_03x82.atmos (the IDL heights are single precision)", float(np.max(np.abs(shipped2.z - r2.z))), 2e-3)
r3 = G.replic_atmos_3d(os.path.join(ATMOS, "FALC_82.atmos"), out("r3.atmos"))
shipped3 = input_atmos("THREE_D_PLANE", os.path.join(ATMOS, "FALC_04x04x82.atmos"))
same_atmos("replic_atmos_3d of FALC_82 against FALC_04x04x82.atmos", shipped3, input_atmos("THREE_D_PLANE", out("r3.atmos")), 2e-6, skip=("z",))
ck.value("replic_atmos_3d z [km] against FALC_04x04x82.atmos", float(np.max(np.abs(shipped3.z - r3.z))), 2e-3)
# keywords of replic_atmos: Nz1, dx, vx
r2b = G.replic_atmos(os.path.join(ATMOS, "FALC_82.atmos"), out("r2b.atmos"), Nx=2, dx=[40., 60.], vx=np.arange(82.), Nz1=10)
ck.check((r2b.Nx, r2b.Nz) == (2, 72) and np.array_equal(r2b.dx, [40., 60.]) and np.array_equal(r2b.vx[1], np.arange(10., 82.))
         and np.allclose(r2b.z, r2.z[10:]) and np.array_equal(r2b.T[0], f1.T[10:]) and np.array_equal(r2b.vz[0], f1.v[10:]),
         "replic_atmos Nx, dx, vx and Nz1")
# split2datmos of a column of the 2-D file: the text file of FALC_82 (height scale) again, to the 7 digits of the format
s1 = G.split2datmos(os.path.join(ATMOS, "FALC_03x82.atmos"), out("s1.atmos"), 1)
t1 = input_atmos("ONE_D_PLANE", out("s1.atmos"))
ck.check(t1.scale == "GEOMETRIC_SCALE" and t1.Ndep == 82 and not t1.HLTE, "split2datmos: a height scale of 82 points with the hydrogen table")
for k in ("T", "n_elec", "v", "vturb", "nH"):
    ck.value(f"split2datmos column of FALC_03x82 against FALC_82: {k}", rel(getattr(f1, k), getattr(t1, k)), 2e-6)
ck.value("split2datmos column: heights", rel(shipped2.z, t1.height), 2e-8)

# --- 2. A fabricated cube in the layout of readaake.pro --------------------------------------------------------------------
nx, ny, nz = 5, 4, 7
rng = np.random.default_rng(102)
x = 30.0 * np.arange(nx)
y = 45.0 * np.arange(ny)
h = np.linspace(600.0, -150.0, nz)               # decreasing, as the cubes are
H = h[None, None, :]
cube = dict(
    te=(5000.0 + 2.0 * H + 40.0 * np.arange(nx)[:, None, None] + 90.0 * np.arange(ny)[None, :, None]),
    rho=1e-9 * np.exp(-H / 150.0) * (1 + np.arange(nx)[:, None, None]) * (1 + 0.5 * np.arange(ny)[None, :, None]),
    nne=1e12 * np.exp(-H / 200.0) * (1 + np.arange(ny)[None, :, None]) * (1 + 0.1 * np.arange(nx)[:, None, None]),
    abso=rng.random((nx, ny, nz)),
    ux=rng.standard_normal((nx, ny, nz)), uy=rng.standard_normal((nx, ny, nz)), uz=rng.standard_normal((nx, ny, nz)))
aake = out("aake.xdr")
with open(aake, "wb") as f:      # nx, ny, nz (int32), x, y, h, then the arrays [nx, ny, nz] (float32, x fastest), big-endian
    f.write(struct.pack(">3i", nx, ny, nz))
    for v in (x, y, h) + tuple(cube[k] for k in ("te", "rho", "nne", "abso", "ux", "uy", "uz")):
        f.write(np.asarray(v, dtype=">f4").tobytes(order="F"))
c = G.readaake(aake)
ck.check((c.nx, c.ny, c.nz) == (nx, ny, nz) and all(np.array_equal(getattr(c, k), np.float32(v)) for k, v in
                                                      [("x", x), ("y", y), ("h", h)] + [(k, cube[k]) for k in cube]),
         "readaake reads the cube back (dimensions, x, y, h and the seven arrays, float32)")
with open(out("short.xdr"), "wb") as f:
    f.write(read_bytes(aake)[:-4])
try:
    G.readaake(out("short.xdr"))
    ck.check(False, "readaake of a file that is 4 bytes short raises ValueError")
except ValueError:
    ck.check(True, "readaake of a file that is 4 bytes short raises ValueError")

cf = {k: np.float32(v).astype(float) for k, v in cube.items()}       # the cube as the routines see it
XMY_WH_AMU = 1.433896 * 1.008 * 1.660531E-24


def expected_nH(rho):
    return rho / XMY_WH_AMU * 1e6                # cm^-3 to m^-3


with open(out("long.xdr"), "wb") as f:
    f.write(read_bytes(aake) + b"\0\0\0\0\0\0\0\0")
with warnings.catch_warnings(record=True) as wl:
    warnings.simplefilter("always")
    cl = G.readaake(out("long.xdr"))
ck.check(len(wl) == 1 and "8 bytes" in str(wl[0].message) and np.array_equal(cl.uz, c.uz),
         "readaake of a file with 8 trailing bytes warns once (the IDL ignored them) and reads the cube")

# make2datmos: xcut (the horizontal axis is y and the horizontal velocity uy) and ycut, on the cube grid
for what, kw, idx, ax, hv in (("xcut=3", dict(xcut=3), (3, slice(None), slice(None)), y, "uy"),
                              ("ycut=2", dict(ycut=2), (slice(None), 2, slice(None)), x, "ux"),
                              ("xcut=0", dict(xcut=0), (0, slice(None), slice(None)), y, "uy"),        # 0 is a cut, not "no cut"
                              ("ycut=0", dict(ycut=0), (slice(None), 0, slice(None)), x, "ux")):
    m = G.make2datmos(c, out("m2.atmos"), micro=1.5, **kw)
    r = input_atmos("TWO_D_PLANE", out("m2.atmos"))
    n = len(ax)
    ok = (r.Nx, r.Nz, r.NHydr) == (n, nz, 1) and list(r.boundary) == [1, 1, 2]
    ck.check(ok, f"make2datmos {what}: Nx, Nz, NHydr = 1, boundary periodic / zero / thermalized")
    dx = np.roll(ax, -1) - ax
    dx[-1] = dx[0]
    ck.value(f"make2datmos {what}: dx and z [km]", max(rel(dx, r.dx), rel(h, r.z)), 1e-6)
    ck.value(f"make2datmos {what}: T (element-wise)", relel(cf["te"][idx], r.T), 1e-14)
    ck.value(f"make2datmos {what}: n_e [m^-3] (element-wise)", relel(cf["nne"][idx] * 1e6, r.n_elec), 1e-12)
    ck.value(f"make2datmos {what}: horizontal velocity {hv}", rel(cf[hv][idx], r.vx), 1e-14)
    ck.value(f"make2datmos {what}: vz = -uz (positive = upflow)", rel(-cf["uz"][idx], r.vz), 1e-14)
    ck.value(f"make2datmos {what}: LTE hydrogen from rho (element-wise)", relel(expected_nH(cf["rho"][idx])[:, :, None], r.nH), 1e-12)
    ck.check(np.all(r.vturb == 1.5), f"make2datmos {what}: scalar micro is constant")
for bad in (dict(), dict(xcut=1, ycut=1)):
    try:
        G.make2datmos(c, out("m2.atmos"), **bad)
        ck.check(False, f"make2datmos with {bad or 'no cut'} raises ValueError")
    except ValueError:
        ck.check(True, f"make2datmos with {bad or 'no cut'} raises ValueError")

# on a new height grid: T linear, rho and n_e exponential in the height here, so that the interpolation and the linear
# extrapolation of the logarithm beyond the cube (650 km, -200 km) are exact
hgrid = np.linspace(650.0, -200.0, 11)
micro_cube = np.linspace(0.0, 3.0, nz)
m = G.make2datmos(c, out("m2g.atmos"), ycut=1, hgrid=hgrid, micro=micro_cube)
r = input_atmos("TWO_D_PLANE", out("m2g.atmos"))
Hg = hgrid[None, :]
te_exp = 5000.0 + 2.0 * Hg + 40.0 * np.arange(nx)[:, None] + 90.0 * 1
rho_exp = 1e-9 * np.exp(-Hg / 150.0) * (1 + np.arange(nx)[:, None]) * (1 + 0.5 * 1)
ne_exp = 1e12 * np.exp(-Hg / 200.0) * (1 + 1) * (1 + 0.1 * np.arange(nx)[:, None])
ck.check(r.Nz == 11 and np.array_equal(r.z, hgrid), "make2datmos hgrid: Nz = 11, z = hgrid")
ck.value("make2datmos hgrid: T on the new grid, with linear extrapolation (element-wise)", relel(te_exp, r.T), 2e-6)
ck.value("make2datmos hgrid: n_e on the new grid (log-linear, element-wise)", relel(ne_exp * 1e6, r.n_elec), 2e-6)
ck.value("make2datmos hgrid: LTE hydrogen on the new grid (log-linear, element-wise)", relel(expected_nH(rho_exp)[:, :, None], r.nH), 2e-6)
ck.value("make2datmos hgrid: micro given on the cube grid is interpolated (linear in the height here: exact also beyond the cube)",
         rel(np.tile(3.0 * (hgrid - h[0]) / (h[-1] - h[0]), (nx, 1)), r.vturb), 2e-6)
ck.check(np.array_equal(G.make2datmos(c, out("m2e.atmos"), ycut=1, hgrid=np.linspace(650, -200, 11), micro=np.arange(11.)).vturb[2],
                        np.arange(11.)), "make2datmos: micro with the length of hgrid is on the new grid")
try:
    G.make2datmos(c, out("m2e.atmos"), ycut=1, hgrid=hgrid, micro=np.arange(5.))
    ck.check(False, "make2datmos: a micro of the wrong length raises ValueError")
except ValueError:
    ck.check(True, "make2datmos: a micro of the wrong length raises ValueError")

# make3datmos
m3 = G.make3datmos(c, out("m3.atmos"), micro=2.0)
r3c = input_atmos("THREE_D_PLANE", out("m3.atmos"))
ck.check((r3c.Nx, r3c.Ny, r3c.Nz, r3c.NHydr) == (nx, ny, nz, 1) and list(r3c.boundary) == [1, 2] and r3c.dx == 30.0 and r3c.dy == 45.0,
         "make3datmos: dimensions, boundary, dx and dy")
for k, v in (("T", cf["te"]), ("n_elec", cf["nne"] * 1e6), ("vx", cf["ux"]), ("vy", cf["uy"]), ("vz", -cf["uz"])):
    ck.value(f"make3datmos: {k}", rel(v, getattr(r3c, k)), 1e-12)
    if k in ("T", "n_elec"):
        ck.value(f"make3datmos: {k} (element-wise)", relel(v, getattr(r3c, k)), 1e-12)
ck.value("make3datmos: LTE hydrogen (element-wise)", relel(expected_nH(cf["rho"])[:, :, :, None], r3c.nH), 1e-12)
ck.check(np.all(r3c.vturb == 2.0), "make3datmos: scalar micro is constant (the IDL wrote zero)")
m3g = G.make3datmos(c, out("m3g.atmos"), hgrid=hgrid)
Hg3 = hgrid[None, None, :]
ck.value("make3datmos hgrid: T, linear extrapolation (element-wise)", relel(5000.0 + 2.0 * Hg3 + 40.0 * np.arange(nx)[:, None, None] + 90.0 * np.arange(ny)[None, :, None], m3g.T), 2e-6)
ck.value("make3datmos hgrid: n_e, log-linear (element-wise)", relel(1e12 * 1e6 * np.exp(-Hg3 / 200.0) * (1 + np.arange(ny)[None, :, None]) * (1 + 0.1 * np.arange(nx)[:, None, None]), m3g.n_elec), 2e-6)

# the cuts of the 3-D atmosphere are the 2-D atmospheres of the same cube
for what, kw, cut in (("row 2", dict(row=2), dict(ycut=2)), ("column 3", dict(column=3), dict(xcut=3))):
    sp = G.split3datmos(out("m3.atmos"), atmos_out=out("sp.atmos"), **kw)
    same_atmos(f"split3datmos {what} of make3datmos against make2datmos", G.make2datmos(c, out("mm.atmos"), micro=2.0, **cut), sp,
               1e-14, skip=("dx", "boundary", "atmosfile"))
    ck.check(list(sp.boundary) == [1, 1, 2] and np.allclose(sp.dx, 30.0 if "row" in kw else 45.0), f"split3datmos {what}: periodic boundary and dx")
for what, kw, cut in (("row 0", dict(row=0), dict(ycut=0)), (f"row {ny - 1}", dict(row=ny - 1), dict(ycut=ny - 1)),
                      ("column 0", dict(column=0), dict(xcut=0)), (f"column {nx - 1}", dict(column=nx - 1), dict(xcut=nx - 1))):
    sp = G.split3datmos(out("m3.atmos"), atmos_out=out("sp.atmos"), **kw)            # without the field file; 0 is a valid index
    same_atmos(f"split3datmos {what} (no field) against make2datmos", G.make2datmos(c, out("mm.atmos"), micro=2.0, **cut), sp,
               1e-14, skip=("dx", "boundary", "atmosfile"))
with warnings.catch_warnings():
    warnings.simplefilter("ignore")
    rs3 = G.resample3datmos(out("m3.atmos"), 2)                                         # no field file
ck.check(np.array_equal(rs3.T, r3c.T[::2, ::2]) and (rs3.Nx, rs3.Ny) == (3, 2), "resample3datmos without a field file")
with warnings.catch_warnings(record=True) as wl:
    warnings.simplefilter("always")
    rs4 = G.resample3datmos(out("m3.atmos"), 3, atmos_out=out("rs4.atmos"))           # 3 divides neither 5 nor 4
ck.check(len(wl) == 1 and "does not divide" in str(wl[0].message), "resample3datmos: a stride that does not divide Nx warns")
got = input_atmos("THREE_D_PLANE", out("rs4.atmos"))
ck.check((got.Nx, got.Ny) == (2, 2) and got.dx == 90.0 and got.dy == 135.0 and np.array_equal(got.T, r3c.T[::3, ::3])
         and np.array_equal(got.vz, r3c.vz[::3, ::3]) and np.array_equal(got.nH, r3c.nH[::3, ::3]),
         "resample3datmos stride 3 on 5 x 4 columns: columns 0 and 3 (ceil(5/3) = 2, ceil(4/3) = 2), dx, dy, the arrays")
for bad in (dict(), dict(row=1, column=1), dict(row=ny), dict(column=nx), dict(row=-1)):
    try:
        G.split3datmos(out("m3.atmos"), atmos_out=out("sp.atmos"), **bad)
        ck.check(False, f"split3datmos with {bad or 'neither'} raises ValueError")
    except ValueError:
        ck.check(True, f"split3datmos with {bad or 'neither'} raises ValueError")

# the field files: row and column cuts and the stride
B = [rng.random((nx, ny, nz)) * s for s in (1e-1, 3.0, 6.0)]
at = input_atmos("THREE_D_PLANE", out("f3.atmos"), New=True)
for k, v in vars(r3c).items():
    if k not in ("atmosfile", "Bfile"):
        setattr(at, k, v)
at.B, at.gamma, at.chi = B
at.write(Bfile=out("f3.B"))
for what, kw, cut in (("row", dict(row=1), (slice(None), 1, slice(None))), ("column", dict(column=2), (2, slice(None), slice(None)))):
    G.split3datmos(out("f3.atmos"), magnetic=True, **kw)
    tag = "_y001" if "row" in kw else "_x002"
    got = input_atmos("TWO_D_PLANE", out("f3" + tag + ".atmos"), Bfile=out("f3" + tag + ".B"))
    ck.check(all(np.array_equal(f[cut], getattr(got, n)) for f, n in zip(B, ("B", "gamma", "chi"))), f"split3datmos {what} with the field file: B, gamma and chi cut")
with warnings.catch_warnings():
    warnings.simplefilter("ignore")           # 2 divides neither Nx = 5 (the warning is tested below)
    rs = G.resample3datmos(out("f3.atmos"), 2, magnetic=True)
got = input_atmos("THREE_D_PLANE", out("f3_stride02.atmos"), Bfile=out("f3_stride02.B"))
sl = (slice(None, None, 2), slice(None, None, 2), slice(None))
ck.check((got.Nx, got.Ny) == (3, 2) and got.dx == 60.0 and got.dy == 90.0 and np.array_equal(got.T, r3c.T[sl]) and np.array_equal(got.nH, r3c.nH[sl])
         and np.array_equal(got.vy, r3c.vy[sl]) and all(np.array_equal(f[sl], getattr(got, n)) for f, n in zip(B, ("B", "gamma", "chi"))),
         "resample3datmos stride 2 on 5 x 4 columns: 3 x 2 columns (the IDL wrote Nx/stride = 2), dx, dy, the arrays and the field")

# split2datmos with LTE hydrogen: the table has the total hydrogen density in the first column and zeros in the others
sp1 = G.split2datmos(out("m2.atmos"), out("sp1.atmos"), 2)
lines = [l for l in open(out("sp1.atmos")) if not l.startswith("*")]
m2 = input_atmos("TWO_D_PLANE", out("m2.atmos"))
tab = np.array([[float(v) for v in l.split()] for l in lines[4:4 + nz]])
hyd = np.array([[float(v) for v in l.split()] for l in lines[4 + nz:]])
ck.check(len(lines) == 4 + 2 * nz and hyd.shape == (nz, 6) and np.all(hyd[:, 1:] == 0), "split2datmos of an NHydr = 1 atmosphere: the table of hydrogen populations with the total in column 1")
ck.value("split2datmos NHydr = 1: the T, n_e [cm^-3] and v columns and the total hydrogen [cm^-3]",
         max(rel(m2.T[2], tab[:, 1]), rel(m2.n_elec[2] * 1e-6, tab[:, 2]), rel(m2.vz[2], tab[:, 3]), rel(m2.nH[2, :, 0] * 1e-6, hyd[:, 0])), 1e-4)       # the table has five digits
try:
    G.split2datmos(out("m2.atmos"), out("sp1.atmos"), 99)
    ck.check(False, "split2datmos with an index out of range raises ValueError")
except ValueError:
    ck.check(True, "split2datmos with an index out of range raises ValueError")

# --- 3. rotbroad, rotflux and maxwell_avg against analytic limits -------------------------------------------------------------
lam = 500.0 + 0.001 * np.arange(1001)                              # nm
sig = 0.01
line = 1.0 - 0.5 * np.exp(-0.5 * ((lam - 500.5) / sig)**2)
ck.check(np.array_equal(G.rotbroad(lam, line, 1.0, 20.0), line), "rotbroad: mu = 1 returns the intensity")
ck.check(G.rotbroad(lam, line, 1.0, 20.0) is not line, "rotbroad: mu = 1 returns a copy, not the input object")
ck.value("rotbroad: a decreasing wavelength grid gives the same profile (reversed) as the increasing one",
         float(np.max(np.abs(G.rotbroad(lam[::-1], line[::-1], 0.5, 12.0)[::-1] - G.rotbroad(lam, line, 0.5, 12.0)))), 1e-12)
ck.value("rotbroad: a decreasing grid, large shift (clamped at the ends)",
         float(np.max(np.abs(G.rotbroad(lam[::-1], line[::-1], 0.5, 400.0)[::-1] - G.rotbroad(lam, line, 0.5, 400.0)))), 1e-12)
ck.value("rotbroad: v_rot = 0 returns the intensity", float(np.max(np.abs(G.rotbroad(lam, line, 0.5, 0.0) - line))), 1e-12)
lin = 2.0 + 0.3 * (lam - 500.0)
ck.value("rotbroad: a linear profile is unchanged (the shifts average to zero)", float(np.max(np.abs(G.rotbroad(lam, lin, 0.5, 12.0)[100:900] - lin[100:900]))), 1e-12)
vrot, mu = 8.0, 0.6
b = G.rotbroad(lam, line, mu, vrot, Nphi=101)
w = 1.0 - line                                                      # the line depth, a Gaussian of variance sig^2
wb = 1.0 - b
cen = np.sum(wb * lam) / np.sum(wb)
var = np.sum(wb * (lam - cen)**2) / np.sum(wb)
delta = 500.5 * vrot * np.sqrt(1.0 - mu**2) * 1e3 / G.CLIGHT        # nm: the largest shift
ck.value("rotbroad: variance of a Gaussian line, sigma^2 + delta^2 / 2 (relative)", abs(var / (sig**2 + 0.5 * delta**2) - 1.0), 2e-3)
ck.value("rotbroad: the integral of the line is conserved (relative)", abs(np.sum(wb) / np.sum(w) - 1.0), 1e-6)
ck.check(np.all(np.isfinite(G.rotbroad(lam, line, 0.5, 400.0))), "rotbroad: shifts beyond the ends of the wavelength grid are clamped, finite")
spec = np.stack([line, line, line], axis=1)
fl = G.rotflux(lam, spec, [0.3, 0.6, 0.9], [0.2, 0.3, 0.5], 0.0)
ck.value("rotflux: v_rot = 0 gives 2 pi sum(w mu) I", float(np.max(np.abs(fl - 2 * np.pi * (0.2 * 0.3 + 0.3 * 0.6 + 0.5 * 0.9) * line))), 1e-12)

KB, RY = G.KBOLTZMANN, G.E_RYDBERG
Q0, gi, T, E0 = 3.7, 4.0, 8000.0, 0.25
E = np.linspace(E0, 12.0, 2000)
u0 = E0 * RY / (KB * T)
exact = gi * KB * T / RY * Q0 * (u0 + 1.0)
ck.value("maxwell_avg: constant Q, Gauss-Laguerre only: gi kT/Ryd Q (u0 + 1)", abs(G.maxwell_avg(gi, T, E0, E0, E, np.full_like(E, Q0)) / exact - 1.0), 1e-12)
ck.value("maxwell_avg: constant Q, linear part up to E = 0.6 Ryd, the rest by Gauss-Laguerre (continuous at the join)",
         abs(G.maxwell_avg(gi, T, E0, 0.6, E, np.full_like(E, Q0)) / exact - 1.0), 1e-4)
# Q ~ 1/E: u Q exp(u0 - u) = const exp(u0 - u): Ohm = Q(E0) E0/(kT/Ryd...) -> (u0 Q0)(1 - exp(u0 - u1)) + tail; the sum is u0 Q0
Qe = Q0 * E0 / E
ck.value("maxwell_avg: Q = Q0 E0 / E gives gi kT/Ryd u0 Q0 (the integral of exp(u0 - u))", abs(G.maxwell_avg(gi, T, E0, E0, E, Qe) / (gi * KB * T / RY * u0 * Q0) - 1.0), 1e-2)

# the spline beyond the table: maxwell_avg holds the end values (splineEval of the RH C code), _int_tabulated never leaves it
xs_, ys_ = np.array([0.0, 1.0, 2.5, 3.0]), np.array([1.0, 3.0, 2.0, 5.0])
ck.check(np.array_equal(G.natural_spline(xs_, ys_, np.array([-1.0, 4.0]), extrapolate="constant"), np.array([1.0, 5.0])),
         "natural_spline: extrapolate='constant' holds the end values")
ck.value("natural_spline: interior equals the linear-extrapolation variant", float(np.max(np.abs(
    G.natural_spline(xs_, ys_, np.linspace(0, 3, 31), extrapolate="constant") - G.natural_spline(xs_, ys_, np.linspace(0, 3, 31))))), 0.0)

# --- 4. The C readers accept the files ------------------------------------------------------------------------------------------
G_KEYWORDS = [("SOLVER", "FIXED_POINT"), ("NG_ORDER", "0"), ("PRD_NG_ORDER", "0"), ("PRD_ITER_LIMIT", "0"),
              ("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("PRD_N_MAX_ITER", "0"), ("PRD_ANGLE_DEP", "PRD_ANGLE_AVER"),
              ("N_THREADS", "1"), ("PRINT_CPU", "FALSE"), ("STARTING_J", "NEW_J"), ("KURUCZ_DATA", "none"), ("SOLVE_NE", "NONE"),
              ("COLL_RELAX_NSTEP", "0")]

# a cube with a solar-like atmosphere (FALC_82 interpolated to the heights of the cube), for the C readers
fal = input_atmos("TWO_D_PLANE", os.path.join(ATMOS, "FALC_03x82.atmos"))
hh = np.linspace(1500.0, -50.0, 30)                                # km; FALC_03x82.z is 2200 ... 0 km, decreasing
zf = fal.z
mnx, mny = 4, 3
tf = np.interp(hh[::-1], zf[::-1], fal.T[0][::-1])[::-1]
nf = np.interp(hh[::-1], zf[::-1], np.log(fal.n_elec[0] * 1e-6)[::-1])[::-1]
rf = np.interp(hh[::-1], zf[::-1], np.log(fal.nH[0].sum(axis=1) * 1e-6 * 1.4 * 1.66e-24)[::-1])[::-1]
shape = (mnx, mny, len(hh))
rg = np.random.default_rng(7)
gc = dict(te=tf * (1 + 0.03 * rg.random(shape)), rho=np.exp(rf) * (1 + 0.1 * rg.random(shape)), nne=np.exp(nf) * (1 + 0.1 * rg.random(shape)),
          abso=np.zeros(shape), ux=2.0 * rg.standard_normal(shape), uy=2.0 * rg.standard_normal(shape), uz=2.0 * rg.standard_normal(shape))
with open(out("gc.xdr"), "wb") as f:
    f.write(struct.pack(">3i", mnx, mny, len(hh)))
    for v in (30.0 * np.arange(mnx), 30.0 * np.arange(mny), hh) + tuple(gc[k] for k in ("te", "rho", "nne", "abso", "ux", "uy", "uz")):
        f.write(np.asarray(v, dtype=">f4").tobytes(order="F"))
G.make2datmos(out("gc.xdr"), out("gc2d.atmos"), ycut=1)
G.make3datmos(out("gc.xdr"), out("gc3d.atmos"), micro=1.0)
G.split3datmos(out("gc3d.atmos"), row=1, atmos_out=out("gc3d_row.atmos"))
G.split2datmos(os.path.join(ATMOS, "FALC_03x82.atmos"), out("gc1d.atmos"), 1)
G.split2datmos(out("gc2d.atmos"), out("gc1d_lte.atmos"), 2)
G.replic_atmos(os.path.join(ATMOS, "FALC_82.atmos"), out("gcr2.atmos"), Nx=2, Nz1=40)
G.replic_atmos_3d(os.path.join(ATMOS, "FALC_82.atmos"), out("gcr3.atmos"), Nx=2, Ny=2, Nz1=50)


LTE = [("HYDROGEN_LTE", "TRUE")]          # the files with NHydr = 1 hold the total hydrogen density only


def keywords(atmosfile, extra=(), more=()):
    """G_KEYWORDS, ATMOS_FILE, then extra and more (a later pair replaces an earlier one of the same keyword)."""
    kw = dict(G_KEYWORDS)
    kw["ATMOS_FILE"] = atmosfile
    kw.update(dict(extra))
    kw.update(dict(more))
    return list(kw.items())


def gcheck(name, geom, program, atmosfile, extra=()):
    d = prepare(work, name, {"1d": "rhf1d", "2d": "rhsc2d", "3d": "rhsc3d"}[geom], keywords(atmosfile, extra), H6_CAII)
    r = execute(program, d, ["--steps", "2", "--lag", "1"], timeout=900)
    lines = [l for l in r.stdout.splitlines() if l.startswith("gcheck: twice")]
    ok = r.returncode == EXIT_OK and len(lines) == 1 and "bit-identical" in lines[0]
    ck.report(ok, f"gcheck {geom} {name}: {lines[0][8:] if lines else 'no gcheck line'} (status {r.returncode})",
              f"gcheck {name} (status {r.returncode}; see {d}/out.log)")


gcheck("split2datmos", "1d", a.gcheck1d, out("gc1d.atmos"))
gcheck("split2datmos_lte", "1d", a.gcheck1d, out("gc1d_lte.atmos"), LTE)
gcheck("make2datmos", "2d", a.gcheck2d, out("gc2d.atmos"), LTE)
gcheck("split3datmos", "2d", a.gcheck2d, out("gc3d_row.atmos"), LTE)
gcheck("replic_atmos", "2d", a.gcheck2d, out("gcr2.atmos"))
gcheck("make3datmos", "3d", a.gcheck3d, out("gc3d.atmos"), LTE)
gcheck("replic_atmos_3d", "3d", a.gcheck3d, out("gcr3.atmos"))


# --- 5. The C readers and the units ----------------------------------------------------------------------------------------
# gcheck proves that the files parse. What the C code read back is in the output of a short real run: geometry.out holds
# the heights, the horizontal spacings and the velocities in m and m/s (the readers multiply the km and km/s of the files
# by 1000: cart2d/readatmos_xdr.c, cart3d/readatmos_xdr.c) and atmos.out the field (B in T, gamma and chi in rad, not
# scaled). A file whose heights were in m, or whose velocities were in m/s, would show here by the factor 1000. N_MAX_ITER = 1
# (the run does not converge, status 1: that is not the point); 2 to 15 s each.
def xdr_read(d, name, shapes):
    """The int32 and big-endian double records of the file d/name: shapes is a list of ("i", n) and ("d", n)."""
    raw = read_bytes(os.path.join(d, name))
    pos, res = 0, []
    for kind, n in shapes:
        res.append(np.frombuffer(raw, ">i4" if kind == "i" else ">f8", n, pos))
        pos += 4 * n if kind == "i" else 8 * n
    return res, raw, pos


def readback(name, geom, atmosfile, more=()):
    """A short run of rh on atmosfile; returns the run directory."""
    d = prepare(work, name, {"1d": "rhf1d", "2d": "rhsc2d", "3d": "rhsc3d"}[geom],
                keywords(atmosfile, more=[("N_MAX_ITER", "1")] + list(more)), H6_CAII)
    r = execute(prog(a.rh, geom), d, [], timeout=900)
    ok = r.ran and os.path.isfile(os.path.join(d, "geometry.out"))
    ck.report(ok, f"run {name}: status {r.returncode}, geometry.out written", f"run {name} (status {r.returncode}; see {d}/out.log)")
    return d


def geometry_2d(d):
    (hdr,), raw, pos = xdr_read(d, "geometry.out", [("i", 5)])
    nrays, nx, nz = (int(v) for v in hdr[1:4])
    (_, _, _, _, x, z, vx, vz), _, _ = xdr_read(d, "geometry.out", [("i", 5), ("d", nrays), ("d", nrays), ("d", nrays), ("d", nx), ("d", nz),
                                                                  ("d", nx * nz), ("d", nx * nz)])
    return nx, nz, x, z, vx.reshape(nz, nx), vz.reshape(nz, nx)


def geometry_3d(d):
    (hdr,), raw, pos = xdr_read(d, "geometry.out", [("i", 6)])
    nrays, nx, ny, nz = (int(v) for v in hdr[1:5])
    n = nx * ny * nz
    (_, _, _, _, dx, dy, z, vx, vy, vz), _, _ = xdr_read(d, "geometry.out", [("i", 6), ("d", nrays), ("d", nrays), ("d", nrays), ("d", 1), ("d", 1),
                                                                             ("d", nz), ("d", n), ("d", n), ("d", n)])
    return (nx, ny, nz), float(dx[0]), float(dy[0]), z, [v.reshape(nz, ny, nx) for v in (vx, vy, vz)]


# 2-D: make2datmos of the cube (random velocities of a few km/s, heights 1500 ... -50 km)
d2 = readback("units2d", "2d", out("gc2d.atmos"), LTE)
a2 = input_atmos("TWO_D_PLANE", out("gc2d.atmos"))
nx2, nz2, x2, z2, vx2, vz2 = geometry_2d(d2)
ck.check((nx2, nz2) == (a2.Nx, a2.Nz) and a2.z.max() > 1000.0 and np.abs(a2.vz).max() > 1.0 and np.abs(a2.vx).max() > 1.0,
         "units 2-D: the atmosphere has heights of 10^3 km and velocities of km/s (a unit mix-up cannot hide)")
ck.value("units 2-D: heights read by the C code [m] = z [km] x 1000", relel(1.0e3 * a2.z[:-1], z2[:-1]), 1e-13)
ck.value("units 2-D: x spacing [m] = dx [km] x 1000", abs((x2[1] - x2[0]) / (1.0e3 * a2.dx[0]) - 1.0), 1e-13)
ck.value("units 2-D: vx [m/s] = vx [km/s] x 1000", rel(1.0e3 * a2.vx.T, vx2), 1e-13)
ck.value("units 2-D: vz [m/s] = vz [km/s] x 1000", rel(1.0e3 * a2.vz.T, vz2), 1e-13)

# 2-D with the field file: STOKES_INPUT, B in T, gamma and chi in rad (readB); the file is written by input_atmos
bfield = input_atmos("TWO_D_PLANE", out("gcB.atmos"), New=True)
for k, v in vars(a2).items():
    if k not in ("atmosfile", "Bfile"):
        setattr(bfield, k, v)
rb = np.random.default_rng(3)
bfield.B = 0.02 + 0.05 * rb.random(a2.T.shape)                                    # T (200 - 700 G)
bfield.gamma = 1.5 * rb.random(a2.T.shape)                                        # rad, 0 ... pi / 2
bfield.chi = 3.0 * rb.random(a2.T.shape)                                          # rad
bfield.write(Bfile=out("gcB.B"))
POL = [("STOKES_MODE", "FIELD_FREE"), ("STOKES_INPUT", out("gcB.B"))]
gcheck("magnetic_2d", "2d", a.gcheck2d, out("gcB.atmos"), LTE + POL)
dB = readback("units2d_B", "2d", out("gcB.atmos"), LTE + POL)
nsp = a2.Nx * a2.Nz
raw = read_bytes(os.path.join(dB, "atmos.out"))
nlev, nelem, _ = struct.unpack(">3i", raw[:12])
off = 12 + 3 * 8 * nsp + 8 * nlev * nsp
_, off = xdr_counted_string(raw, off)           # the atmosphere ID, then Nelem x (counted ID, weight, abundance)
for _i in range(nelem):
    _, off = xdr_counted_string(raw, off)
    off += 16
stokes = struct.unpack(">i", raw[off:off + 4])[0]
fld = [np.frombuffer(raw, ">f8", nsp, off + 4 + 8 * nsp * i).reshape(a2.Nz, a2.Nx) for i in range(3)]
ck.check(stokes == 1 and off + 4 + 3 * 8 * nsp == len(raw), "units 2-D with a field: atmos.out holds the field (B, gamma, chi)")
for nm, f, ref in (("B [T]", fld[0], bfield.B), ("gamma [rad]", fld[1], bfield.gamma), ("chi [rad]", fld[2], bfield.chi)):
    ck.value(f"units 2-D with a field: {nm} as the C code read it (not scaled)", relel(ref.T, f), 1e-13)

# 3-D: replic_atmos_3d of FALC_82 with a horizontal velocity profile [km/s]; the heights and vz come from the 1-D file
v3 = np.linspace(-4.0, 6.0, 82)
G.replic_atmos_3d(os.path.join(ATMOS, "FALC_82.atmos"), out("gcr3v.atmos"), Nx=2, Ny=2, dx=70.0, dy=110.0, vx=v3, vy=-0.5 * v3, Nz1=50)
d3 = readback("units3d", "3d", out("gcr3v.atmos"))
a3 = input_atmos("THREE_D_PLANE", out("gcr3v.atmos"))
n3, dx3, dy3, z3, (vx3, vy3, vz3) = geometry_3d(d3)
ck.check(n3 == (2, 2, 32) and np.abs(a3.vx).max() > 1.0 and a3.z.max() > 100.0,
         "units 3-D: the atmosphere has heights of 10^2 km and more and velocities of km/s")
ck.value("units 3-D: heights read by the C code [m] = z [km] x 1000", relel(1.0e3 * a3.z[:-1], z3[:-1]), 1e-13)
ck.value("units 3-D: dx and dy [m] = [km] x 1000", max(abs(dx3 / 7.0e4 - 1.0), abs(dy3 / 1.1e5 - 1.0)), 1e-13)
# (vz of FALC_82 is zero: the 2-D case above has a vz; the columns are identical, so this is not a test of the axis order)
for nm, ref, v in (("vx", a3.vx, vx3), ("vy", a3.vy, vy3)):
    ck.value(f"units 3-D: {nm} [m/s] = {nm} [km/s] x 1000", rel(1.0e3 * ref.transpose(2, 1, 0), v), 1e-13)


ck.finish("atmos_generators", work)
