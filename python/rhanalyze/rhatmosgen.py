"""
Generators and converters of RH input atmospheres, and two small numerical helpers (Q-102)

These replace the IDL routines of the retired idl/ directory that were still useful. The file formats are
those of rhatmos.input_atmos (1-D text, 2-D and 3-D XDR, with the optional XDR field file); every function that
writes a file builds an input_atmos(..., New=True) and calls its write(), and returns it. Units are those of
input_atmos: the 2-D and 3-D files and their attributes hold lengths and heights in km, velocities in km/s,
densities in m^-3 (the 1-D text file holds cm^-3; input_atmos converts).

    IDL routine           Python
    ---------------------------------------------------------------------------
    split2datmos          split2datmos(twod_in, oned_out, x_index)
    split3datmos          split3datmos(atmos_in, row=..., column=..., magnetic=...)
    resample3datmos       resample3datmos(atmos_in, stride, magnetic=...)
    replic_atmos          replic_atmos(atmos_in, atmos_out, Nx=3, dx=100.0, vx=None, Nz1=0)
    replic_atmos_3d       replic_atmos_3d(atmos_in, atmos_out, Nx=4, Ny=4, dx=100.0, dy=100.0, ...)
    readaake              readaake(filename)
    make2datmos           make2datmos(cube, atmos_out, xcut=... or ycut=..., hgrid=None, micro=None)
    make3datmos           make3datmos(cube, atmos_out, hgrid=None, micro=None)
    rotbroad, rotflux     rotbroad(...), rotflux(...)
    maxwell_avg           maxwell_avg(gi, T, E0, Elin, E, Q)

Where the IDL was stale or wrong the Python follows its intent, as listed in the docstrings (the IDL files are in
the git history of the branch chrysalis before the commit that deleted idl/).

Only numpy is needed.
"""
import warnings

import numpy as np

from rhanalyze.rhatmos import input_atmos

# --- constants (src/include/constant.h and the IDL routines) -------------------------------------------------------

CM_TO_M = 1.0E-02
KM_TO_M = 1.0E+03
CLIGHT = 2.99792458E+08
KBOLTZMANN = 1.380658E-23
E_RYDBERG = 2.1798741E-18

# boundary conditions of the files (geometry.h): z = [IRRADIATED=0, ZERO=1, THERMALIZED=2], x periodic = 1
PERIODIC = 1
ZERO = 1
THERMALIZED = 2

# hydrogen mass per hydrogen atom (replic_atmos*: WGHT_PER_H * AMU kg), and the LTE hydrogen density from the
# density of a granulation cube (make2/3datmos: rho = nH * XMY * WH * AMU, cgs)
WGHT_PER_H = 1.4350
AMU = 1.6605402E-27
XMY = 1.433896
WH = 1.008
AMU_CGS = 1.660531E-24


def _new(kind, path):
    return input_atmos(kind, path, New=True)


def _stem(path, suffix=".atmos"):
    return path[:-len(suffix)] if path.endswith(suffix) else path


# --- 2-D and 3-D to smaller atmospheres ----------------------------------------------------------------------------

def split2datmos(twod_in, oned_out, x_index):
    """The column x_index (0-based) of a 2-D atmosphere as a 1-D text atmosphere on a geometric (height, km)
    scale, log g = 4.44, written to oned_out; returns the input_atmos. Replaces split2datmos.pro.

    A 2-D atmosphere with NHydr = 1 (LTE hydrogen: the total hydrogen density in nH[..., 0]) gives the table of
    hydrogen populations with the total in the first column and zeros in the others, as the IDL wrote it; run it with
    HYDROGEN_LTE = TRUE, as the 2-D file."""
    a2 = input_atmos("TWO_D_PLANE", twod_in)
    if not 0 <= x_index < a2.Nx:
        raise ValueError("split2datmos: x_index must be between 0 and {0:d}".format(a2.Nx - 1))

    a1 = _new("ONE_D_PLANE", oned_out)
    a1.ID = "Column #{0:2d}, extracted from: {1}".format(x_index, twod_in)
    a1.scale = "GEOMETRIC_SCALE"
    a1.grav = 10.0**4.44 * CM_TO_M
    a1.Ndep = a2.Nz
    a1.NHydr = 6
    a1.height = a2.z.copy()
    a1.T = a2.T[x_index, :].copy()
    a1.n_elec = a2.n_elec[x_index, :].copy()
    a1.v = a2.vz[x_index, :].copy()
    a1.vturb = a2.vturb[x_index, :].copy()
    a1.HLTE = False
    a1.nH = np.zeros([a2.Nz, 6])
    a1.nH[:, :a2.NHydr] = a2.nH[x_index, :, :]
    a1.write()
    return a1


def split3datmos(atmos_in, row=None, column=None, atmos_out=None, magnetic=False, Bfile=None):
    """A 2-D atmosphere (XDR, periodic in the new x direction) from one row (fixed y index: x stays x) or one
    column (fixed x index: y becomes the 2-D x, vy its vx) of a 3-D atmosphere. Exactly one of row and column (0-based)
    must be given. With magnetic=True the field file of the 3-D atmosphere (Bfile, default <atmos_in stem>.B) is cut
    the same way. Output names: atmos_out, default <stem>_yNNN.atmos (row) or <stem>_xNNN.atmos (column), and
    the field file <name stem>.B. Returns the 2-D input_atmos. Replaces split3datmos.pro (whose column branch
    had a typo, ad3, and wrote the field file under an undefined row; the 2-D boundary is [periodic, 3-D boundary]
    as there)."""
    if (row is None) == (column is None):
        raise ValueError("split3datmos: give either row or column")
    base = _stem(atmos_in)
    if magnetic and Bfile is None:
        Bfile = base + ".B"
    a3 = input_atmos("THREE_D_PLANE", atmos_in, Bfile=Bfile if magnetic else None)

    a2 = _new("TWO_D_PLANE", "")
    a2.NHydr = a3.NHydr
    a2.Nz = a3.Nz
    a2.z = a3.z.copy()
    a2.boundary = np.concatenate([[PERIODIC], a3.boundary]).astype(int)
    if row is not None:
        if not 0 <= row < a3.Ny:
            raise ValueError("split3datmos: row must be between 0 and {0:d}".format(a3.Ny - 1))
        cut = (slice(None), row, slice(None))
        a2.Nx = a3.Nx
        a2.dx = np.full(a3.Nx, a3.dx)
        vx = a3.vx
        tag = "_y{0:03d}".format(row)
    else:
        if not 0 <= column < a3.Nx:
            raise ValueError("split3datmos: column must be between 0 and {0:d}".format(a3.Nx - 1))
        cut = (column, slice(None), slice(None))
        a2.Nx = a3.Ny
        a2.dx = np.full(a3.Ny, a3.dy)
        vx = a3.vy
        tag = "_x{0:03d}".format(column)
    a2.T = a3.T[cut].copy()
    a2.n_elec = a3.n_elec[cut].copy()
    a2.vturb = a3.vturb[cut].copy()
    a2.vx = vx[cut].copy()
    a2.vz = a3.vz[cut].copy()
    a2.nH = a3.nH[cut].copy()

    if atmos_out is None:
        atmos_out = base + tag + ".atmos"
    a2.atmosfile = atmos_out
    if magnetic:
        a2.B, a2.gamma, a2.chi = (f[cut].copy() for f in (a3.B, a3.gamma, a3.chi))
        a2.write(Bfile=_stem(atmos_out) + ".B")
    else:
        a2.write()
    return a2


def resample3datmos(atmos_in, stride, atmos_out=None, magnetic=False, Bfile=None):
    """The 3-D atmosphere with every stride-th column in x and y (indices 0, stride, 2 stride, ...; dx and dy times
    stride), written to atmos_out (default <stem>_strideNN.atmos), with the field file if magnetic=True (Bfile
    default <atmos_in stem>.B, output <name stem>.B). Nx and Ny are the number of columns kept (the IDL wrote
    Nx/stride, which is the same when stride divides Nx and Ny and a header that does not fit the data when it does
    not). Returns the new input_atmos. Replaces resample3datmos.pro.

    Warning: the 3-D atmosphere is periodic in x and y, and a stride that does not divide Nx (Ny) makes the periodic
    domain ceil(Nx/stride) * stride * dx long, not Nx * dx (the last column is followed by the first one after a
    full stride, not after the original spacing); a warning is issued."""
    stride = int(stride)
    if stride < 1:
        raise ValueError("resample3datmos: stride must be at least 1")
    base = _stem(atmos_in)
    if magnetic and Bfile is None:
        Bfile = base + ".B"
    a3 = input_atmos("THREE_D_PLANE", atmos_in, Bfile=Bfile if magnetic else None)
    if atmos_out is None:
        atmos_out = "{0}_stride{1:02d}.atmos".format(base, stride)

    if a3.Nx % stride or a3.Ny % stride:
        warnings.warn("resample3datmos: stride {0:d} does not divide Nx = {1:d} and Ny = {2:d}: the periodic domain becomes "
                      "{3:d} x {4:d} columns of {5:g} x {6:g} km, longer than the original".format(
                          stride, a3.Nx, a3.Ny, -(-a3.Nx // stride), -(-a3.Ny // stride), a3.dx * stride, a3.dy * stride))
    cut = (slice(None, None, stride), slice(None, None, stride), slice(None))
    r = _new("THREE_D_PLANE", atmos_out)
    r.NHydr = a3.NHydr
    r.Nz = a3.Nz
    r.boundary = a3.boundary.copy()
    r.dx = a3.dx * stride
    r.dy = a3.dy * stride
    r.z = a3.z.copy()
    for name in ("T", "n_elec", "vturb", "vx", "vy", "vz", "nH"):
        setattr(r, name, getattr(a3, name)[cut].copy())
    r.Nx, r.Ny = r.T.shape[:2]
    if magnetic:
        r.B, r.gamma, r.chi = (f[cut].copy() for f in (a3.B, a3.gamma, a3.chi))
        r.write(Bfile=_stem(atmos_out) + ".B")
    else:
        r.write()
    return r


# --- 1-D to 2-D and 3-D --------------------------------------------------------------------------------------------

def _height(a1):
    """The height scale in km of a 1-D atmosphere: its own (geometric scale) or integrated from the column mass
    with the hydrostatic relation (mass scale), zero at the last depth point, as replic_atmos*.pro."""
    if a1.scale == "GEOMETRIC_SCALE":
        return np.array(a1.height, dtype=float)
    if a1.scale != "MASS_SCALE":
        raise ValueError("a height scale needs a mass or a geometric scale in the 1-D atmosphere, not " + a1.scale)
    rho = WGHT_PER_H * AMU * a1.nH.sum(axis=1)
    h = np.zeros(a1.Ndep)
    dm = np.diff(a1.cmass)
    h[1:] = -np.cumsum(2.0 * dm / (rho[:-1] + rho[1:]))
    return (h - h[-1]) / KM_TO_M


def _depth_profile(value, Ndep, default, name):
    if value is None:
        return np.full(Ndep, default, dtype=float)
    value = np.asarray(value, dtype=float)
    if value.shape != (Ndep,):
        raise ValueError("{0} must have one value per depth point of the 1-D atmosphere ({1:d})".format(name, Ndep))
    return value


def replic_atmos(atmos_in, atmos_out, Nx=3, dx=100.0, vx=None, Nz1=0):
    """A 2-D atmosphere (XDR) of Nx identical columns from the 1-D atmosphere atmos_in (text), written to
    atmos_out; returns the input_atmos. dx: a scalar or Nx spacings [km] (default 100); vx: horizontal velocity
    per depth [km/s], default 0; Nz1: skip the first Nz1 depth points. The height scale in km is the geometric
    one of the 1-D file or is integrated from the column mass (mass scale; not for a tau500 scale). Boundaries:
    periodic in x, zero radiation at the top, thermalized at the bottom. Replaces replic_atmos.pro, which called
    a read_atmos that is not part of idl/ and so did not run; this is a port from its intent."""
    a1 = input_atmos("ONE_D_PLANE", atmos_in)
    z = _height(a1)[Nz1:]
    Nz = a1.Ndep - Nz1
    dx = np.broadcast_to(np.asarray(dx, dtype=float), (Nx,)).copy()
    vx = _depth_profile(vx, a1.Ndep, 0.0, "vx")[Nz1:]

    a2 = _new("TWO_D_PLANE", atmos_out)
    a2.Nx, a2.Nz, a2.NHydr = Nx, Nz, a1.NHydr
    a2.boundary = np.array([PERIODIC, ZERO, THERMALIZED])
    a2.dx = dx
    a2.z = z

    def rep(f):
        return np.repeat(np.asarray(f, dtype=float)[Nz1:][None, :], Nx, axis=0)

    a2.T, a2.n_elec, a2.vturb, a2.vz = rep(a1.T), rep(a1.n_elec), rep(a1.vturb), rep(a1.v)
    a2.vx = np.repeat(vx[None, :], Nx, axis=0)
    a2.nH = np.repeat(a1.nH[Nz1:][None, :, :], Nx, axis=0).astype(float)
    a2.write()
    return a2


def replic_atmos_3d(atmos_in, atmos_out, Nx=4, Ny=4, dx=100.0, dy=100.0, vx=None, vy=None, Nz1=0):
    """A 3-D atmosphere (XDR) of Nx by Ny identical columns from the 1-D atmosphere atmos_in, written to
    atmos_out; returns the input_atmos. As replic_atmos (heights, vx, vy [km/s] per depth, Nz1), with scalar dx and
    dy [km] and the boundaries [zero radiation, thermalized] in z. Replaces replic_atmos_3d.pro, which wrote SI units
    where the files hold km and km/s: for a mass-scale input the heights came out in m, for a geometric input they
    stayed in km, and the velocities and vturb were in m/s."""
    a1 = input_atmos("ONE_D_PLANE", atmos_in)
    z = _height(a1)[Nz1:]
    Nz = a1.Ndep - Nz1
    vx = _depth_profile(vx, a1.Ndep, 0.0, "vx")[Nz1:]
    vy = _depth_profile(vy, a1.Ndep, 0.0, "vy")[Nz1:]

    a3 = _new("THREE_D_PLANE", atmos_out)
    a3.Nx, a3.Ny, a3.Nz, a3.NHydr = Nx, Ny, Nz, a1.NHydr
    a3.boundary = np.array([ZERO, THERMALIZED])
    a3.dx, a3.dy = float(dx), float(dy)
    a3.z = z

    def rep(f):
        return np.broadcast_to(np.asarray(f, dtype=float)[Nz1:], (Nx, Ny, Nz)).copy()

    a3.T, a3.n_elec, a3.vturb, a3.vz = rep(a1.T), rep(a1.n_elec), rep(a1.vturb), rep(a1.v)
    a3.vx, a3.vy = (np.broadcast_to(v, (Nx, Ny, Nz)).copy() for v in (vx, vy))
    a3.nH = np.broadcast_to(a1.nH[Nz1:], (Nx, Ny, Nz, a1.NHydr)).astype(float).copy()
    a3.write()
    return a3


# --- the Nordlund (Aake) granulation cube to 2-D and 3-D atmospheres -----------------------------------------------

class aake_cube:
    """The granulation cube of readaake: nx, ny, nz, the coordinates x, y [km] and h (heights [km], nz of
    them), and the float32 arrays [nx, ny, nz] te [K], rho [g cm^-3], nne [cm^-3], abso, ux, uy, uz [km/s]
    (the cube's z velocity is positive downward)."""
    names = ("te", "rho", "nne", "abso", "ux", "uy", "uz")


def readaake(filename):
    """Read the XDR file of the Nordlund granulation cube: three int32 nx, ny, nz; float32 x[nx], y[ny], h[nz];
    then the float32 arrays te, rho, nne, abso, ux, uy, uz, each nx*ny*nz with x running fastest (the IDL
    layout); all big-endian. Bytes after the last array are ignored with a warning (IDL's readu ignored them
    without a word; a file that is too short raises ValueError). Returns an aake_cube. Replaces readaake.pro (an @include of the two make routines;
    it read ~/src/rh/Atmos/aake.xdr, which is not in the repository)."""
    with open(filename, "rb") as f:
        raw = f.read()
    nx, ny, nz = (int(i) for i in np.frombuffer(raw, ">i4", 3))
    c = aake_cube()
    c.nx, c.ny, c.nz = nx, ny, nz
    pos = 12
    for name, n in (("x", nx), ("y", ny), ("h", nz)):
        setattr(c, name, np.frombuffer(raw, ">f4", n, pos).astype(np.float32))
        pos += 4 * n
    for name in aake_cube.names:
        n = nx * ny * nz
        setattr(c, name, np.frombuffer(raw, ">f4", n, pos).astype(np.float32).reshape([nx, ny, nz], order="F"))
        pos += 4 * n
    if pos > len(raw):
        raise ValueError("{0}: {1:d} bytes, expected {2:d} for a cube of {3:d} x {4:d} x {5:d}".format(
            filename, len(raw), pos, nx, ny, nz))
    if pos < len(raw):
        warnings.warn("{0}: {1:d} bytes after the end of a cube of {2:d} x {3:d} x {4:d} are ignored".format(
            filename, len(raw) - pos, nx, ny, nz))
    return c


def interpol(v, x, xout):
    """Linear interpolation of v(x) at xout, as the IDL INTERPOL: x increasing or decreasing, linear
    extrapolation beyond the ends (numpy.interp holds the end values)."""
    x = np.asarray(x, dtype=float)
    v = np.asarray(v, dtype=float)
    xout = np.asarray(xout, dtype=float)
    if x[0] > x[-1]:
        x, v = x[::-1], v[::-1]
    i = np.clip(np.searchsorted(x, xout) - 1, 0, len(x) - 2)
    return v[i] + (v[i + 1] - v[i]) * (xout - x[i]) / (x[i + 1] - x[i])


def _micro_profile(micro, h, z):
    """vturb on the grid z: zero (None), a constant (scalar), the values on z (len(z) values; taken first when
    len(h) == len(z)) or on the cube heights h (len(h) values, interpolated)."""
    if micro is None:
        return np.zeros(len(z))
    micro = np.atleast_1d(np.asarray(micro, dtype=float))
    if micro.size == 1:
        return np.full(len(z), micro[0])
    if micro.size == len(z):
        return micro
    if micro.size == len(h):
        return interpol(micro, h, z)
    raise ValueError("micro must be a scalar or have {0:d} (final grid) or {1:d} (cube grid) values".format(len(z), len(h)))


def _cube(cube):
    return readaake(cube) if isinstance(cube, str) else cube


def _on_grid(cube, fields, hgrid):
    """The fields (nx, ny, nz arrays or (n, nz) cuts of them) on the heights hgrid: linear for the velocities and
    T, in the logarithm for the densities, as the IDL routines. Returns (z, dict of arrays)."""
    h = np.asarray(cube.h, dtype=float)
    if hgrid is None:
        return h, {k: np.asarray(v, dtype=float) for k, v in fields.items()}
    z = np.asarray(hgrid, dtype=float)
    out = {}
    for k, v in fields.items():
        v = np.asarray(v, dtype=float)
        if k in ("nne", "rho"):
            out[k] = np.exp(_interp_last(np.log(v), h, z))
        else:
            out[k] = _interp_last(v, h, z)
    return z, out


def _interp_last(v, h, z):
    """interpol along the last axis of v (heights h) to the heights z."""
    flat = v.reshape(-1, v.shape[-1])
    out = np.empty((flat.shape[0], len(z)))
    for i in range(flat.shape[0]):
        out[i] = interpol(flat[i], h, z)
    return out.reshape(v.shape[:-1] + (len(z),))


def make2datmos(cube, atmos_out, xcut=None, ycut=None, hgrid=None, micro=None):
    """A 2-D atmosphere (XDR, periodic, zero radiation at the top, thermalized at the bottom) from a vertical cut
    of the granulation cube: all y at x index xcut, or all x at y index ycut (exactly one; 0 is a valid index).
    cube: an aake_cube or the name of the XDR file. hgrid: new heights [km] (interpolation linear in T and the
    velocities, in the logarithm of n_e and rho; linear extrapolation outside the cube); micro: the microturbulent
    velocity [km/s] (a scalar, the values on the final grid or on the cube heights; default 0). The z velocity
    changes sign (positive = upflow). Hydrogen is in LTE (NHydr = 1): nH = rho / (1.433896 * 1.008 * amu) [m^-3].
    dx = x[i+1] - x[i] with the last one equal to the first (periodic). Returns the input_atmos.
    Replaces make2datmos.pro, which took a cut at index 0 for no cut, and wrote dx and Nx of the x axis also
    for a cut along x (the same for a square cube)."""
    if (xcut is None) == (ycut is None):
        raise ValueError("make2datmos: give either xcut or ycut")
    c = _cube(cube)
    if xcut is not None:
        cut = (xcut, slice(None), slice(None))
        xp, vh = np.asarray(c.y, dtype=float), c.uy
    else:
        cut = (slice(None), ycut, slice(None))
        xp, vh = np.asarray(c.x, dtype=float), c.ux
    z, f = _on_grid(c, {"te": c.te[cut], "nne": c.nne[cut], "rho": c.rho[cut], "velx": vh[cut], "velz": -c.uz[cut]}, hgrid)
    nx = len(xp)
    dx = np.roll(xp, -1) - xp
    dx[-1] = dx[0]

    a2 = _new("TWO_D_PLANE", atmos_out)
    a2.Nx, a2.Nz, a2.NHydr = nx, len(z), 1
    a2.boundary = np.array([PERIODIC, ZERO, THERMALIZED])
    a2.dx = dx
    a2.z = z
    a2.T = f["te"]
    a2.n_elec = f["nne"] / CM_TO_M**3
    a2.vturb = np.repeat(_micro_profile(micro, c.h, z)[None, :], nx, axis=0)
    a2.vx = f["velx"]
    a2.vz = f["velz"]
    a2.nH = (f["rho"] / (XMY * WH * AMU_CGS) / CM_TO_M**3)[:, :, None]
    a2.write()
    return a2


def make3datmos(cube, atmos_out, hgrid=None, micro=None):
    """A 3-D atmosphere (XDR; zero radiation at the top, thermalized at the bottom) from the whole granulation
    cube: as make2datmos for hgrid, micro, the sign of the z velocity and the LTE hydrogen (NHydr = 1);
    dx = x[1] - x[0], dy = y[1] - y[0]. Returns the input_atmos. Replaces make3datmos.pro."""
    c = _cube(cube)
    z, f = _on_grid(c, {"te": c.te, "nne": c.nne, "rho": c.rho, "ux": c.ux, "uy": c.uy, "uz": -c.uz}, hgrid)

    a3 = _new("THREE_D_PLANE", atmos_out)
    a3.Nx, a3.Ny, a3.Nz, a3.NHydr = c.nx, c.ny, len(z), 1
    a3.boundary = np.array([ZERO, THERMALIZED])
    a3.dx = float(c.x[1] - c.x[0])
    a3.dy = float(c.y[1] - c.y[0])
    a3.z = z
    a3.T = f["te"]
    a3.n_elec = f["nne"] / CM_TO_M**3
    a3.vturb = np.broadcast_to(_micro_profile(micro, c.h, z), (c.nx, c.ny, len(z))).copy()
    a3.vx, a3.vy, a3.vz = f["ux"], f["uy"], f["uz"]
    a3.nH = (f["rho"] / (XMY * WH * AMU_CGS) / CM_TO_M**3)[:, :, :, None]
    a3.write()
    return a3


# --- rotational broadening -----------------------------------------------------------------------------------------

def _cubic_convolution(f, t, g=-1.0):
    """f (equidistant samples) at the fractional indices t, by cubic convolution with the parameter g (IDL
    INTERPOLATE, CUBIC=-1; Keys 1981); indices outside [0, N-1] are clamped, and the samples beyond the ends are
    the end values."""
    n = len(f)
    t = np.clip(t, 0, n - 1)
    i0 = np.floor(t).astype(int)
    i0 = np.minimum(i0, n - 2) if n > 1 else i0
    d = t - i0
    fp = np.concatenate([[f[0]], f, [f[-1]]])      # fp[j + 1] = f[j], clamped
    out = np.zeros_like(t, dtype=float)
    for k in (-1, 0, 1, 2):
        s = np.abs(d - k)
        w = np.where(s <= 1.0, (g + 2.0) * s**3 - (g + 3.0) * s**2 + 1.0,
                     g * s**3 - 5.0 * g * s**2 + 8.0 * g * s - 4.0 * g)
        out += w * fp[np.clip(i0 + k, 0, n - 1) + 1]
    return out


def rotbroad(wave, intensity, xmu, v_rot, Nphi=21):
    """The line profile intensity(wave) at mu = xmu (cos theta) broadened by rotation with the equatorial
    projected velocity v_rot [km/s]: the average over the azimuth phi in [0, pi] (Nphi points, trapezoid rule) of the
    profile shifted by v_rot cos(phi) sqrt(1 - mu^2) (Doppler), interpolated by cubic convolution (as IDL INTERPOLATE
    with /CUBIC) at the shifted wavelengths, which are clamped to the range of wave (increasing or decreasing, as
    IDL TABINV took it; a decreasing grid is processed reversed and the result reversed back). For mu >= 1
    a copy of the intensity is returned. Replaces rotbroad.pro."""
    wave = np.asarray(wave, dtype=float)
    intensity = np.asarray(intensity, dtype=float)
    if xmu >= 1.0:
        return intensity.copy()
    if wave[0] > wave[-1]:
        return rotbroad(wave[::-1], intensity[::-1], xmu, v_rot, Nphi)[::-1].copy()
    phi = np.pi * np.arange(Nphi) / (Nphi - 1)
    w = np.full(Nphi, 1.0 / (Nphi - 1))
    w[0] *= 0.5
    w[-1] *= 0.5
    index = np.arange(len(wave), dtype=float)
    out = np.zeros(len(wave))
    for p, wp in zip(phi, w):
        vphi = v_rot * np.cos(p) * np.sqrt(1.0 - xmu**2)
        eff = np.interp(wave * (1.0 + vphi * KM_TO_M / CLIGHT), wave, index)   # IDL TABINV
        out += wp * _cubic_convolution(intensity, eff)
    return out


def rotflux(wave, spectrum, xmu, wmu, v_rot, Nphi=21):
    """The rotationally broadened flux 2 pi sum_n w_n mu_n rotbroad(spectrum[:, n], mu_n); spectrum has shape
    [len(wave), len(xmu)]. Replaces rotflux in rotbroad.pro."""
    flux = np.zeros(len(wave))
    for n in range(len(xmu)):
        flux += rotbroad(wave, spectrum[:, n], xmu[n], v_rot, Nphi) * xmu[n] * wmu[n]
    return flux * 2.0 * np.pi


# --- Maxwellian average of collision cross sections ----------------------------------------------------------------

def natural_spline(x, y, xnew, extrapolate="linear"):
    """The natural cubic spline (second derivative zero at both ends) through (x, y), x increasing, at xnew.
    Beyond the ends: extrapolate="linear" continues with the slope of the end, "constant" holds the end values
    (as splineEval in the RH C code, upstream spline.c)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    xnew = np.asarray(xnew, dtype=float)
    n = len(x)
    h = np.diff(x)
    m = np.zeros(n)
    if n > 2:
        # tridiagonal system for the second derivatives m[1:-1]
        a = h[:-1]
        b = 2.0 * (h[:-1] + h[1:])
        c = h[1:]
        r = 6.0 * (np.diff(y)[1:] / h[1:] - np.diff(y)[:-1] / h[:-1])
        for i in range(1, n - 2):                 # forward elimination (Thomas)
            w = a[i] / b[i - 1]
            b[i] -= w * c[i - 1]
            r[i] -= w * r[i - 1]
        s = np.zeros(n - 2)
        s[-1] = r[-1] / b[-1]
        for i in range(n - 4, -1, -1):
            s[i] = (r[i] - c[i] * s[i + 1]) / b[i]
        m[1:-1] = s
    i = np.clip(np.searchsorted(x, xnew) - 1, 0, n - 2)
    t = x[i + 1] - xnew
    u = xnew - x[i]
    hi = h[i]
    val = (m[i] * t**3 + m[i + 1] * u**3) / (6.0 * hi) + (y[i] / hi - m[i] * hi / 6.0) * t + (y[i + 1] / hi - m[i + 1] * hi / 6.0) * u
    lo = xnew < x[0]
    up = xnew > x[-1]
    if extrapolate == "constant":
        return np.where(lo, y[0], np.where(up, y[-1], val))
    if extrapolate != "linear":
        raise ValueError("extrapolate must be 'linear' or 'constant', not %r" % (extrapolate,))
    if np.any(lo):
        slope = (y[1] - y[0]) / h[0] - h[0] * (2.0 * m[0] + m[1]) / 6.0
        val = np.where(lo, y[0] + slope * (xnew - x[0]), val)
    if np.any(up):
        slope = (y[-1] - y[-2]) / h[-1] + h[-1] * (m[-2] + 2.0 * m[-1]) / 6.0
        val = np.where(up, y[-1] + slope * (xnew - x[-1]), val)
    return val


def _int_tabulated(x, f):
    """The integral of f(x) (x increasing, distinct) as the IDL INT_TABULATED: the natural cubic spline through the
    points on a uniform grid of 4 m + 1 points (m the smallest number of segments that makes the number of
    intervals a multiple of 4), then the five-point Newton-Cotes (Boole) rule."""
    nseg = len(x) - 1
    while nseg % 4:
        nseg += 1
    h = (x[-1] - x[0]) / nseg
    z = natural_spline(x, f, x[0] + h * np.arange(nseg + 1))
    i = (np.arange(nseg // 4) + 1) * 4
    return float(np.sum(2.0 * h * (7.0 * (z[i - 4] + z[i]) + 32.0 * (z[i - 3] + z[i - 1]) + 12.0 * z[i - 2]) / 45.0))


def maxwell_avg(gi, T, E0, Elin, E, Q, verbose=False):
    """The Maxwellian average (the collision strength integrated over a Maxwell distribution at temperature T [K]) of
    the cross sections Q(E) (in pi a_0^2, E in Rydberg, increasing, the threshold energy E0), times gi kT / Ryd:
    the part of the table up to the energy Elin (u = E / kT <= ulin) by the integral of u Q exp(u0 - u) as
    INT_TABULATED does it (spline resampling and Boole's rule), the rest, from the last point of that part, by
    8-point Gauss-Laguerre quadrature (numpy's nodes) on a natural cubic spline of Q in u (end values held beyond the
    table). Returns
    the value (verbose=True prints the two parts, Ohm_lin and Ohm_Lag; the IDL always did). Replaces maxwell_avg.pro.

    WARNING, the spline is a reconstruction. maxwell_avg.pro calls `huspline`, which was not available (it is not in
    idl/ and the copy that was run is lost). Its call there, `huspline, x, y, xx, yy`, has the form of the RH C
    routines splineCoef(N, x, y) + splineEval(N, xx, yy) by the same author (upstream spline.c): a natural cubic spline
    (second derivative zero at both ends) that holds the end values beyond the table. That is what is used here; it is
    still an assumption [unverified] (testspline.pro calls a function form, huspline(x, y, YP0=, YPN=), returning
    second derivatives). The result depends on the interpolant when the table is coarse: for a 12-point table of Q ~ 1/E up to
    4 Ryd, linear / not-a-knot / PCHIP interpolation instead of the natural spline move the result by +1.4% / -2.1% /
    -1.1% at 6000 K, and by up to +25% at 20000 K with Elin = 1; for dense tables the differences are <= 0.3%.
    Use a table that resolves Q(E) well, or check against the result with another interpolant.

    WARNING, the linear part: the integral up to Elin is reliable only when the table spacing is fine compared with
    kT. If Elin is above the whole table the "linear part" is the whole table, resampled, and the result can be
    nonsense (as in the IDL).

    Other differences from maxwell_avg.pro: it needed the COMMON block `constant` (here: the values of constant.h);
    it started the Gauss-Laguerre integral at u[count], so that the interval from the last linear point to it was
    left out (here u[count - 1]: no gap; for constant Q the result is exactly gi kT / Ryd Q (u0 + 1)); and it stopped
    with "X array contains duplicate points" when E0 equals E[0] (the table starts at the threshold; here the first
    interval has zero width and adds nothing)."""
    E = np.asarray(E, dtype=float)
    Q = np.asarray(Q, dtype=float)
    kT = KBOLTZMANN * T
    ulin = Elin * E_RYDBERG / kT
    u = E * E_RYDBERG / kT
    u0 = E0 * E_RYDBERG / kT

    lin = u <= ulin
    count = int(lin.sum())
    if count > 1:
        funct = u[lin] * Q[lin] * np.exp(u0 - u[lin])
        xs = np.concatenate([[u0], u[lin]])
        ys = np.concatenate([[u0 * Q[0]], funct])
        if xs[1] == xs[0]:                  # the table starts at the threshold: one point, not two
            xs, ys = xs[1:], ys[1:]
        ohm_lin = _int_tabulated(xs, ys)
        uc = u[count - 1]
    else:
        uc = u0
        ohm_lin = 0.0

    nodes, weights = np.polynomial.laguerre.laggauss(8)
    q_lag = natural_spline(u, Q, uc + nodes, extrapolate="constant")
    ohm_lag = np.exp(u0 - uc) * np.sum((uc + nodes) * q_lag * weights)
    if verbose:
        print("Ohm_lin = {0}, Ohm_Lag = {1}".format(ohm_lin, ohm_lag))
    return gi * kT / E_RYDBERG * (ohm_lin + ohm_lag)
