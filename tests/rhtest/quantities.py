"""The quantities of a run directory, by the name and shape of the schema
(docs/OUTPUT.md, rhtest.schema), whatever the format they were written in.

read_run(dirpath) -> {key: Quantity}: the key is the HDF5 path of the schema
(`result/spectrum/I`, `state/atoms/CA/n`; an attribute is `group@name`), a
Quantity has an ndarray in the schema's dimension order, its dimension names,
units and long name, and the file it came from. Today (Q-97) it reads the XDR
files of a keyword run; the HDF5 files of a TOML run come with the writers
(read_h5_run).

Needs numpy (the other modules of rhtest do not): rhtest.compare and
run_tests.py import this module only for a comparison by value."""
import os
import re
import struct
import sys
from dataclasses import dataclass

import numpy as np

from . import schema
from .output import xdr_counted_string


@dataclass
class Quantity:
    data: np.ndarray
    dims: tuple
    units: str = ""
    long_name: str = ""
    source: str = ""        # the file of the run directory it was read from

    @property
    def shape(self):
        return self.data.shape


STOKES_MODES = ["no_stokes", "field_free", "full_stokes"]
START_J = {-1: "unknown", 0: "lte_populations", 1: "zero_radiation", 2: "old_populations",
           3: "new_j", 4: "old_j"}
TOPOLOGY_GEOMETRY = {0: "1d", 1: "2d", 3: "3d"}      # enum Topology of rh.h


class _Reader:
    """Sequential reader of a big-endian XDR file."""

    def __init__(self, raw, name=""):
        self.b, self.off, self.name = raw, 0, name

    def need(self, n):
        if self.off + n > len(self.b):
            raise ValueError("%s: file too short (need %d bytes at offset %d, size %d)" % (
                self.name, n, self.off, len(self.b)))

    def ints(self, n):
        self.need(4 * n)
        a = np.frombuffer(self.b, dtype=">i4", count=n, offset=self.off).astype(np.int32)
        self.off += 4 * n
        return a

    def int(self):
        return int(self.ints(1)[0])

    def doubles(self, n):
        self.need(8 * n)
        a = np.frombuffer(self.b, dtype=">f8", count=n, offset=self.off).astype(np.float64)
        self.off += 8 * n
        return a

    def double(self):
        return float(self.doubles(1)[0])

    def string(self):
        self.need(4)
        s, self.off = xdr_counted_string(self.b, self.off)
        return s

    def records(self, dtype, n):
        dt = np.dtype(dtype)
        self.need(dt.itemsize * n)
        a = np.frombuffer(self.b, dtype=dt, count=n, offset=self.off)
        self.off += dt.itemsize * n
        return a

    def done(self):
        if self.off != len(self.b):
            raise ValueError("%s: %d bytes left after the last field (read %d of %d)" % (
                self.name, len(self.b) - self.off, self.off, len(self.b)))


def _read(path):
    with open(path, "rb") as f:
        return f.read()


class _Run:
    """What is read so far from one run directory: the quantities, the sizes
    of the dimensions (checked for consistency across files), the facts that
    shape the files that follow (geometry, endianness, air wavelengths)."""

    def __init__(self, d, names):
        self.d = d
        self.names = set(names)     # the files of the directory that may be read (regular, not excluded)
        self.q = {}
        self.used = set()
        self.sizes = {}
        self.kind = None            # '1d', '2d', '3d'
        self.nrays = None
        self.space = None           # shape of one <space> array
        self.cols = None            # shape of <columns>
        self.nspect = None
        self.air = None
        self.big_endian = None

    def has(self, name):
        return name in self.names

    def read(self, name):
        self.used.add(name)
        return _read(os.path.join(self.d, name))

    @property
    def nspace(self):
        return int(np.prod(self.space))

    def add(self, key, data, source, dims=None):
        """Add a quantity: the dimension names are the schema's for the key (or dims, for
        a row whose trailing dimensions are optional); a size that two quantities give
        differently is an error. Empty arrays are not written (schema 1)."""
        row, ident = schema.lookup(key)
        if row is None:
            raise ValueError("%s: key %s is not in the schema (rhtest/schema.py)" % (source, key))
        data = np.asarray(data)
        if data.size == 0:
            return
        if dims is None:
            dims = schema.expand_dims(row[1], self.kind, ident)
        if len(dims) != data.ndim:
            raise ValueError("%s: %s has %d dimensions, the schema says %s" % (
                source, key, data.ndim, ", ".join(dims) or "none"))
        for n, size in zip(dims, data.shape):
            if self.sizes.setdefault(n, size) != size:
                raise ValueError("%s: dimension %s of %s is %d, %d elsewhere" % (
                    source, n, key, size, self.sizes[n]))
        self.q[key] = Quantity(data, tuple(dims), row[3], row[4], source)

    def shaped(self, flat, lead=()):
        """flat (leading dimensions lead, then Nspace) as lead + the shape of <space>."""
        return np.asarray(flat).reshape(tuple(lead) + tuple(self.space))


# --- geometry.out ------------------------------------------------------------

def _geometry(run):
    name = "geometry.out"
    raw = run.read(name)
    r = _Reader(raw, name)
    topo = r.int()
    if topo not in TOPOLOGY_GEOMETRY:
        raise ValueError("%s: topology %d (expected 0, 1 or 3)" % (name, topo))
    run.kind = TOPOLOGY_GEOMETRY[topo]
    run.add("xdr/geometry@topology", np.int32(topo), name)
    nrays = r.int()
    run.nrays = nrays
    if run.kind == "1d":
        ndep = r.int()
        run.space, run.cols = (ndep,), ()
        run.add("result/rays/mu_z", r.doubles(nrays), name)
        run.add("result/rays/wmu", r.doubles(nrays), name)
        run.add("result/depth", r.doubles(ndep), name)
        for k in ("cmass", "tau_ref"):
            run.add("result/atmosphere/" + k, r.doubles(ndep), name)
        run.add("result/atmosphere/v_z", r.doubles(ndep), name)
    elif run.kind == "2d":
        nx, nz = r.int(), r.int()
        run.add("xdr/geometry@angle_set", np.int32(r.int()), name)
        run.space, run.cols = (nz, nx), (nx,)
        for k in ("mu_x", "mu_y", "wmu"):
            run.add("result/rays/" + k, r.doubles(nrays), name)
        run.add("result/x", r.doubles(nx), name)
        run.add("result/z", r.doubles(nz), name)
        for k in ("v_x", "v_z"):
            run.add("result/atmosphere/" + k, run.shaped(r.doubles(nx * nz)), name)
    else:
        nx, ny, nz = r.int(), r.int(), r.int()
        run.add("xdr/geometry@angle_set", np.int32(r.int()), name)
        run.space, run.cols = (nz, ny, nx), (ny, nx)
        for k in ("mu_x", "mu_y", "wmu"):
            run.add("result/rays/" + k, r.doubles(nrays), name)
        run.add("result/atmosphere@dx", np.float64(r.double()), name)
        run.add("result/atmosphere@dy", np.float64(r.double()), name)
        run.add("result/z", r.doubles(nz), name)
        for k in ("v_x", "v_y", "v_z"):
            run.add("result/atmosphere/" + k, run.shaped(r.doubles(nx * ny * nz)), name)
    r.done()


# --- the files of the geometry ------------------------------------------------

def _input(run):
    name = "input.out"
    r = _Reader(run.read(name), name)
    mo, prd, xrd, start_j, stokes = r.int(), r.int(), r.int(), r.int(), r.int()
    metallicity, bpol, big = r.double(), r.int(), r.int()
    r.done()
    run.big_endian = bool(big)
    run.add("xdr/input@big_endian", np.int8(big), name)
    if not 0 <= stokes < len(STOKES_MODES):
        raise ValueError("%s: StokesMode %d" % (name, stokes))
    if start_j not in START_J:
        raise ValueError("%s: startJ %d" % (name, start_j))
    run.add("result/run@stokes_mode", np.array(STOKES_MODES[stokes]), name)
    run.add("result/run@prd_angle_dependence", np.int8(prd), name)
    run.add("result/run@xrd", np.int8(xrd), name)
    run.add("result/run@start_j", np.array(START_J[start_j]), name)
    run.add("result/run@metallicity", np.float64(metallicity), name)
    run.add("result/run@magneto_optical", np.int8(mo), name)
    run.add("result/run@background_polarization", np.int8(bpol), name)


def _atmos(run):
    name = "atmos.out"
    r = _Reader(run.read(name), name)
    nlev, nelem, moving = r.int(), r.int(), r.int()
    run.add("result/atmosphere@moving", np.int8(moving), name)
    n = run.nspace
    for k in ("T", "ne", "vturb"):
        run.add("result/atmosphere/" + k, run.shaped(r.doubles(n)), name)
    run.add("state/atmosphere/ne", run.q["result/atmosphere/ne"].data, name)
    run.add("result/atmosphere/hydrogen_populations", run.shaped(r.doubles(nlev * n), (nlev,)), name)
    run.add("result/atmosphere@id", np.array(r.string()), name)
    ids, w, ab = [], [], []
    for _ in range(nelem):
        ids.append(r.string())
        w.append(r.double())
        ab.append(r.double())
    run.add("result/atmosphere/element_id", np.array(ids), name)
    run.add("result/atmosphere/weight", np.array(w), name)
    run.add("result/atmosphere/abundance", np.array(ab), name)
    if r.off < len(r.b):
        stokes = r.int()
        run.add("xdr/atmos@stokes", np.int8(stokes), name)
        if stokes:
            for k in ("B", "gamma_B", "chi_B"):
                run.add("result/atmosphere/" + k, run.shaped(r.doubles(n)), name)
    r.done()


def _spectrum(run):
    name = "spectrum.out"
    r = _Reader(run.read(name), name)
    ns = r.int()
    run.nspect = ns
    lam = r.doubles(ns)
    n_i = ns * run.nrays * int(np.prod(run.cols))
    shape = (ns, run.nrays) + tuple(run.cols)
    I = r.doubles(n_i).reshape(shape)
    flag, limit = r.int(), r.double()               # vacuum_to_air, VACUUM_TO_AIR_LIMIT
    if flag not in (0, 1) or limit != 200.0:
        raise ValueError("%s: the record after I (vacuum_to_air %d, limit %g) is not the expected "
                         "one: Nspect or the geometry do not fit the file" % (name, flag, limit))
    run.air = bool(flag)
    run.add("xdr/spectrum@vacuum_to_air", np.int8(flag), name)
    run.add("xdr/spectrum@vacuum_to_air_limit", np.float64(limit), name)
    run.add("result/lambda_air" if flag else "result/lambda", lam, name)
    run.add("result/spectrum/I", I, name)
    if r.off < len(r.b):
        for k in "QUV":
            run.add("result/spectrum/" + k, r.doubles(n_i).reshape(shape), name)
    r.done()


def _flux(run):
    name = "flux.out"
    raw = run.read(name)
    ncol = int(np.prod(run.cols))
    if len(raw) % (8 * ncol):
        raise ValueError("%s: size %d is not a multiple of %d" % (name, len(raw), 8 * ncol))
    ns = len(raw) // (8 * ncol)
    if run.nspect is not None and ns != run.nspect:
        raise ValueError("%s: %d wavelengths, spectrum.out has %d" % (name, ns, run.nspect))
    run.nspect = ns
    run.add("result/spectrum/flux", np.frombuffer(raw, ">f8").astype(np.float64).reshape((ns,) + tuple(run.cols)),
            name)


def _jfile(run, name, key):
    raw = run.read(name)
    row = 8 * run.nspace
    if len(raw) % row:
        raise ValueError("%s: size %d is not a multiple of Nspace * 8 = %d" % (name, len(raw), row))
    ns = len(raw) // row
    if run.nspect is not None and ns != run.nspect:
        raise ValueError("%s: %d wavelengths, the spectrum has %d" % (name, ns, run.nspect))
    big = run.big_endian if run.big_endian is not None else sys.byteorder == "big"
    a = np.frombuffer(raw, ">f8" if big else "<f8").astype(np.float64)
    run.add(key, a.reshape((ns,) + tuple(run.space)), name)


# --- atoms and molecules ------------------------------------------------------

LINE_DT = np.dtype([("type", ">i4"), ("i", ">i4"), ("j", ">i4"), ("nlambda", ">i4"), ("nblue", ">i4"),
                    ("lambda0", ">f8"), ("shape", ">i4"), ("x", ">f8")])
FIXED_DT = np.dtype([("type", ">i4"), ("option", ">i4"), ("i", ">i4"), ("j", ">i4"),
                     ("lambda0", ">f8"), ("strength", ">f8"), ("Trad", ">f8")])


def _atom(run, r, prefix, ident, source):
    """xdr_atom: the structure of one atom, from the reader r, under prefix
    ('state/atoms/CA')."""
    run.add(prefix + "@active", np.int8(r.int()), source)
    nlevel, nline, ncont, nfixed = (r.int() for _ in range(4))
    run.add(prefix + "@abundance", np.float64(r.double()), source)
    run.add(prefix + "@weight", np.float64(r.double()), source)
    run.add(prefix + "/label", np.array([r.string() for _ in range(nlevel)]), source)
    run.add(prefix + "/g", r.doubles(nlevel), source)
    run.add(prefix + "/E", r.doubles(nlevel), source)
    run.add(prefix + "/stage", r.ints(nlevel), source)
    air = "_air" if run.air else ""
    lines = r.records(LINE_DT, nline)
    conts = r.records(LINE_DT, ncont)
    for k in ("type", "i", "j", "nlambda", "nblue", "shape"):
        run.add("%s/line_%s" % (prefix, k), lines[k].astype(np.int32), source)
    run.add("%s/line_lambda0%s" % (prefix, air), lines["lambda0"].astype(np.float64), source)
    run.add(prefix + "/line_Aji", lines["x"].astype(np.float64), source)
    for k in ("type", "i", "j", "nlambda", "nblue", "shape"):
        run.add("%s/continuum_%s" % (prefix, k), conts[k].astype(np.int32), source)
    run.add("%s/continuum_lambda0%s" % (prefix, air), conts["lambda0"].astype(np.float64), source)
    run.add(prefix + "/continuum_alpha0", conts["x"].astype(np.float64), source)
    lam, alpha = [], []
    for c in conts:
        if c["shape"] == 3:                       # hydrogenic: one wavelength
            lam.append(r.doubles(1))
        else:
            lam.append(r.doubles(int(c["nlambda"])))
            alpha.append(r.doubles(int(c["nlambda"])))
    if lam:
        run.add(prefix + "/continuum_lambda", np.concatenate(lam), source)
    if alpha:
        run.add(prefix + "/continuum_alpha", np.concatenate(alpha), source)
    fixed = r.records(FIXED_DT, nfixed)
    for k in ("type", "option", "i", "j"):
        run.add("%s/fixed_%s" % (prefix, k), fixed[k].astype(np.int32), source)
    run.add("%s/fixed_lambda0%s" % (prefix, air), fixed["lambda0"].astype(np.float64), source)
    run.add(prefix + "/fixed_strength", fixed["strength"].astype(np.float64), source)
    run.add(prefix + "/fixed_Trad", fixed["Trad"].astype(np.float64), source)
    return nlevel, nline, ncont


def _atom_file(run, name, ident):
    r = _Reader(run.read(name), name)
    shape = _atom(run, r, "state/atoms/" + ident, ident, name)
    r.done()
    return shape


def _pops_file(run, name, keys, idkey, nlevel_expected=None):
    r = _Reader(run.read(name), name)
    run.add(idkey, np.array(r.string()), name)
    nlevel, nspace = r.int(), r.int()
    if nspace != run.nspace:
        raise ValueError("%s: Nspace %d, the geometry has %d" % (name, nspace, run.nspace))
    if nlevel_expected is not None and nlevel != nlevel_expected:
        raise ValueError("%s: Nlevel %d, the atom file has %d" % (name, nlevel, nlevel_expected))
    for key in keys:
        run.add(key, run.shaped(r.doubles(nlevel * nspace), (nlevel,)), name)
    r.done()


def _metals_ids(d):
    """[(ID, active)] of the atoms of atoms.input in order (the first is hydrogen), from the first
    line of every atom file named there; None if atoms.input or an atom file is not readable."""
    try:
        with open(os.path.join(d, "atoms.input")) as f:
            lines = [l.split("#")[0].split() for l in f]
        lines = [l for l in lines if l]
        out = []
        for l in lines[1:]:                       # the first line is the number of atoms
            with open(os.path.join(d, l[0])) as f:
                first = next(x.split()[0] for x in (y.split("#")[0] for y in f) if x.split())
            out.append((first.upper(), l[1].upper() == "ACTIVE"))
        return out
    except (OSError, IndexError, StopIteration):
        return None


def _metals(run):
    ids = _metals_ids(run.d)
    if ids is None:
        return False
    name = "metals.out"
    r = _Reader(run.read(name), name)
    passive = [i for i, act in ids[1:] if not act]
    _atom(run, r, "diagnostics/passive_atoms/" + ids[0][0], ids[0][0], name)
    # Nmetal: Natom - 1 - Nactiveatom, one too few for the passive atoms written when H is active
    run.add("xdr/metals@nmetal", np.int32(r.int()), name)
    for ident in passive:
        _atom(run, r, "diagnostics/passive_atoms/" + ident, ident, name)
    r.done()
    return True


def _molecules(run):
    name = "molecules.out"
    r = _Reader(run.read(name), name)
    nmol = r.int()
    n = run.nspace
    for _ in range(nmol):
        raw_id = r.string()
        ident = raw_id.strip()
        nv, nj = r.int(), r.int()
        ediss, tmin, tmax = r.double(), r.double(), r.double()
        p = "state/molecules/" + ident
        run.add(p + "@id", np.array(raw_id), name)
        run.add(p + "@Nv", np.int32(nv), name)
        run.add(p + "@NJ", np.int32(nj), name)
        run.add(p + "@Ediss", np.float64(ediss), name)
        run.add(p + "@Tmin", np.float64(tmin), name)
        run.add(p + "@Tmax", np.float64(tmax), name)
        run.add(p + "/n", run.shaped(r.doubles(n)), name)
        if nv > 0 and nj > 0:
            run.add(p + "/E", r.doubles(nv * nj).reshape(nv, nj), name)
    run.add("state/molecules/nHmin", run.shaped(r.doubles(n)), name)
    r.done()


def _opacity(run):
    raw = run.read("asrs.out")
    run.used.add("opacity.out")
    n = len(raw) // 4
    if len(raw) != 4 * n or run.nspect is None or n not in (run.nspect, run.nspect * run.nrays):
        raise ValueError("asrs.out: %d record numbers fit neither Nspect nor Nspect * Nrays "
                         "(Nspect %s, Nrays %s)" % (n, run.nspect, run.nrays))
    rn = np.frombuffer(raw, ">i4").astype(np.int32)
    if n == run.nspect:
        run.add("diagnostics/opacity/record", rn, "asrs.out", dims=("lambda",))
    else:
        run.add("diagnostics/opacity/record", rn.reshape(run.nspect, run.nrays), "asrs.out")
    nrec = int(rn.max()) + 1 if rn.size else 0
    body = _read(os.path.join(run.d, "opacity.out"))
    if len(body) != 16 * nrec * run.nspace:
        raise ValueError("opacity.out: size %d, %d records of chi and eta of %d points need %d" % (
            len(body), nrec, run.nspace, 16 * nrec * run.nspace))
    a = np.frombuffer(body, ">f8").astype(np.float64).reshape((nrec, 2) + tuple(run.space))
    run.add("diagnostics/opacity/chi", a[:, 0], "opacity.out")
    run.add("diagnostics/opacity/eta", a[:, 1], "opacity.out")


def _per_atom(run, ident, atom_shape, kind):
    name = {"radrate": "radrate.%s.out", "collrate": "collrate.%s.out", "damping": "damping.%s.out"}[kind] % ident
    raw = run.read(name)
    nlevel, nline, ncont = atom_shape
    n = run.nspace
    a = np.frombuffer(raw, ">f8").astype(np.float64)
    if kind == "radrate":
        want = 2 * (nline + ncont) * n
        if a.size != want:
            raise ValueError("%s: %d values, 2 * (Nline + Ncont) * Nspace = %d" % (name, a.size, want))
        a = a.reshape((nline + ncont, 2) + tuple(run.space))
        run.add("state/atoms/%s/Rij" % ident, a[:, 0], name)
        run.add("state/atoms/%s/Rji" % ident, a[:, 1], name)
    elif kind == "collrate":
        want = nlevel * nlevel * n
        if a.size != want:
            raise ValueError("%s: %d values, Nlevel^2 * Nspace = %d" % (name, a.size, want))
        run.add("diagnostics/atoms/%s/C" % ident, a.reshape((nlevel, nlevel) + tuple(run.space)), name)
    else:
        want = (1 + nline) * n
        if a.size != want:
            raise ValueError("%s: %d values, (1 + Nline) * Nspace = %d" % (name, a.size, want))
        run.add("diagnostics/atoms/%s/vbroad" % ident, run.shaped(a[:n]), name)
        run.add("diagnostics/atoms/%s/adamp" % ident, a[n:].reshape((nline,) + tuple(run.space)), name)


# the names of the files that read_run_files reads (when it can shape them)
READ_PATTERNS = [r"^(geometry|input|atmos|spectrum|flux|molecules|metals|asrs|opacity)\.out$",
                 r"^(J\.dat|J20\.out|Jgas\.dat)$", r"^atom\.(.+)\.out$", r"^pops(_mol)?\.(.+)\.out$",
                 r"^(radrate|collrate|damping)\.(.+)\.out$"]


def is_readable_name(name):
    """Whether read_run_files would read a file of this name if it could shape it."""
    return any(re.match(p, name) for p in READ_PATTERNS)


def read_run_files(dirpath, files=None):
    """({key: Quantity}, names of the files read) of the run directory dirpath. files: the names
    (top level) it may read; the default is the regular files there, the caller that has a
    scan of the directory and exclusions passes those, so that nothing excluded or not a regular
    file is opened. A file that
    cannot be shaped because the file it needs is missing (the geometry, the atom file) is
    not read and not in the names: the caller compares it as bytes. A file that is there
    and does not parse is an error (ValueError, with the file and what does not fit)."""
    if files is None:
        files = [f for f in os.listdir(dirpath) if os.path.isfile(os.path.join(dirpath, f))
                 and not os.path.islink(os.path.join(dirpath, f))]
    files = sorted(files)
    if any(f.endswith(".h5") for f in files):
        return read_h5_run(dirpath, files)
    run = _Run(dirpath, files)
    if run.has("geometry.out"):
        _geometry(run)
    else:
        return {}, set()
    if run.has("input.out"):
        _input(run)
    if run.has("spectrum.out"):
        _spectrum(run)
    for name, fn in (("atmos.out", _atmos), ("flux.out", _flux), ("molecules.out", _molecules)):
        if run.has(name):
            fn(run)
    for name, key in (("J.dat", "state/radiation/J"), ("J20.out", "state/radiation/J20"),
                      ("Jgas.dat", "state/radiation/Jgas")):
        if run.has(name):
            _jfile(run, name, key)
    shapes = {}
    for f in files:
        m = re.match(r"^atom\.(.+)\.out$", f)
        if m:
            shapes[m.group(1).upper()] = _atom_file(run, f, m.group(1).upper())
    for f in files:
        m = re.match(r"^pops\.(.+)\.out$", f)
        if m and m.group(1).upper() in shapes:
            ident = m.group(1).upper()
            _pops_file(run, f, ["state/atoms/%s/n" % ident, "state/atoms/%s/nstar" % ident],
                       "state/atoms/%s@atmosphere_id" % ident, shapes[ident][0])
        m = re.match(r"^pops_mol\.(.+)\.out$", f)
        if m:
            ident = m.group(1).strip()
            _pops_file(run, f, ["state/molecules/%s/nv" % ident, "state/molecules/%s/nvstar" % ident],
                       "state/molecules/%s@atmosphere_id" % ident)
        m = re.match(r"^(radrate|collrate|damping)\.(.+)\.out$", f)
        if m and m.group(2).upper() in shapes:
            _per_atom(run, m.group(2).upper(), shapes[m.group(2).upper()], m.group(1))
    if run.has("opacity.out") and run.has("asrs.out") and run.nspect is not None:
        _opacity(run)
    if run.has("metals.out"):
        _metals(run)
    return run.q, run.used


def read_run(dirpath):
    """{key: Quantity} of the run directory dirpath (see read_run_files)."""
    return read_run_files(dirpath)[0]


H5_FILES = ("result", "state", "diagnostics", "rays")
H5_SKIP_ATTRS = {"CLASS", "NAME", "DIMENSION_LIST", "REFERENCE_LIST", "DIMENSION_LABELS",
                 "units", "long_name", "_Netcdf4Dimid", "_Netcdf4Coordinates"}
H5_NOT_COMPARED_ROOT = {"rh_version"}   # differs between builds by design, as /provenance does


def _h5_text(v):
    """A str from what h5py gives for a string attribute or a char array."""
    if isinstance(v, bytes):
        return v.decode("ascii").rstrip("\0")
    return str(v)


def _h5_dataset(ds, source):
    """(ndarray, dims) of an HDF5 dataset of the schema: a char array with a strlen_<n> last
    dimension is an array of str without it."""
    names = []
    for i in range(ds.ndim):
        if len(ds.dims[i]) < 1:
            raise ValueError("%s: %s has no dimension scale attached to axis %d" % (source, ds.name, i))
        names.append(ds.dims[i][0].name.rsplit("/", 1)[-1])
    data = ds[()]
    if ds.dtype.kind == "S":
        # fixed-length char arrays: join along the last axis, cut at the first zero byte
        if not names or not names[-1].startswith("strlen_"):
            raise ValueError("%s: string dataset %s has no strlen_<n> dimension" % (source, ds.name))
        width = data.shape[-1]
        flat = np.ascontiguousarray(data).reshape(-1, width)
        out = np.array(["".join(chr(c) for c in row.view(np.uint8)).split("\0", 1)[0] for row in flat])
        return out.reshape(data.shape[:-1]), tuple(names[:-1])
    return np.asarray(data), tuple(names)


def read_h5_run(dirpath, files=None):
    """({key: Quantity}, names of the files read) of the HDF5 files of a TOML run (result.h5,
    state.h5, diagnostics.h5; h5py), by the keys of the schema: the HDF5 path with the file
    in front, an attribute of the root or a group as group@name. A dimension scale without values is not a
    quantity (the dimension names are the Quantity's dims); one with values (a coordinate
    variable: lambda, depth, x, y, z) is, at the root, with its own name as dimension. Not read, because the comparison
    ignores them: /provenance, and the attribute rh_version of the root. Attributes of
    datasets other than units and long_name are not quantities either."""
    import h5py
    if files is None:
        files = [f for f in os.listdir(dirpath) if os.path.isfile(os.path.join(dirpath, f))]
    out, used = {}, set()
    for stem in H5_FILES:
        name = stem + ".h5"
        if name not in files:
            continue
        used.add(name)
        with h5py.File(os.path.join(dirpath, name), "r") as f:
            if _h5_text(f.attrs.get("rh_file", "")) != stem:
                raise ValueError("%s: rh_file is %r, not %r" % (name, _h5_text(f.attrs.get("rh_file", "")), stem))
            major = _h5_text(f.attrs.get("rh_schema", "")).split(".")[0]
            if major != "1":
                raise ValueError("%s: rh_schema %r: this reader knows major version 1" % (
                    name, _h5_text(f.attrs.get("rh_schema", ""))))

            def attrs(group, gpath):
                for k in group.attrs:
                    if k in H5_SKIP_ATTRS or (gpath == "" and k in H5_NOT_COMPARED_ROOT):
                        continue
                    v = group.attrs[k]
                    if isinstance(v, (bytes, str)):
                        data = np.array(_h5_text(v))
                    else:
                        data = np.asarray(v)
                        data = data.reshape(()) if data.size == 1 and data.ndim > 0 else data
                    key = "%s%s@%s" % (stem, "/" + gpath if gpath else "", k)
                    out[key] = Quantity(data, (), "", "", name)

            def walk(group, gpath):
                attrs(group, gpath)
                for k in sorted(group):
                    obj = group[k]
                    path = (gpath + "/" + k) if gpath else k
                    if gpath == "" and k == "provenance":
                        continue
                    if isinstance(obj, h5py.Group):
                        walk(obj, path)
                    elif (obj.attrs.get("CLASS", b"") in (b"DIMENSION_SCALE", "DIMENSION_SCALE")
                          and _h5_text(obj.attrs.get("NAME", "")) != k):
                        continue                    # a scale without values (NAME says what it is)
                    elif obj.attrs.get("CLASS", b"") in (b"DIMENSION_SCALE", "DIMENSION_SCALE") and stem != "result":
                        continue                    # the coordinates of the other files are those of result.h5
                    else:
                        if obj.attrs.get("CLASS", b"") in (b"DIMENSION_SCALE", "DIMENSION_SCALE"):
                            data, dims = np.asarray(obj[()]), (k,)      # a coordinate variable: its own dimension
                        else:
                            data, dims = _h5_dataset(obj, name)
                        if data.size == 0:
                            continue
                        out["%s/%s" % (stem, path)] = Quantity(
                            data, dims, _h5_text(obj.attrs.get("units", "")),
                            _h5_text(obj.attrs.get("long_name", "")), name)

            walk(f, "")
    return out, used


def check_schema(qs):
    """The problems (list of strings) of a quantity dict against the schema: a key that is not in
    it, dimension names, dtype kind or units that differ from the row's."""
    bad = []
    geometry = schema.geometry_of({d for q in qs.values() for d in q.dims})
    for key, q in sorted(qs.items()):
        row, ident = schema.lookup(key)
        if row is None:
            bad.append("%s: not in the schema" % key)
            continue
        geom = geometry or "1d"
        want = schema.expand_dims(row[1], geom, ident)
        alts = [schema.expand_dims(a, geom, ident) for a in schema.ALT_DIMS.get(row[0], ())]
        ok = q.dims == want or q.dims in alts or (key in schema.OPTIONAL_TRAILING and q.dims == want[:len(q.dims)] and q.dims)
        if not ok:
            bad.append("%s: dimensions %s, the schema says %s" % (key, q.dims, want))
        want_dt = {"f8": np.dtype(np.float64), "i4": np.dtype(np.int32), "b": np.dtype(np.int8)}.get(row[2])
        if (want_dt is not None and q.data.dtype != want_dt) or (want_dt is None and q.data.dtype.kind != "U"):
            bad.append("%s: dtype %s, the schema says %s" % (key, q.data.dtype, row[2]))
        if q.data.ndim != len(q.dims):
            bad.append("%s: %d array dimensions, %d names" % (key, q.data.ndim, len(q.dims)))
        if q.units != row[3]:
            bad.append("%s: units %r, the schema says %r" % (key, q.units, row[3]))
    return bad
