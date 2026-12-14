#!/usr/bin/env python3
"""End-to-end test: the public API against the program (Q-87 b).

usage: api_vs_rh.py --rh PATH --apitest PATH [--src DIR] [--work DIR]

Seven columns are solved twice, by `rh` on a keyword file (examples/rhf1d, XDR outputs) and through the API
(tests/api/api_test.c, a client of <rh/rh.h> only, the same options as a TOML document, no file written):

  falc      FAL-C, the shipped Atmos/FALC_82.atmos (the client reads and converts it itself: mode compare);
            PRD, five rays, Ca II active
  noH       FAL-C without the hydrogen populations (LTE hydrogen from the pressure, where the gravity matters)
  height    the shipped Atmos/T5750_g4.5_p00_ext.atmos, a height scale
  tau500    FAL-C with a tau500 depth scale (log tau500 on a regular grid)
  moving    FAL-C with a velocity ramp (-2 to +4 km/s), a moving model: pins the sign of the velocity
  field     FAL-C with the field of examples/rhf1d/FALC_82_500G_45.B, a polarized model, field-free then full Stokes in the final solution (stokes_full)
  itop      FAL-C with radiation incident at the top, half of the emergent intensity of the first run

For all but the first the values are read and converted to SI by this script (the factors are the inverse of
those of the readers of rh; the library has its own, which the comparison tests) and given to the client in a
small file (mode dump). The wavelengths, the intensity, the populations of Ca II and, with a field, Q, U and V
agree to 1e-10 relative (Q, U and V relative to the largest value of each: they cross zero). The largest
difference of every case is printed. The API run writes no file (the working directory is checked in the
client for the first case).

Exit status 0 = pass.
"""
import math
import os
import struct
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.output import read_pops_array, read_spectrum, read_stokes_spectrum
from rhtest.run import execute, prepare
from rhtest.workdir import WorkDir

TOL = 1e-10
NRAYS = 5

a = parse(required=("rhf1d", "apitest"))
work = WorkDir(a.src, a.work)
ck = Checker()

BASE = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("NRAYS", str(NRAYS)), ("N_THREADS", "1"), ("PRINT_CPU", "FALSE"),
        ("KURUCZ_DATA", "none"), ("VACUUM_TO_AIR", "FALSE")]
COPY = ("atoms.input", "molecules.input", "ray.input", "FALC_82_500G_45.B")
SCALES = {"M": 1, "T": 2, "H": 3}
MARGIN = {}   # the largest differences, for the table at the end


# --- the MULTI atmosphere file, read and written here --------------------------------------------------

class Multi:
    """The parts of a MULTI atmosphere file: id, scale letter, log g, the rows (depth, T, ne [cm^-3], v [km/s],
    vturb [km/s]) and the hydrogen rows (6 populations [cm^-3]) or an empty list."""

    def __init__(self, path):
        lines = [l for l in open(path).read().splitlines() if l.strip() and not l.lstrip().startswith("*")]
        self.id = lines[0].split()[0]
        self.scale = lines[1].split()[0][0].upper()
        self.logg = float(lines[2])
        n = int(lines[3])
        self.rows = [[float(x) for x in l.split()[:5]] for l in lines[4:4 + n]]
        self.nH = [[float(x) for x in l.split()[:6]] for l in lines[4 + n:4 + 2 * n]]

    def write(self, path):
        word = {"M": "Mass scale", "T": "Tau500 scale", "H": "Height scale"}[self.scale]
        out = [self.id, word, f"{self.logg:.6f}", str(len(self.rows))]
        out += ["  ".join(f"{x:.12E}" for x in r) for r in self.rows]
        out += ["  ".join(f"{x:.12E}" for x in r) for r in self.nH]
        with open(path, "w") as f:
            f.write("\n".join(out) + "\n")

    def si(self):
        """(scale code, depth, gravity, T, ne, vel, vturb, nH [6][ndep] or None) in SI units."""
        d = [r[0] for r in self.rows]
        depth = {"M": lambda x: 10.0 ** x * 10.0, "T": lambda x: 10.0 ** x, "H": lambda x: x * 1e3}[self.scale]
        depth = [depth(x) for x in d]
        col = lambda k, f: [r[k] * f for r in self.rows]
        nH = [[row[j] * 1e6 for row in self.nH] for j in range(6)] if self.nH else None
        return (SCALES[self.scale], depth, 10.0 ** self.logg * 1e-2, col(1, 1.0), col(2, 1e6), col(3, 1e3), col(4, 1e3), nH)


def read_xdr(path, count):
    with open(path, "rb") as f:
        return list(struct.unpack(f">{count}d", f.read(8 * count)))


def write_column(path, scale, depth, g, T, ne, vel, vturb, nH, field, itop, moving, polarized, stokes, threads=1):
    """The input file of api_test dump (see the comment there)."""
    n = len(depth)
    nsp, nra = (len(itop), len(itop[0])) if itop else (0, 0)
    out = struct.pack("<10i", n, scale, nH is not None, field is not None, nsp, nra, moving, polarized, stokes, threads)
    out += struct.pack("<d", g)
    for v in (depth, T, ne, vel, vturb):
        out += struct.pack(f"<{n}d", *v)
    if nH is not None:
        for row in nH:
            out += struct.pack(f"<{n}d", *row)
    if field is not None:
        for v in field:
            out += struct.pack(f"<{n}d", *v)
    if itop:
        for row in itop:
            out += struct.pack(f"<{nra}d", *row)
    with open(path, "wb") as f:
        f.write(out)


def read_dump(path):
    """(lambda, [I, (Q, U, V)] flat lists, populations flat list, nlev, ndep, nrays) of api_test dump."""
    raw = open(path, "rb").read()
    ns, nr, nl, nd, nst = struct.unpack("<5i", raw[:20])
    pos = 20
    lam = struct.unpack(f"<{ns}d", raw[pos:pos + 8 * ns])
    pos += 8 * ns
    st = []
    for _ in range(nst):
        st.append(struct.unpack(f"<{ns * nr}d", raw[pos:pos + 8 * ns * nr]))
        pos += 8 * ns * nr
    n = struct.unpack(f"<{nl * nd}d", raw[pos:pos + 8 * nl * nd])
    return lam, st, n, nl, nd, nr


def worst(x, y):
    """Largest |x - y| / |y| (pointwise)."""
    return max((abs(p - q) / max(abs(q), 1e-300) for p, q in zip(x, y)), default=0.0)


def worst_norm(x, y):
    """Largest |x - y| relative to the largest |y| (for Q, U, V, which cross zero)."""
    m = max(abs(q) for q in y)
    return max((abs(p - q) for p, q in zip(x, y)), default=0.0) / m


def flat(rows):
    return [v for row in rows for v in row]


def report(case, lam, st, n, ref_lam, ref_st, ref_n):
    dl, dI, dn = worst(lam, ref_lam), worst(st[0], ref_st[0]), worst(n, ref_n)
    dS = [worst_norm(st[k], ref_st[k]) for k in (1, 2, 3)] if len(st) == 4 else []
    MARGIN[case] = (dl, dI, dn, dS)
    extra = "".join(f", {name} {d:.3e}" for name, d in zip("QUV", dS))
    print(f"api_vs_rh [{case}]: max relative difference: wavelength {dl:.3e}, intensity {dI:.3e}, populations {dn:.3e}{extra}")
    ck.check(max([dl, dI, dn] + dS) < TOL, f"{case}: the wavelengths, intensity, populations{' and Stokes' if dS else ''} agree to {TOL:g}",
             f"{dl:.3e} {dI:.3e} {dn:.3e} {dS}")


def run_rh(case, pairs, atmos=None, itop=None, stokes=False):
    """rh on the keyword file with pairs; atmos a Multi to write as atmos.in; returns (lambda, [I(, Q, U, V)], pops)."""
    pr = [p for p in BASE if p[0] not in dict(pairs)] + pairs
    d = prepare(work, "rh_" + case, "rhf1d", pr, copy=COPY)
    if atmos is not None:
        atmos.write(os.path.join(d, "atmos.in"))
    if itop is not None:
        with open(os.path.join(d, "itop.dat"), "wb") as f:
            f.write(struct.pack(f">{len(flat(itop))}d", *flat(itop)))
    r = execute(a.rhf1d, d)
    ck.check(r.returncode == 0, f"{case}: the reference run of rh converges", f"status {r.returncode}\n" + "\n".join(r.stdout.split("\n")[-8:]))
    if stokes:
        lam, st = read_stokes_spectrum(os.path.join(d, "spectrum.out"), NRAYS)
        st = [flat(x) for x in st]
    else:
        lam, I = read_spectrum(os.path.join(d, "spectrum.out"), NRAYS)
        st = [flat(I)]
    nl, ns, n = read_pops_array(os.path.join(d, "pops.CA.out"))
    return lam, st, n, nl, ns


def run_api(case, infile):
    d = prepare(work, "api_" + case, "rhf1d", BASE, copy=COPY)
    dump = os.path.join(work.join("runs"), f"api_{case}.bin")
    r = execute(a.apitest, d, args=("dump", a.src, dump, infile))
    ck.check(r.returncode == 0, f"{case}: api_test dump runs and converges", f"status {r.returncode}\n" + "\n".join(r.stdout.split("\n")[-10:]))
    return read_dump(dump)


def compare_case(case, multi, extra_rh=(), field=None, itop=None, moving=0, polarized=0, stokes=0):
    pairs = [("ATMOS_FILE", "atmos.in")] + list(extra_rh)
    lam, st, n, nl, ns = run_rh(case, pairs, atmos=multi, itop=itop, stokes=bool(stokes))
    scale, depth, g, T, ne, vel, vturb, nH = multi.si()
    infile = os.path.join(work.join("runs"), f"in_{case}.bin")
    write_column(infile, scale, depth, g, T, ne, vel, vturb, nH, field, itop, moving, polarized, stokes)
    alam, ast, an, anl, ans, anr = run_api(case, infile)
    ck.check((len(alam), anr, anl, ans) == (len(lam), NRAYS, nl, ns), f"{case}: the shapes agree",
             f"api {(len(alam), anr, anl, ans)}, rh {(len(lam), NRAYS, nl, ns)}")
    if len(alam) == len(lam):
        report(case, alam, ast, an, lam, st, n)
    return lam, st


# --- 1. FAL-C, as shipped: the client reads and converts the file itself ------------------------------

pairs = [("ATMOS_FILE", "../../Atmos/FALC_82.atmos")]
lam_rh, st_rh, n_rh, nl, ns = run_rh("falc", pairs)
I_rh = st_rh[0]

d2 = prepare(work, "api_falc", "rhf1d", BASE, copy=COPY)
dump = os.path.join(work.join("runs"), "api.bin")
before = sorted(os.listdir(d2))
r2 = execute(a.apitest, d2, args=("compare", a.src, dump))
ck.check(r2.returncode == 0, "falc: api_test compare runs and checks its own results",
         f"status {r2.returncode}\n" + "\n".join(r2.stdout.split("\n")[-10:]))
ck.check(sorted(os.listdir(d2)) == before or sorted(f for f in os.listdir(d2) if f != "out.log") == [f for f in before if f != "out.log"],
         "falc: the API run wrote no file in its directory", f"{before} -> {sorted(os.listdir(d2))}")
with open(dump, "rb") as f:
    raw = f.read()
nspect, nrays, nlev, ndep = struct.unpack("<4i", raw[:16])
pos = 16
lam = struct.unpack(f"<{nspect}d", raw[pos:pos + 8 * nspect])
pos += 8 * nspect
I = struct.unpack(f"<{nspect * nrays}d", raw[pos:pos + 8 * nspect * nrays])
pos += 8 * nspect * nrays
n = struct.unpack(f"<{nlev * ndep}d", raw[pos:pos + 8 * nlev * ndep])
ck.check((nspect, nrays, nlev, ndep) == (len(lam_rh), NRAYS, nl, ns), "falc: the shapes agree",
         f"api {(nspect, nrays, nlev, ndep)}, rh {(len(lam_rh), NRAYS, nl, ns)}")
report("falc", lam, [I], n, lam_rh, [I_rh], n_rh)

# --- 2 to 7: columns written here --------------------------------------------------------------------

falc = Multi(os.path.join(a.src, "Atmos", "FALC_82.atmos"))
nd = len(falc.rows)


def variant(**kw):
    m = Multi(os.path.join(a.src, "Atmos", "FALC_82.atmos"))
    for k, v in kw.items():
        setattr(m, k, v)
    return m


# (a) no hydrogen populations: LTE hydrogen, the gravity matters
compare_case("noH", variant(nH=[]))

# (b) a height scale, the shipped file (heights in km, decreasing)
compare_case("height", Multi(os.path.join(a.src, "Atmos", "T5750_g4.5_p00_ext.atmos")))

# (c) tau500 scale: log tau500 on a regular grid, the rest of FAL-C
m = variant(scale="T")
for k, r in enumerate(m.rows):
    r[0] = -6.0 + 7.5 * k / (nd - 1)
compare_case("tau500", m)

# (d) velocities on a moving model: a ramp from -2 to +4 km/s (the sign convention: that of the V column)
m = variant()
for k, r in enumerate(m.rows):
    r[3] = -2.0 + 6.0 * k / (nd - 1)
lam_m, st_m = compare_case("moving", m, moving=1)
# the control: the same column with the sign of the velocities flipped does not agree with rh (so the comparison does see the sign)
sc, dp, g_, T_, ne_, vel_, vt_, nH_ = m.si()
write_column(os.path.join(work.join("runs"), "in_flipped.bin"), sc, dp, g_, T_, ne_, [-v for v in vel_], vt_, nH_, None, None, 1, 0, 0)
fl = run_api("flipped", os.path.join(work.join("runs"), "in_flipped.bin"))
ck.check(len(fl[0]) == len(lam_m) and worst(fl[1][0], st_m[0]) > 1e-4, "moving: flipped velocities differ from rh (the control of the sign)",
         f"{worst(fl[1][0], st_m[0]):.3e}")
print(f"api_vs_rh [moving]: control, velocities flipped: intensity differs by {worst(fl[1][0], st_m[0]):.3e}")

# (e) a field, polarized model, full Stokes
B = read_xdr(os.path.join(a.src, "examples", "rhf1d", "FALC_82_500G_45.B"), 3 * nd)
compare_case("field", variant(), extra_rh=[("STOKES_MODE", "FIELD_FREE"), ("STOKES_INPUT", "FALC_82_500G_45.B")],
             field=[B[:nd], B[nd:2 * nd], B[2 * nd:]], polarized=1, stokes=1)

# (f) radiation incident at the top: half of the emergent intensity of the first run, [wavelength][ray]
itop = [[0.5 * I_rh[i * NRAYS + j] for j in range(NRAYS)] for i in range(len(lam_rh))]
lam_i, st_i = compare_case("itop", variant(), extra_rh=[("ATMOS_ITOP", "itop.dat")], itop=itop)
ck.check(worst(st_i[0], I_rh) > 1e-3, "itop: the radiation at the top changed the emergent intensity", f"{worst(st_i[0], I_rh):.3e}")

print("api_vs_rh: largest difference of all cases: %.3e (tolerance %g)" % (max(max([v[0], v[1], v[2]] + v[3]) for v in MARGIN.values()), TOL))
ck.finish("api_vs_rh", work)
