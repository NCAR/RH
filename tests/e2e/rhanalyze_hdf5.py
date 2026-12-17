#!/usr/bin/env python3
"""End-to-end test of rhanalyze reading the HDF5 files of a TOML run (Q-101, Q-122).

usage: rhanalyze_hdf5.py --rh PATH [--rhconvert PATH] [--src DIR] [--work DIR] [-v] [--with-3d]

For each case a TOML run (3 iterations) is read by rhanalyze.rhout (format="auto": HDF5): the hand-written TOML of
tests/rhtest/tomlcases and, for the same case, the TOML that rh-convert makes of its keyword twin; the objects built
from the two runs must have every attribute equal (type, shape, dtype kind, exactly np.array_equal), but for the
bookkeeping of the file names. Cases:

  1d           1-D with a magnetic field (Stokes), PRD on Ca II H and K (the angle-averaged PRD), vacuum_to_air
  1d_nofield   1-D without a field, vacuum_to_air, two rays ([[output.rays]])
  2d           2-D, vacuum_to_air, two rays, one with a negative mux
  1d_co        1-D without a field, CO active (a small line list): the populations nv and nvstar, EvJ (converted keyword twin only)
  1d_fixed     the active atom has fixed transitions (converted keyword twin only)
  1d_h6        H_6 active as well as Ca II: hydrogenic continua (converted keyword twin only)
  3d           3-D (the smallest atmosphere): the axes of the 3-D arrays and x, y (two runs of about 50 s: only with --with-3d)

and, per case: the active and passive atoms and their flags, the provenance, the rays in the order of [[output.rays]],
the air and vacuum wavelengths, opacity.read(waveno, rayno) of a few wavelengths (with and without an active set) and
rays against the datasets of diagnostics.h5 and state.h5, with Source() and Planck(), and equal on the objects of the
two runs; the errors of format="xdr"/"bogus" on a TOML run, of a missing file, of the files that opacity.read needs and a
copy of the run lacks, the keywords result_file= ... diagnostics_file="none", and the HDF5 path without h5py raising
an ImportError that names it.

Dropped in Q-122, with the reason: rh no longer writes XDR files, so the comparison of the objects that
rhout(format="xdr") builds from a keyword run with those of the HDF5 files (every attribute, the XDR glob that misses
rays with a negative mux (D9), opacity.read against the XDR records, the ray objects; format="auto" on a keyword run,
the XDR path without h5py, format="hdf5" on a keyword run) has no run to read. The checked-in keyword outputs
(tests/fixtures/keyword_runs) lack molecules.out, atom.*.out, opacity.out and the background files that the XDR
reader needs: that comparison needs fixtures with them.

Exit status 77 (ctest: skipped) when numpy or h5py is not installed. 0 = pass."""
import os
import shutil
import sys
import time

try:
    import h5py  # noqa: F401
    import numpy as np
except ImportError:
    print("numpy or h5py is not installed: skipped")
    sys.exit(77)

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest import run as runmod
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import RAN, execute, fresh_dir
from rhtest.workdir import WorkDir

with_3d = "--with-3d" in sys.argv
sys.argv = [x for x in sys.argv if x != "--with-3d"]
a = parse(required=("rhf1d", "rhsc2d", "rhsc3d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
sys.path.insert(0, os.path.join(a.src, "python"))
sys.dont_write_bytecode = True

import rhanalyze  # noqa: E402

PROGRAM = {"1d": a.rhf1d, "1d_nofield": a.rhf1d, "1d_co": a.rhf1d, "1d_fixed": a.rhf1d, "1d_h6": a.rhf1d, "2d": a.rhsc2d, "3d_run": a.rhsc3d}
# the rays of the cases: (direction as [[output.rays]] has it, the indices of the wavelengths of chi and S)
RAYS = {"1d_nofield": [("0.5", [10, 100]), ("0.8", [10, 100, 200])],
        "2d": [("-0.5 0.5", [10, 100]), ("0.3 0.9", [10, 100])]}

# Attributes that name a file or a directory, set by the reader of each run, with the paths of the files it read: the
# presence is compared, not the value
BOOKKEEPING = {"filename", "fluxfile", "molfile", "rhdir", "state_file", "diagnostics_file", "result_file", "rays_file"}
# The objects that opacity refers to: compared as the attributes of rhout
REFERENCES = {("opacity", "inputs"), ("opacity", "geometry"), ("opacity", "atmos"), ("opacity", "spectrum")}
# lists of objects that are matched by a key, not by position
KEYED = {"molecules": lambda m: m.ID}


class Comparison:
    """The attributes of an object of the run of the converted keyword twin against those of the hand-written TOML run,
    recursively; the differences in problems."""

    def __init__(self):
        self.problems = []
        self.n = 0

    def fail(self, path, text):
        self.problems.append(f"{path}: {text}")

    def value(self, path, x, h):
        """x and h are equal: same type, shape, dtype kind, values"""
        self.n += 1
        if isinstance(x, np.ndarray):
            if not isinstance(h, np.ndarray):
                return self.fail(path, f"an array, but {type(h).__name__}")
            if x.shape != h.shape or x.dtype.kind != h.dtype.kind:
                return self.fail(path, f"{x.dtype}{x.shape} against {h.dtype}{h.shape}")
            if not np.array_equal(x, h, equal_nan=x.dtype.kind == "f"):
                return self.fail(path, f"values differ, largest |difference| {np.nanmax(np.abs(x - h)):.3e}")
        elif isinstance(x, (list, tuple)):
            if not isinstance(h, (list, tuple)) or len(x) != len(h):
                return self.fail(path, f"a list of {len(x)}, but {type(h).__name__} {len(h) if hasattr(h, '__len__') else ''}")
            for k, (xi, hi) in enumerate(zip(x, h)):
                self.value(f"{path}[{k}]", xi, hi)
        elif isinstance(x, dict):
            if not isinstance(h, dict) or sorted(x) != sorted(h):
                return self.fail(path, f"keys {sorted(x)} against {sorted(h) if isinstance(h, dict) else type(h).__name__}")
            for k in x:
                self.value(f"{path}[{k}]", x[k], h[k])
        elif isinstance(x, (bool, int, float, str)) or x is None:
            if type(x) is not type(h):
                return self.fail(path, f"{type(x).__name__} {x!r} against {type(h).__name__} {h!r}")
            if x != h and not (isinstance(x, float) and x != x and h != h):
                return self.fail(path, f"{x!r} against {h!r}")
        elif hasattr(x, "__dict__"):
            self.obj(path, x, h)
        else:
            return self.fail(path, f"unknown type {type(x).__name__}")

    def obj(self, path, x, h):
        """every attribute of x is on h and equal, and h has no other"""
        kind = type(x).__name__
        if type(h).__name__ != kind:
            return self.fail(path, f"object {kind} against {type(h).__name__}")
        for key in sorted(set(vars(h)) - set(vars(x))):
            self.fail(f"{path}.{key}", "only on the second object")
        for key, xv in vars(x).items():
            if (kind, key) in REFERENCES:
                continue
            if not hasattr(h, key):
                self.fail(f"{path}.{key}", "not on the second object")
                continue
            if key in BOOKKEEPING:
                self.n += 1
                continue
            hv = getattr(h, key)
            if key in KEYED and isinstance(xv, list) and isinstance(hv, list):
                self.keyed(f"{path}.{key}", xv, hv, KEYED[key])
            else:
                self.value(f"{path}.{key}", xv, hv)

    def keyed(self, path, xs, hs, key):
        """lists of objects matched by key: the same keys, each pair equal"""
        by = {key(o): o for o in hs}
        if sorted(key(o) for o in xs) != sorted(by):
            return self.fail(path, f"{sorted(key(o) for o in xs)} against {sorted(by)}")
        for o in xs:
            self.obj(f"{path}[{key(o)}]", o, by[key(o)])


def compare_runs(label, x, h):
    """rhout x of the run of the converted twin against h of the run of the hand-written TOML"""
    c = Comparison()
    for part in ("inputs", "geometry", "atmos", "spectrum"):
        c.obj(f"{label}.{part}", getattr(x, part), getattr(h, part))
    c.keyed(f"{label}.atoms", x.atoms, h.atoms, lambda o: o.atomID)
    c.value(f"{label}.Natom", x.Natom, h.Natom)
    if hasattr(x, "passive_atoms") or hasattr(h, "passive_atoms"):
        c.keyed(f"{label}.passive_atoms", x.passive_atoms, h.passive_atoms, lambda o: o.atomID)
    c.value(f"{label}.molecule order", [m.ID for m in x.atmos.molecules], [m.ID for m in h.atmos.molecules])
    c.value(f"{label}.ray order", [o.name for o in x.rays], [o.name for o in h.rays])
    c.keyed(f"{label}.rays", x.rays, h.rays, lambda o: o.name)
    c.value(f"{label}.Nray", x.Nray, h.Nray)
    c.obj(f"{label}.opacity", x.opacity, h.opacity)
    return c


def run_toml(label, d):
    r = execute(PROGRAM[LABEL_CASE[label]], d, args=("-i", "run.toml"), timeout=900)
    ck.check(r.returncode in RAN, f"{label}: the run completes", f"(status {r.returncode})\n{r.tail(15)}")
    return d


LABEL_CASE = {}


def run(label, case, front, edits=(), variant=None):
    """The hand-written TOML (front "toml") or the converted keyword twin (front "converted") of a case, run"""
    LABEL_CASE[label] = case
    if front == "converted":
        d = tomlcases.setup_converted(work, label, case, PROGRAM[case], edits=edits, variant=variant)
    else:
        d = tomlcases.setup(work, label, case, "toml", edits=edits, variant=variant)
    return run_toml(label, d)


def toml_rays(case):
    """The edit that adds [[output.rays]] for the rays of the case"""
    tables = ""
    for mu, waves in RAYS[case]:
        if case.startswith("1d"):
            tables += "\n[[output.rays]]\nmuz = %s\nwavelengths = %s\n" % (mu, waves)
        else:
            mux, muz = mu.split()
            tables += "\n[[output.rays]]\nmux = %s\nmuz = %s\nwavelengths = %s\n" % (mux, muz, waves)
    return lambda t: t.rstrip("\n") + "\n" + tables


def co_active_edit(d):
    """CO ACTIVE (LTE start) with a small line list, in the keyword run directory d (as run_tests.py co_active)"""
    with open(os.path.join(a.src, "Molecules", "CO_NLTE.molecule")) as f:
        co = [line for line in f.read().splitlines() if "Molecules/CO/" not in line]
    co.append("  ../../Molecules/CO/vmax=3_Jmax=49_dv=1_26")
    with open(os.path.join(d, "co_small.molecule"), "w") as f:
        f.write("\n".join(co) + "\n")
    path = os.path.join(d, "molecules.input")
    with open(path) as f:
        text = f.read()
    old = "../../Molecules/CO.molecule  PASSIVE  LTE_POPULATIONS"
    assert text.count(old) == 1, "no CO line in molecules.input"
    with open(path, "w") as f:
        f.write(text.replace(old, "co_small.molecule  ACTIVE  LTE_POPULATIONS"))


def edit_atoms(d, edits):
    """edits (old, new) of atoms.input of the run directory d"""
    path = os.path.join(d, "atoms.input")
    with open(path) as f:
        text = f.read()
    for old, new in edits:
        assert text.count(old) == 1, f"{old!r} not in atoms.input"
        text = text.replace(old, new)
    with open(path, "w") as f:
        f.write(text)


def case_pair(case, label, rays=False, co=False, atoms_edits=()):
    """The run of the converted keyword twin and that of the hand-written TOML; their directories. With co (an active CO) or
    atoms_edits (changes of atoms.input) the base is the 1-D case without a field, which has no hand-written TOML:
    the converted keyword twin only (the second directory is None)"""
    t0 = time.time()
    if co or atoms_edits:
        d = tomlcases.setup(work, f"{label}_conv", "1d_nofield", "legacy")
        if co:
            co_active_edit(d)
        edit_atoms(d, atoms_edits)
        runmod.convert_keywords(PROGRAM[case], d)
        LABEL_CASE[f"{label}_conv"] = case
        dc, dt = run_toml(f"{label}_conv", d), None
    else:
        edits = (toml_rays(case),) if rays else ()
        dc = run(f"{label}_conv", case, "converted", edits=edits)
        dt = run(f"{label}_toml", case, "toml", edits=edits)
    print(f"{label}: both runs: {time.time() - t0:.1f} s")
    return dc, dt


def check_opacity(label, h, ref, waves_rays):
    """opacity.read of a few wavelengths and rays on h, against the datasets of the HDF5 files of its run (the
    records of the wavelength and ray; [Nx, Nz] from the file order, z outermost) and, with ref (the object of the run of
    the other front, or None), equal to ref's"""
    names = ("chi_as", "eta_as", "chi_c", "eta_c", "scatt", "J")
    shape = rhanalyze.rhh5.space_shape(h.geometry)
    seen = set()
    for waveno, rayno in waves_rays:
        h.opacity.read(waveno, rayno)
        if ref is not None:
            ref.opacity.read(waveno, rayno)
        for name in names:
            ck.check(hasattr(h.opacity, name), f"{label}: opacity.read({waveno}, {rayno}): {name} is set")
            if not hasattr(h.opacity, name):
                continue
            hv = getattr(h.opacity, name)
            ck.check(hv.shape == tuple(shape) and np.all(np.isfinite(hv)),
                     f"{label}: opacity.read({waveno}, {rayno}): {name} is finite, of the shape of the atmosphere", f"{hv.shape} against {shape}")
            if ref is not None:
                ck.check(np.array_equal(hv, getattr(ref.opacity, name)),
                         f"{label}: opacity.read({waveno}, {rayno}): {name} is that of the run of the other front, exactly")
            seen.add(name)
        # the datasets: what the record of the wavelength holds
        with h5py.File(h.opacity.diagnostics_file, "r") as f, h5py.File(h.opacity.state_file, "r") as g:
            record = f["opacity/record"]
            rec = int(record[(waveno, rayno) if record.ndim == 2 else (waveno,)])
            want = np.zeros(shape) if rec == -1 else np.asarray(f["opacity/chi"][rec], dtype=float).reshape(shape[::-1]).T
            ck.check(np.array_equal(h.opacity.chi_as, want), f"{label}: opacity.read({waveno}, {rayno}): chi_as is the record {rec} of diagnostics.h5")
            ck.check(np.array_equal(h.opacity.J, np.asarray(g["radiation/J"][waveno], dtype=float).reshape(shape[::-1]).T),
                     f"{label}: opacity.read({waveno}, {rayno}): J is that of state.h5")
        # the methods that use them
        h.opacity.Source()
        h.opacity.Planck()
        ck.check(np.all(np.isfinite(h.opacity.S)) and np.all(np.isfinite(h.opacity.Bp)),
                 f"{label}: opacity.read({waveno}, {rayno}): Source() and Planck() are finite")
        if ref is not None:
            ref.opacity.Source()
            ref.opacity.Planck()
            ck.check(np.array_equal(h.opacity.S, ref.opacity.S) and np.array_equal(h.opacity.Bp, ref.opacity.Bp),
                     f"{label}: opacity.read({waveno}, {rayno}): Source() and Planck() are those of the other run")
    return seen


def wavelengths_for_opacity(h):
    """Wavelengths that have an active set, one without, and the last; with rays 0 and 1 (diagnostics/opacity/record decides)"""
    with h5py.File(h.opacity.diagnostics_file, "r") as f:
        rec = np.asarray(f["opacity/record"])
    Nrays = h.geometry.Nrays
    N = h.spectrum.Nspect
    per_ray = rec.ndim == 2
    has = lambda w: (rec[w, 0] if per_ray else rec[w]) != -1
    picks = [w for w in range(N) if has(w)]
    nowave = [w for w in range(N) if not has(w)]
    chosen = [picks[0], picks[len(picks) // 2], picks[-1]] + nowave[:1] + [N - 1]
    cycle = sorted({0, min(1, Nrays - 1), Nrays // 2, Nrays - 1})      # first, second, a middle and the last ray
    return [(w, cycle[k % len(cycle)]) for k, w in enumerate(chosen)]


def check_case(label, dc, dt, case, expect_rays=None, expect_active=("CA",)):
    """The objects of the run read from dt (the hand-written TOML; or, without one, dc, the converted twin) and, with
    both, equal to those read from dc"""
    h = rhanalyze.rhout(dt or dc)
    x = rhanalyze.rhout(dc) if dt and dc else None
    ck.check(h.format == "hdf5" and (x is None or x.format == "hdf5"), f"{label}: format of the TOML run is hdf5 (auto)")
    if x is not None:
        c = compare_runs(label, x, h)
        ck.check(not c.problems, f"{label}: the objects of the run of the converted keyword twin have every attribute of "
                 f"those of the hand-written TOML run, with the same values ({c.n} comparisons)", "\n  " + "\n  ".join(c.problems[:25]))
        print(f"{label}: {c.n} attribute comparisons, {len(c.problems)} differences")
    ck.check(sorted(o.atomID for o in h.atoms) == sorted(expect_active), f"{label}: the active atoms are {expect_active}",
             str([o.atomID for o in h.atoms]))
    ck.check(hasattr(h, "passive_atoms") and "H" in [o.atomID for o in h.passive_atoms]
             and all(o.active == (o.atomID in expect_active) for o in h.passive_atoms),
             f"{label}: passive_atoms has hydrogen and the other atoms, with their active flags (hydrogen is always there)")
    ck.check(h.provenance["root"]["rh_file"] == "result" and "config_toml" in h.provenance["provenance"],
             f"{label}: provenance has the root attributes and the configuration")
    if expect_rays is not None:
        names = sorted(o.name for o in h.rays)
        ck.check(names == expect_rays, f"{label}: the HDF5 object has the rays {expect_rays}, in the order of the run", str(names))
    # the wavelengths: air with vacuum_to_air, and the vacuum ones too
    ck.check(h.spectrum.vacuum_to_air == 1 and np.any(h.spectrum.waves_vacuum > h.spectrum.waves),
             f"{label}: spectrum.waves_vacuum is set (above the air wavelengths with vacuum_to_air)")
    seen = check_opacity(label, h, x, wavelengths_for_opacity(h))
    ck.check(seen == {"chi_as", "eta_as", "chi_c", "eta_c", "scatt", "J"}, f"{label}: opacity.read set {sorted(seen)}")
    return h


# === the cases =====================================================================================================

t0 = time.time()

dc, dt = case_pair("1d", "1d")
h = check_case("1d", dc, dt, "1d")
ck.check(h.atmos.stokes and hasattr(h.atmos, "B"), "1d: the case has a magnetic field")
ck.check(any(t.shape == "PRD" for t in h.atoms[0].transition), "1d: the case has PRD lines")

names1d = []
for mu, _ in RAYS["1d_nofield"]:
    names1d.append("spectrum_%.2f" % float(mu))
dc, dt = case_pair("1d_nofield", "1d_nofield", rays=True)
h = check_case("1d_nofield", dc, dt, "1d_nofield", expect_rays=names1d)
ck.check(not h.atmos.stokes and not hasattr(h.atmos, "B"), "1d_nofield: the case has no magnetic field")

names2d = []
for mu, _ in RAYS["2d"]:
    mux, muz = mu.split()
    names2d.append("spectrum_%.2f_%.2f" % (float(mux), float(muz)))
dc, dt = case_pair("2d", "2d", rays=True)
h = check_case("2d", dc, dt, "2d", expect_rays=names2d)
# the order of the run comes from the configuration: with the entries reversed the rays come reversed
with rhanalyze.rhh5.open_h5(os.path.join(dt, "rays.h5")) as yf, rhanalyze.rhh5.open_h5(os.path.join(dt, "result.h5")) as rf:
    groups = {k: yf[k] for k in yf if hasattr(yf[k], "keys") and "I" in yf[k]}
    cfg = rhanalyze.rhh5.run_config(rf)
    ck.check(cfg is not None and rhanalyze.rhh5.order_rays(groups, cfg) == names2d,
             "2d: rhh5.order_rays follows [[output.rays]] of the configuration (tomllib)", str(cfg is None))
    cfg["output"]["rays"] = cfg["output"]["rays"][::-1]
    ck.check(rhanalyze.rhh5.order_rays(groups, cfg) == names2d[::-1], "2d: with the entries reversed the rays are reversed")
    ck.check(rhanalyze.rhh5.order_rays(groups, None) == sorted(names2d), "2d: without a configuration the rays are sorted by name")
ck.check(h.Nray == 2, "2d: the HDF5 reader finds both rays, one with a negative mux", f"{h.Nray}")

dc, dt = case_pair("1d_co", "1d_co", co=True)
h = check_case("1d_co", dc, dt, "1d_co")
active = [m for m in h.atmos.molecules if m.Nv > 0]
ck.check([m.ID for m in active] == ["CO"] and hasattr(active[0], "nv") and hasattr(active[0], "EvJ"),
         "1d_co: the active molecule CO has EvJ, nv and nvstar")

dc, dt = case_pair("1d_fixed", "1d_fixed", atoms_edits=[("CaII.atom  ACTIVE  ZERO_RADIATION", "CaII_fixed.atom  ACTIVE  ZERO_RADIATION")])
h = check_case("1d_fixed", dc, dt, "1d_fixed")
ck.check(h.atoms[0].Nfixed > 0 and len(h.atoms[0].fixed) == h.atoms[0].Nfixed, "1d_fixed: the active atom has fixed transitions")

# H_6 active: hydrogenic continua, and an active atom that is not Ca II (two active atoms, ordered as their file names)
dc, dt = case_pair("1d_h6", "1d_h6", atoms_edits=[("H_6.atom  PASSIVE  LTE_POPULATIONS", "H_6.atom  ACTIVE  ZERO_RADIATION")])
h = check_case("1d_h6", dc, dt, "1d_h6", expect_active=("CA", "H"))
ck.check(any(t.shape == "HYDROGENIC" for o in h.atoms if o.atomID == "H" for t in o.transition),
         "1d_h6: the active hydrogen has hydrogenic continua")

if with_3d:
    dc, dt = case_pair("3d_run", "3d")
    h = check_case("3d", dc, dt, "3d_run")
    ck.check(h.geometry.type == "THREE_D_PLANE" and h.geometry.x.shape == (h.geometry.Nx,)
             and np.allclose(h.geometry.x, np.arange(h.geometry.Nx) * h.geometry.dx), "3d: geometry.x and y are the coordinates i*dx, j*dy")

# === the other checks ==============================================================================================

dt = dt or dc       # (the last case that ran: its directory)

# the TOML run has no XDR files: format='xdr' on it is an error, as is an unknown format
for what, fn in (("format='xdr' on a TOML run", lambda: rhanalyze.rhout(dt, format="xdr")),
                 ("format='bogus'", lambda: rhanalyze.rhout(dt, format="bogus"))):
    try:
        fn()
        ck.check(False, f"{what} is an error", "no error")
    except (FileNotFoundError, ValueError) as e:
        ck.check(True, f"{what} is an error ({type(e).__name__})")

# opacity.read of runs whose files lack what it reads (h5py-edited copies): errors that name the file and the key
for what, fname, group, key in (("the active-set opacity", "diagnostics.h5", "opacity", "output.opacity"),
                                ("J", "state.h5", "radiation", "output.j")):
    d = fresh_dir(work, "no_" + group, create=False)
    shutil.copytree(dt, d)
    with h5py.File(os.path.join(d, fname), "r+") as f:
        del f[group]
    o = rhanalyze.rhout(d)
    try:
        o.opacity.read(0, 0)
        ck.check(False, f"opacity.read without {what} is an error", "no error")
    except FileNotFoundError as e:
        ck.check(fname in str(e) and key in str(e), f"opacity.read without {what} is a FileNotFoundError that names {fname} and {key}", str(e))

# the names of the files: a result file that is not there, "none" for the optional ones, the files of another name
ndir = fresh_dir(work, "names", create=False)
shutil.copytree(dt, ndir)
os.rename(os.path.join(ndir, "diagnostics.h5"), os.path.join(ndir, "diag_other.h5"))
os.rename(os.path.join(ndir, "result.h5"), os.path.join(ndir, "res.h5"))
ck.check(rhanalyze.rhout(ndir, result_file="res.h5", diagnostics_file="diag_other.h5").format == "hdf5",
         "result_file= and diagnostics_file= name the files")
try:
    rhanalyze.rhout(ndir)
    ck.check(False, "format='auto' without result.h5 and without XDR files is an error", "no error")
except FileNotFoundError:
    ck.check(True, "format='auto' without result.h5 and without XDR files is an error (FileNotFoundError)")
try:
    rhanalyze.rhout(ndir, result_file="nothere.h5")
    ck.check(False, "a result_file that is not there is an error", "no error")
except FileNotFoundError:
    ck.check(True, "a result_file that is not there is an error (FileNotFoundError)")
o = rhanalyze.rhout(ndir, result_file="res.h5", diagnostics_file="none", rays_file="none")
try:
    rhanalyze.rhout(work.join("runs", "empty_dir_none"), result_file="none")
    ck.check(False, "format='auto' with result_file='none' and no XDR files is an error", "no error")
except FileNotFoundError as e:
    ck.check("input.out" in str(e) and "none" in str(e), "format='auto' with result_file='none' and no XDR files says what it looked for", str(e))
ck.check(not hasattr(o.opacity, "backgrflags") and not hasattr(o, "passive_atoms") and o.Nray == 0 and len(o.atoms) == len(h.atoms),
         "without diagnostics.h5 and rays.h5: no backgrflags, no passive_atoms, no rays; the atoms are there")
try:
    o.opacity.read(0, 0)
    ck.check(False, "opacity.read without diagnostics.h5 is an error", "no error")
except FileNotFoundError as e:
    ck.check("diagnostics.h5" in str(e), "opacity.read without diagnostics.h5 is a FileNotFoundError that names it", str(e))
o = rhanalyze.rhout(ndir, result_file="res.h5", state_file="none", diagnostics_file="none")
ck.check(len(o.atoms) == 0 and not hasattr(o.atmos, "molecules") and hasattr(o.atmos, "T"),
         "without state.h5: no atoms, no molecules; the atmosphere is there")

# h5py: the HDF5 path says what is missing
saved = sys.modules.get("h5py")
sys.modules["h5py"] = None      # (an import of h5py now raises ImportError)
try:
    rhanalyze.rhout(ndir, result_file="res.h5")
    ck.check(False, "the HDF5 path without h5py is an ImportError", "no error")
except ImportError as e:
    ck.check("h5py" in str(e), "the HDF5 path without h5py is an ImportError that names h5py", str(e))
finally:
    sys.modules["h5py"] = saved

print(f"rhanalyze_hdf5: {time.time() - t0:.1f} s")
ck.finish("rhanalyze_hdf5", work)
