#!/usr/bin/env python3
"""End-to-end test of rhanalyze reading the HDF5 files of a TOML run (Q-101).

usage: rhanalyze_hdf5.py --rh PATH [--src DIR] [--work DIR] [-v] [--with-3d]

For each case the keyword file and its TOML twin (tests/rhtest/tomlcases, the pairs that run_tests.py --via-toml
uses; the active-CO case is converted with `rh --convert`) are run, 3 iterations; the results of the pair are equal.
rhanalyze.rhout(format="xdr") reads the keyword run and rhout(format="auto") the TOML run. Every attribute
of the XDR objects must be on the HDF5 objects with the same type, shape, dtype kind and (exactly, np.array_equal) the
same values, but for an explicit list of exceptions (below, each with its reason). Cases:

  1d           1-D with a magnetic field (Stokes), PRD on Ca II H and K (the angle-averaged PRD), vacuum_to_air
  1d_nofield   1-D without a field, vacuum_to_air, two rays (ray mode; [[output.rays]])
  2d           2-D, vacuum_to_air, two rays, one with a negative mux
  1d_co        1-D without a field, CO active (a small line list): the populations nv and nvstar, EvJ
  3d           3-D (the smallest atmosphere): the axes of the 3-D arrays and x, y (two runs of about 50 s: only with --with-3d)

and, per case, opacity.read(waveno, rayno) of a few wavelengths (with and without an active set) and rays, on
both objects; format="auto" on the keyword run gives "xdr"; the XDR path works without h5py, and the HDF5 path
without it raises an ImportError that names h5py; the keywords result_file= ... diagnostics_file="none" and the
errors of a missing file.

Exit status 77 (ctest: skipped) when numpy or h5py is not installed. 0 = pass."""
import os
import shutil
import subprocess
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
from rhtest.check import Checker
from rhtest.cli import argv, parse
from rhtest.run import RAN, execute, fresh_dir
from rhtest.workdir import WorkDir

with_3d = "--with-3d" in sys.argv
sys.argv = [x for x in sys.argv if x != "--with-3d"]
a = parse(required=("rhf1d", "rhsc2d", "rhsc3d", "solveray1d", "solveray2d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
sys.path.insert(0, os.path.join(a.src, "python"))
sys.dont_write_bytecode = True

import rhanalyze  # noqa: E402

PROGRAM = {"1d": a.rhf1d, "1d_nofield": a.rhf1d, "1d_co": a.rhf1d, "1d_fixed": a.rhf1d, "1d_h6": a.rhf1d, "2d": a.rhsc2d, "3d_run": a.rhsc3d}
RAY_PROGRAM = {"1d": a.solveray1d, "1d_nofield": a.solveray1d, "1d_co": a.solveray1d, "2d": a.solveray2d}
# the rays of the cases: (direction as ray.input has it, the indices of the wavelengths of chi and S)
RAYS = {"1d_nofield": [("0.5", [10, 100]), ("0.8", [10, 100, 200])],
        "2d": [("-0.5 0.5", [10, 100]), ("0.3 0.9", [10, 100])]}

# --- What the HDF5 objects do not have, or have differently, with the reason ------------------------------------

# Attributes of the XDR objects that the HDF5 objects do not have: of the XDR format
NOT_IN_HDF5 = {
    ("inputs", "big_endian"),       # byte order of the XDR file (and of the field file): means nothing in HDF5
    ("geometry", "AngleSet"),       # the number of the angle set of the XDR file; the HDF5 files hold the angles
    ("opacity", "bg_recno"),        # the table of the records of background.dat: HDF5 stores by wavelength and ray
    ("opacity", "bg_bytes"),        # bytes per value in background.dat (4 or 8)
    ("opacity", "bg_etaexp"),       # the power of two of the emissivity records of background.dat
    ("opacity", "bg_layout"),       # the layout record of brs.out
    ("opacity", "as_recno"),        # the table of the records of opacity.out: HDF5 has diagnostics/opacity/record
}
# Attributes the HDF5 object has, but not with the value of the XDR object: the XDR path is wrong or incomplete
KNOWN_XDR_DEFECTS = {
    ("atoms", "fixed"),             # (D9) the XDR reader never fills atoms.fixed: the fixed transitions are in
                                    # transition only; the HDF5 reader also fills fixed (see the check below)
}
# Attributes that name a file or a directory, set by both readers, with the paths of the files each read: the
# presence is compared, not the value
BOOKKEEPING = {"filename", "fluxfile", "molfile", "rhdir"}
# The objects that opacity refers to: compared as the attributes of rhout
REFERENCES = {("opacity", "inputs"), ("opacity", "geometry"), ("opacity", "atmos"), ("opacity", "spectrum")}
# lambda0 of the transitions: the XDR file holds the air wavelengths that the C code computed (with vacuum_to_air),
# the HDF5 file the vacuum wavelengths, converted by the reader with the same formula (python and C doubles; no
# bit-for-bit promise: S1 of the design): compared with this relative tolerance
LAMBDA0_RTOL = 1e-13
# lists of objects that are matched by a key, not by position: the files do not hold the order of the run (the
# molecules of the XDR file are in the order of molecules.input, the HDF5 groups are by name)
KEYED = {"molecules": lambda m: m.ID}


class Comparison:
    """The attributes of an XDR object against those of the HDF5 object, recursively; the differences in problems."""

    def __init__(self):
        self.problems = []
        self.n = 0
        self.max_lambda0 = 0.0      # the largest relative difference of the lambda0 compared

    def fail(self, path, text):
        self.problems.append(f"{path}: {text}")

    def value(self, path, x, h, loose=False):
        """x (XDR) and h (HDF5) are equal: same type, shape, dtype kind, values"""
        self.n += 1
        if isinstance(x, np.ndarray):
            if not isinstance(h, np.ndarray):
                return self.fail(path, f"an array, but {type(h).__name__}")
            if x.shape != h.shape or x.dtype.kind != h.dtype.kind:
                return self.fail(path, f"{x.dtype}{x.shape} against {h.dtype}{h.shape}")
            if not np.array_equal(x, h):
                return self.fail(path, f"values differ, largest |difference| {np.max(np.abs(x - h)):.3e}")
        elif isinstance(x, (list, tuple)):
            if not isinstance(h, (list, tuple)) or len(x) != len(h):
                return self.fail(path, f"a list of {len(x)}, but {type(h).__name__} {len(h) if hasattr(h, '__len__') else ''}")
            for k, (xi, hi) in enumerate(zip(x, h)):
                self.value(f"{path}[{k}]", xi, hi, loose)
        elif isinstance(x, dict):
            if not isinstance(h, dict) or sorted(x) != sorted(h):
                return self.fail(path, f"keys {sorted(x)} against {sorted(h) if isinstance(h, dict) else type(h).__name__}")
            for k in x:
                self.value(f"{path}[{k}]", x[k], h[k], loose)
        elif isinstance(x, (bool, int, float, str)) or x is None:
            if type(x) is not type(h):
                return self.fail(path, f"{type(x).__name__} {x!r} against {type(h).__name__} {h!r}")
            if loose and isinstance(x, float):
                rel = abs(x - h) / abs(x) if x != 0 else abs(h)
                self.max_lambda0 = max(self.max_lambda0, rel)
                if not np.allclose(x, h, rtol=LAMBDA0_RTOL, atol=0):
                    return self.fail(path, f"{x!r} against {h!r}")
            elif x != h:
                return self.fail(path, f"{x!r} against {h!r}")
        elif hasattr(x, "__dict__"):
            self.obj(path, x, h)
        else:
            return self.fail(path, f"unknown type {type(x).__name__}")

    def obj(self, path, x, h):
        """every attribute of the XDR object x is on h and equal, but for the lists above"""
        kind = type(x).__name__
        if type(h).__name__ != kind:
            return self.fail(path, f"object {kind} against {type(h).__name__}")
        for key, xv in vars(x).items():
            if (kind, key) in NOT_IN_HDF5 or (kind, key) in KNOWN_XDR_DEFECTS or (kind, key) in REFERENCES:
                continue
            if not hasattr(h, key):
                self.fail(f"{path}.{key}", "not on the HDF5 object")
                continue
            if key in BOOKKEEPING:
                self.n += 1
                continue
            hv = getattr(h, key)
            if key in KEYED and isinstance(xv, list) and isinstance(hv, list):
                self.keyed(f"{path}.{key}", xv, hv, KEYED[key])
            else:
                self.value(f"{path}.{key}", xv, hv, loose=(key == "lambda0"))

    def keyed(self, path, xs, hs, key):
        """lists of objects matched by key: the same keys, each pair equal"""
        by = {key(o): o for o in hs}
        if sorted(key(o) for o in xs) != sorted(by):
            return self.fail(path, f"{sorted(key(o) for o in xs)} against {sorted(by)}")
        for o in xs:
            self.obj(f"{path}[{key(o)}]", o, by[key(o)])


def compare_runs(label, x, h):
    """rhout x of the XDR files against h of the HDF5 files"""
    c = Comparison()
    for part in ("inputs", "geometry", "atmos", "spectrum"):
        c.obj(f"{label}.{part}", getattr(x, part), getattr(h, part))

    # atoms: the active atoms, matched by ID (both lists are in the order of the IDs; the XDR one by file name)
    c.keyed(f"{label}.atoms", x.atoms, h.atoms, lambda o: o.atomID)
    c.value(f"{label}.Natom", x.Natom, h.Natom)
    for xa in x.atoms:
        # (D9) fixed: the XDR reader leaves atoms.fixed empty and has the fixed transitions in transition after the
        # lines and the continua; the HDF5 reader's fixed list is compared with those of the XDR side
        ha = [o for o in h.atoms if o.atomID == xa.atomID][0]
        c.value(f"{label}.atoms[{xa.atomID}].fixed", xa.transition[xa.Nline + xa.Ncont:], ha.fixed)
        c.value(f"{label}.atoms[{xa.atomID}].fixed (the XDR fixed list is empty, D9)", [], xa.fixed)
    c.value(f"{label}.molecule order", [m.ID for m in x.atmos.molecules], [m.ID for m in h.atmos.molecules])
    common = [os.path.basename(r.filename) for r in x.rays]
    c.value(f"{label}.ray order of those the XDR glob finds", common, [o.name for o in h.rays if o.name in common])

    # rays: those the XDR glob finds (D9: spectrum_?.??* misses the names with a negative mu, as
    # spectrum_-0.50_0.50), matched by file name; the HDF5 side holds all of them
    c.keyed(f"{label}.rays", x.rays, [o for o in h.rays if o.name in {os.path.basename(r.filename) for r in x.rays}],
            lambda o: getattr(o, "name", None) or os.path.basename(o.filename))
    c.value(f"{label}.Nray (the XDR glob finds the rays it can)", x.Nray, len([o for o in h.rays if o.name in {
        os.path.basename(r.filename) for r in x.rays}]))

    # the opacity object: the flags of the wavelengths
    c.obj(f"{label}.opacity", x.opacity, h.opacity)
    return c


def run(label, case, front, edits=(), variant=None):
    d = tomlcases.setup(work, label, case, front, edits=edits, variant=variant)
    r = execute(PROGRAM[case], d, args=("-i", tomlcases.input_name(front)), timeout=900)
    ck.check(r.returncode in RAN, f"{label}: the run completes", f"(status {r.returncode})\n{r.tail(15)}")
    return d


def keyword_rays(label, case, d):
    """Ray mode of the keyword run in d, one run per direction (the files spectrum_<mu...>, as XDR rays)"""
    # ray mode starts from the populations and J of the run
    path = os.path.join(d, "keyword.input")
    with open(path) as f:
        text = f.read()
    assert text.count("STARTING_J = NEW_J") == 1
    with open(path, "w") as f:
        f.write(text.replace("STARTING_J = NEW_J", "STARTING_J = OLD_J"))
    path = os.path.join(d, "atoms.input")
    with open(path) as f:
        text = f.read()
    old = "CaII.atom  ACTIVE  ZERO_RADIATION"
    assert text.count(old) == 1
    with open(path, "w") as f:
        f.write(text.replace(old, "CaII.atom  ACTIVE  OLD_POPULATIONS  pops.CA.out"))
    for mu, waves in RAYS[case]:
        with open(os.path.join(d, "ray.input"), "w") as f:
            f.write("%s\n%d\n%s\n" % (mu, len(waves), " ".join(map(str, waves))))
        r = execute(RAY_PROGRAM[case], d, args=("-i", "keyword.input"), log="ray.log")
        ck.check(r.returncode == 0, f"{label}: the ray {mu} (keyword run) completes", f"(status {r.returncode})\n{r.tail(10)}")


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
    """The keyword run and its TOML twin; their directories. With co (an active CO) or atoms_edits (changes of
    atoms.input) the base is the 1-D case without a field, and the TOML twin is the conversion of the keyword file
    (`rh --convert`)"""
    t0 = time.time()
    if co or atoms_edits:
        def keyword_dir(name):
            d = tomlcases.setup(work, f"{label}_{name}", "1d_nofield", "legacy")
            if co:
                co_active_edit(d)
            edit_atoms(d, atoms_edits)
            return d
        dk = keyword_dir("kw")
        r = execute(PROGRAM[case], dk, args=("-i", "keyword.input"), timeout=900)
        ck.check(r.returncode in RAN, f"{label}: the keyword run completes", f"(status {r.returncode})\n{r.tail(15)}")
        dt = keyword_dir("toml")  # (the files of the same run)
        with open(os.path.join(dt, "converted.toml"), "wb") as out, open(os.path.join(dt, "convert.log"), "wb") as err:
            rc = subprocess.call(argv(PROGRAM[case], "--convert"), cwd=dt, stdout=out, stderr=err)
        ck.check(rc == 0, f"{label}: rh --convert of the keyword file", f"(status {rc})")
        r = execute(PROGRAM[case], dt, args=("-i", "converted.toml"), timeout=900)
        ck.check(r.returncode in RAN, f"{label}: the TOML run completes", f"(status {r.returncode})\n{r.tail(15)}")
    else:
        dk = run(f"{label}_kw", case, "legacy")
        if rays:
            keyword_rays(label, case, dk)
        dt = run(f"{label}_toml", case, "toml", edits=(toml_rays(case),) if rays else ())
    print(f"{label}: both runs: {time.time() - t0:.1f} s")
    return dk, dt


def check_opacity(label, x, h, waves_rays):
    """opacity.read of a few wavelengths and rays on both objects, equal; the flat records of the XDR
    object against the HDF5 ones, shaped in space like the other arrays (the XDR reshape is discarded, D9:
    the XDR arrays are flat, in the order of the file, z outermost; the HDF5 ones are [Nx, Nz], so they are flattened
    with order="F" to compare)"""
    names = ("chi_as", "eta_as", "chi_c", "eta_c", "scatt", "J")
    seen = set()
    for waveno, rayno in waves_rays:
        x.opacity.read(waveno, rayno)
        h.opacity.read(waveno, rayno)
        for name in names:
            ck.check(hasattr(x.opacity, name) == hasattr(h.opacity, name), f"{label}: opacity.read({waveno}, {rayno}): {name} is set on both")
            if not hasattr(x.opacity, name):
                continue
            xv, hv = getattr(x.opacity, name), getattr(h.opacity, name)
            ck.check(np.ravel(hv, order="F").shape == xv.shape,
                     f"{label}: opacity.read({waveno}, {rayno}): {name} has {xv.size} values", f"{hv.shape} against {xv.shape}")
            equal = np.array_equal(np.ravel(hv, order="F"), xv) and hv.dtype.kind == xv.dtype.kind
            ck.check(equal, f"{label}: opacity.read({waveno}, {rayno}): {name} is that of the XDR files, exactly",
                     "largest |difference| %.3e, relative %.3e" % (np.max(np.abs(np.ravel(hv, order='F') - xv)),
                                                                   np.max(np.abs(np.ravel(hv, order='F') - xv) / np.maximum(np.abs(xv), 1e-300))))
            seen.add(name)
        # the methods that use them
        x.opacity.Source()
        h.opacity.Source()
        ck.check(np.array_equal(np.ravel(h.opacity.S, order="F"), x.opacity.S),
                 f"{label}: opacity.read({waveno}, {rayno}): Source() is that of the XDR files")
        x.opacity.Planck()
        h.opacity.Planck()
        ck.check(np.array_equal(h.opacity.Bp, x.opacity.Bp), f"{label}: opacity.read({waveno}, {rayno}): Planck() is that of the XDR files")
    return seen


def wavelengths_for_opacity(x):
    """Wavelengths that have an active set, one without, and the last; with rays 0 and 1 (the XDR table as_recno decides)"""
    rec = x.opacity.as_recno
    Nrays = x.geometry.Nrays
    per_ray = len(rec) == x.spectrum.Nspect * Nrays and Nrays > 1
    picks = []
    for w in range(x.spectrum.Nspect):
        r = rec[w * Nrays] if per_ray else rec[w]
        if r != -1:
            picks.append(w)
    nowave = [w for w in range(x.spectrum.Nspect) if (rec[w * Nrays] if per_ray else rec[w]) == -1]
    chosen = [picks[0], picks[len(picks) // 2], picks[-1]] + nowave[:1] + [x.spectrum.Nspect - 1]
    pairs = []
    cycle = sorted({0, min(1, Nrays - 1), Nrays // 2, Nrays - 1})      # first, second, a middle and the last ray
    for k, w in enumerate(chosen):
        pairs.append((w, cycle[k % len(cycle)]))
    return pairs


def check_case(label, dk, dt, case, expect_rays=None, expect_active=("CA",)):
    x = rhanalyze.rhout(dk, format="xdr")
    h = rhanalyze.rhout(dt)
    ck.check(x.format == "xdr" and h.format == "hdf5", f"{label}: format of the keyword run is xdr and of the TOML run hdf5 (auto)")
    ck.check(rhanalyze.rhout(dk).format == "xdr", f"{label}: format='auto' on the keyword run is xdr")
    c = compare_runs(label, x, h)
    ck.check(not c.problems, f"{label}: the HDF5 objects have every attribute of the XDR objects, with the same values "
             f"({c.n} comparisons)", "\n  " + "\n  ".join(c.problems[:25]))
    print(f"{label}: {c.n} attribute comparisons, {len(c.problems)} differences; "
          f"largest relative difference of lambda0 (air) {c.max_lambda0:.3e}")
    ck.check(sorted(o.atomID for o in h.atoms) == sorted(expect_active), f"{label}: the active atoms are {expect_active}",
             str([o.atomID for o in h.atoms]))
    ck.check(hasattr(h, "passive_atoms") and "H" in [o.atomID for o in h.passive_atoms]
             and all(o.active == (o.atomID in expect_active) for o in h.passive_atoms),
             f"{label}: passive_atoms has hydrogen and the other atoms, with their active flags (hydrogen is always there)")
    ck.check(h.provenance["root"]["rh_file"] == "result" and "config_toml" in h.provenance["provenance"],
             f"{label}: provenance has the root attributes and the configuration")
    if expect_rays is not None:
        names = sorted(o.name for o in h.rays)
        ck.check(names == expect_rays, f"{label}: the HDF5 object has the rays {expect_rays}, in the order of the run (the XDR glob finds {[os.path.basename(o.filename) for o in x.rays]})", str(names))
    # the wavelengths: air with vacuum_to_air, and the vacuum ones too
    ck.check(h.spectrum.vacuum_to_air == x.spectrum.vacuum_to_air
             and (np.any(h.spectrum.waves_vacuum > h.spectrum.waves) if h.spectrum.vacuum_to_air
                  else np.array_equal(h.spectrum.waves_vacuum, h.spectrum.waves)),
             f"{label}: spectrum.waves_vacuum is set (above the air wavelengths with vacuum_to_air)")
    seen = check_opacity(label, x, h, wavelengths_for_opacity(x))
    ck.check(seen == {"chi_as", "eta_as", "chi_c", "eta_c", "scatt", "J"}, f"{label}: opacity.read set {sorted(seen)}")
    return x, h


# === the cases =====================================================================================================

t0 = time.time()

dk, dt = case_pair("1d", "1d")
x, h = check_case("1d", dk, dt, "1d")
ck.check(x.atmos.stokes and h.atmos.stokes and hasattr(h.atmos, "B"), "1d: the case has a magnetic field")
ck.check(x.spectrum.vacuum_to_air == 1, "1d: the case has vacuum_to_air")
ck.check(any(t.shape == "PRD" for t in h.atoms[0].transition), "1d: the case has PRD lines")

names1d = []
for mu, _ in RAYS["1d_nofield"]:
    names1d.append("spectrum_%.2f" % float(mu))
dk, dt = case_pair("1d_nofield", "1d_nofield", rays=True)
x, h = check_case("1d_nofield", dk, dt, "1d_nofield", expect_rays=names1d)
ck.check(not x.atmos.stokes and not h.atmos.stokes and not hasattr(h.atmos, "B"), "1d_nofield: the case has no magnetic field")
ck.check(len(x.rays) == 2 and all(r.Nopac > 0 for r in x.rays), "1d_nofield: the XDR glob finds the two rays, with opac")

names2d = []
for mu, _ in RAYS["2d"]:
    mux, muz = mu.split()
    names2d.append("spectrum_%.2f_%.2f" % (float(mux), float(muz)))
dk, dt = case_pair("2d", "2d", rays=True)
x, h = check_case("2d", dk, dt, "2d", expect_rays=names2d)
# (D9) the XDR glob spectrum_?.??* misses spectrum_-0.50_0.50: it finds one of the two rays of the 2-D case
# the order of the run comes from the configuration: with the entries reversed the rays come reversed
with rhanalyze.rhh5.open_h5(os.path.join(dt, "rays.h5")) as yf, rhanalyze.rhh5.open_h5(os.path.join(dt, "result.h5")) as rf:
    groups = {k: yf[k] for k in yf if hasattr(yf[k], "keys") and "I" in yf[k]}
    cfg = rhanalyze.rhh5.run_config(rf)
    ck.check(cfg is not None and rhanalyze.rhh5.order_rays(groups, cfg) == names2d,
             "2d: rhh5.order_rays follows [[output.rays]] of the configuration (tomllib)", str(cfg is None))
    cfg["output"]["rays"] = cfg["output"]["rays"][::-1]
    ck.check(rhanalyze.rhh5.order_rays(groups, cfg) == names2d[::-1], "2d: with the entries reversed the rays are reversed")
    ck.check(rhanalyze.rhh5.order_rays(groups, None) == sorted(names2d), "2d: without a configuration the rays are sorted by name")
ck.check(len(x.rays) == 1 and h.Nray == 2, "2d: the XDR glob finds one of the two rays (D9), the HDF5 reader both",
         f"{len(x.rays)} and {h.Nray}")

dk, dt = case_pair("1d_co", "1d_co", co=True)
x, h = check_case("1d_co", dk, dt, "1d_co")
active = [m for m in h.atmos.molecules if m.Nv > 0]
ck.check([m.ID for m in active] == ["CO"] and hasattr(active[0], "nv") and hasattr(active[0], "EvJ"),
         "1d_co: the active molecule CO has EvJ, nv and nvstar")

dk, dt = case_pair("1d_fixed", "1d_fixed", atoms_edits=[("CaII.atom  ACTIVE  ZERO_RADIATION", "CaII_fixed.atom  ACTIVE  ZERO_RADIATION")])
x, h = check_case("1d_fixed", dk, dt, "1d_fixed")
ck.check(x.atoms[0].Nfixed > 0 and h.atoms[0].Nfixed == x.atoms[0].Nfixed and len(h.atoms[0].fixed) == h.atoms[0].Nfixed,
         "1d_fixed: the active atom has fixed transitions")

# H_6 active: hydrogenic continua, and an active atom that is not Ca II (two active atoms, ordered as their file names)
dk, dt = case_pair("1d_h6", "1d_h6", atoms_edits=[("H_6.atom  PASSIVE  LTE_POPULATIONS", "H_6.atom  ACTIVE  ZERO_RADIATION")])
x, h = check_case("1d_h6", dk, dt, "1d_h6", expect_active=("CA", "H"))
ck.check(any(t.shape == "HYDROGENIC" for o in h.atoms if o.atomID == "H" for t in o.transition),
         "1d_h6: the active hydrogen has hydrogenic continua")

if with_3d:
    dk, dt = case_pair("3d_run", "3d")
    x, h = check_case("3d", dk, dt, "3d_run")
    ck.check(h.geometry.type == "THREE_D_PLANE" and h.geometry.x.shape == (h.geometry.Nx,)
             and np.allclose(h.geometry.x, np.arange(h.geometry.Nx) * h.geometry.dx), "3d: geometry.x and y are the coordinates i*dx, j*dy")

# === the other checks ==============================================================================================

# a keyword run has no HDF5 files, and the TOML run no XDR files: format='hdf5' / 'xdr' on the other are errors
for what, fn in (("format='hdf5' on a keyword run", lambda: rhanalyze.rhout(dk, format="hdf5")),
                 ("format='xdr' on a TOML run", lambda: rhanalyze.rhout(dt, format="xdr")),
                 ("format='bogus'", lambda: rhanalyze.rhout(dk, format="bogus"))):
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

# h5py: the XDR path needs none, the HDF5 path says what is missing
saved = sys.modules.get("h5py")
sys.modules["h5py"] = None      # (an import of h5py now raises ImportError)
try:
    rhanalyze.rhout(dk, format="xdr")
    ck.check(True, "the XDR path works without h5py")
except ImportError as e:
    ck.check(False, "the XDR path works without h5py", str(e))
try:
    rhanalyze.rhout(ndir, result_file="res.h5")
    ck.check(False, "the HDF5 path without h5py is an ImportError", "no error")
except ImportError as e:
    ck.check("h5py" in str(e), "the HDF5 path without h5py is an ImportError that names h5py", str(e))
finally:
    sys.modules["h5py"] = saved

print(f"rhanalyze_hdf5: {time.time() - t0:.1f} s")
ck.finish("rhanalyze_hdf5", work)
