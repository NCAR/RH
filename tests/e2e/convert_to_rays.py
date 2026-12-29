#!/usr/bin/env python3
"""End-to-end test of the ray file that rh-convert --to-state writes from the ray files of ray mode (Q-110, Q-120).

usage: convert_to_rays.py --rh PATH [--rhconvert PATH] [--src DIR] [--work DIR] [-v]

A keyword run of ray mode (after a main run) leaves one XDR file per ray, spectrum_<mu...>: the direction, I, chi and S at
the wavelengths asked for, and Q, U and V with a field. rh no longer reads keyword files or writes XDR files (Q-122): the
files of the main runs and of the ray runs are checked-in fixtures (tests/fixtures/keyword_runs/<case> and <case>_rays,
made by tests/fixtures/make_keyword_fixtures.py). `rh-convert --geometry=... -i keyword.input --to-state=cs.h5` writes
converted_rays.h5 (in the directory of cs.h5) with a group per file, the layout of the rays.h5 of a TOML run
(docs/OUTPUT.md). For the 1-D case with a field, the one without, the 2-D case (a ray with a negative mux) and the 3-D one
(the main runs of all but the first have no J.dat, to be small: no state file, the results and the rays only):
 1. the conversion exits 0, writes cs.h5 (with J.dat), converted_result.h5 and converted_rays.h5 and nothing else, and
    leaves the files of the old run as they were (size, mtime);
 2. every group of converted_rays.h5 is the ray file, bit for bit: the file is decoded here (numpy, big-endian doubles,
    its own layout) and compared with the direction (mux, muy, muz), I, wave_index, chi, S, and Q, U, V where there is a
    field; an ASCII table (.asc) next to a ray file is left out;
 3. every group is, bit for bit, the group of the rays.h5 that the TOML run of the same ray writes (rh-convert --mode=ray of
    the keyword file, restart from cs.h5, or from the state.h5 of a TOML run of the main case when there is no J.dat, the
    stores in memory), with rhtest.h5cmp.diff_group (the coordinates at the root too);
 4. rhanalyze reads converted_rays.h5 (rays_file=) into the same rays as the XDR files (format="xdr");
 5. the provenance: /provenance@converted_from = "keyword run", @inputs_vouched = 0, the name, size and SHA-256 of every
    ray file and its check in /provenance/converted of the three files;
 6. no ray file: no converted_rays.h5.
Refusals (1-D, field; status 70, a message, no file written): a ray file of the other size (cut; one of the model without a
field), a direction that is none, a wavelength index outside the grid; they are not forced. A ray file whose name is not
that of its direction is refused and with --force converted, the file recording it (forced = 1, the check says failed, forced).

Python 3 standard library only (h5py and numpy for the comparison: without them the test is skipped, status 0).
Exit status 0 = pass.
"""
import hashlib
import math
import os
import shutil
import struct
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import fixtures, h5cmp, tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.fixtures import FIXTURES
from rhtest.run import EXIT_FATAL, RAN, execute
from rhtest.workdir import WorkDir

try:
    import h5py
    import numpy as np
except ImportError:
    print("convert_to_rays: h5py or numpy missing: skipped")
    sys.exit(0)

a = parse(required=("rhf1d", "rhsc2d", "rhsc3d"), verbose=True)
if not a.rhconvert:
    sys.exit("no rh-convert next to rh (give --rhconvert)")
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
sys.path.insert(0, os.path.join(a.src, "python"))
sys.dont_write_bytecode = True

import rhanalyze  # noqa: E402

PEAK_RTOL = 1e-6   # (B-150; was 1e-9, from the fixtures' gcc build to icx: macOS/arm64 clang differs by up to 5e-8 of the peak)


def _close(a, g, b, name):
    """The dataset named by a line of h5cmp.diff_group (in the group g, or at the top of the file: depth, lambda)
    equals that of the other file to PEAK_RTOL of its peak."""
    import h5py
    key = name.split()[0].lstrip("/")
    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        def find(f):
            if key in f[g]:
                return f[g][key][()]
            return f[key][()] if key in f and isinstance(f[key], h5py.Dataset) else None
        x, y = find(fa), find(fb)
    if x is None or y is None or getattr(x, "shape", None) != getattr(y, "shape", None) or x.dtype.kind != "f":
        return False
    return float(abs(x - y).max()) <= PEAK_RTOL * max(float(abs(x).max()), 1e-300)


# the cases: name, fixture (and case of tomlcases), program (for the TOML runs), the rays (ray.input, name of the group)
CASES = (("1d field", "1d", a.rhf1d, fixtures.RAYS["1d"]),
         ("1d no field", "1d_nofield", a.rhf1d, fixtures.RAYS["1d_nofield"]),
         ("2d", "2d", a.rhsc2d, fixtures.RAYS["2d"]),
         ("3d", "3d_run", a.rhsc3d, fixtures.RAYS["3d_run"]))


def prog(program, d, *args):
    """rh-convert with the geometry of program (a cli.Prog)"""
    r = subprocess.run([a.rhconvert, "--geometry=" + tomlcases.geometry(FIXTURE_CASE[program.geom]), *args], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, timeout=900)
    r.log = " ".join(r.stderr.split())[-900:]
    return r


FIXTURE_CASE = {"1d": "1d", "2d": "2d", "3d": "3d_run"}


def to_state(program, d, *extra, name="cs.h5"):
    return prog(program, d, "-i", "keyword.input", "--to-state=" + name, *extra)


def copy_of(first, name):
    d = os.path.join(os.path.dirname(first), name)
    shutil.copytree(first, d, copy_function=shutil.copy2)
    return d


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def snapshot(d):
    return {f: (os.stat(os.path.join(d, f)).st_size, os.stat(os.path.join(d, f)).st_mtime_ns)
            for f in os.listdir(d) if os.path.isfile(os.path.join(d, f))}


def attrs(path, group):
    with h5py.File(path, "r") as h:
        return {k: (v.decode() if isinstance(v, bytes) else v) for k, v in h[group].attrs.items()}


def poke(path, offset, data):
    with open(path, "r+b") as f:
        f.seek(offset)
        f.write(data)


def decode(path, nh, nspect, ncol, nspace, pol):
    """The ray file as writeRay (program/ray.c) wrote it: big-endian XDR. {header, I, la, chi, S, Q, U, V}"""
    raw = open(path, "rb").read()
    ndata = nspect * ncol
    f8 = np.dtype(">f8")
    out = {"header": np.frombuffer(raw, f8, nh, 0), "I": np.frombuffer(raw, f8, ndata, 8 * nh)}
    off = 8 * nh + 8 * ndata
    n = struct.unpack(">i", raw[off:off + 4])[0]
    off += 4
    la, chi, S = [], [], []
    for _ in range(n):
        la.append(struct.unpack(">i", raw[off:off + 4])[0])
        chi.append(np.frombuffer(raw, f8, nspace, off + 4))
        S.append(np.frombuffer(raw, f8, nspace, off + 4 + 8 * nspace))
        off += 4 + 16 * nspace
    out.update(la=np.array(la, dtype=np.int32), chi=np.array(chi).reshape(n, nspace), S=np.array(S).reshape(n, nspace))
    if pol:
        for k in "QUV":
            out[k] = np.frombuffer(raw, f8, ndata, off)
            off += 8 * ndata
    assert off == len(raw), (path, off, len(raw))
    return out


def same(x, y):
    return x.shape == y.shape and np.array_equal(np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64))


def check_groups(label, d, names, geom, toml_dirs=None):
    """The groups of d/converted_rays.h5 against the XDR files of d (and against the rays.h5 of the TOML runs in toml_dirs)"""
    path = os.path.join(d, "converted_rays.h5")
    with h5py.File(os.path.join(d, "converted_result.h5"), "r") as h:
        nspace = int(np.prod(h["atmosphere/T"].shape))
        nspect = h["lambda"].shape[0]
    with h5py.File(path, "r") as h:
        pol = "Q" in h[names[0]]
        groups = sorted(k for k in h if "I" in h[k])
        ck.check(groups == sorted(names), f"{label}: converted_rays.h5 has the groups of the ray files", str(groups))
        for g in names:
            if g not in h:
                continue
            I = h[g]["I"][()]
            ncol = I.size // nspect
            nh = 1 if geom == "1d" else 2  # (2-D: mux, muz; 3-D: mux, muy)
            x = decode(os.path.join(d, g), nh, nspect, ncol, nspace, "Q" in h[g])
            ok = same(I.reshape(-1), x["I"])
            ok &= (h[g]["I"].shape[0] == nspect)
            if len(x["la"]):
                ok &= np.array_equal(h[g]["wave_index"][()], x["la"]) and same(h[g]["chi"][()].reshape(len(x["la"]), -1), x["chi"]) and same(h[g]["S"][()].reshape(len(x["la"]), -1), x["S"])
            else:
                ok &= "wave_index" not in h[g] and "chi" not in h[g] and "S" not in h[g]
            for k in "QUV":
                ok &= (k in h[g]) == ("Q" in x) and ("Q" not in x or same(h[g][k][()].reshape(-1), x[k]))
            ck.check(ok, f"{label}: {g} is the ray file, bit for bit (I, wave_index, chi, S" + (", Q, U, V)" if pol else ")"))
            at = {k: float(v) for k, v in h[g].attrs.items()}
            if geom == "1d":
                want = (math.sqrt(1.0 - x["header"][0] ** 2), 0.0, x["header"][0])
            elif geom == "2d":
                want = (x["header"][0], math.sqrt(max(0.0, 1.0 - x["header"][0] ** 2 - x["header"][1] ** 2)), x["header"][1])
            else:
                want = (x["header"][0], x["header"][1], math.sqrt(1.0 - x["header"][0] ** 2 - x["header"][1] ** 2))
            ck.check(abs(at["mux"] - want[0]) < 1e-15 and abs(at["muy"] - want[1]) < 1e-15 and abs(at["muz"] - want[2]) < 1e-15,
                     f"{label}: {g}@mux, @muy, @muz are the direction of the head of the file", str(at))
            given = {"1d": (at["muz"],), "2d": (at["mux"], at["muz"]), "3d": (at["mux"], at["muy"])}[geom]
            ck.check(tuple(x["header"]) == given, f"{label}: {g}: the cosines of the head are in the attributes unchanged")
    if toml_dirs:
        for g, t in toml_dirs.items():
            # (the dimensions wave_<other ray> of the other rays of the file are not in the file of a single ray)
            diff = [x for x in h5cmp.diff_group(path, g, os.path.join(t, "rays.h5"), g) if not x.startswith("/wave_")]
            if diff:
                # (the fixtures were made by a gcc build; another compiler (icx: FMA contraction) differs in the last
                # bits of the solution: then to PEAK_RTOL of the peak)
                diff = [x for x in diff if not _close(path, g, os.path.join(t, "rays.h5"), x)]
            ck.check(diff == [], f"{label}: {g} is the group of the rays.h5 of the TOML run of the ray (bit for bit, or to 1e-6 of the peak where the machine differs from the one of the fixtures')", str(diff))


def toml_runs(label, program, d, rays, main):
    """The TOML run of each ray of d (ray mode of the converted keyword file, restart from cs.h5): {group: directory}.
    Without cs.h5 in d (no J.dat in the fixture) the state file is that of the TOML run of the main case (the fixture
    main, whose keyword inputs rh-convert converts)."""
    out = {}
    if not os.path.exists(os.path.join(d, "cs.h5")):
        m = tomlcases.setup(work, "main_" + main, FIXTURES[main]["case"], "legacy", variant=fixtures.variant(main))
        r = execute(program, m)     # (no -i: converts keyword.input and runs run.toml)
        ck.check(r.returncode in RAN and os.path.exists(os.path.join(m, "state.h5")), f"{label}: the TOML run of the main case",
                 f"(status {r.returncode})\n{r.tail(10)}")
        shutil.copy(os.path.join(m, "state.h5"), os.path.join(d, "cs.h5"))
    for k, (text, g) in enumerate(rays):
        with open(os.path.join(d, "ray.input"), "w") as f:
            f.write(text)
        r = prog(program, d, "--mode=ray", "-i", "keyword.input")
        ck.check(r.returncode == 0, f"{label}: rh-convert --mode=ray of {g}", r.log[-300:])
        t = r.stdout
        for old, new in (('[restart]\nstate_file = "state.h5"', '[restart]\nstate_file = "cs.h5"'),
                         ('[storage.background]\nstore = "file"\nfile = "background.dat"\n' + ("reuse = false\n" if "reuse = false" in t else ""),
                          '[storage.background]\nstore = "memory"\n'),
                         ('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "memory"'),
                         ('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"'),
                         ("[output]\n", f'[output]\ndir = "toml_{k}"\n')):
            if "[storage." in old and old not in t:
                # (a 2-D or 3-D conversion has the memory stores already, Q-160; the three of the 1-D one are files)
                assert 'geometry = "plane_1d"' not in t and new.split("\n")[0] in t and 'store = "memory"' in t, (old, t[:200])
                continue
            assert t.count(old) == 1, (old, t[:200])
            t = t.replace(old, new)
        os.makedirs(os.path.join(d, f"toml_{k}"), exist_ok=True)
        with open(os.path.join(d, f"ray_{k}.toml"), "w") as f:
            f.write(t)
        r = execute(program, d, args=("-i", f"ray_{k}.toml"), log=f"toml_{k}.log")
        ck.check(r.ran and os.path.exists(os.path.join(d, f"toml_{k}", "rays.h5")), f"{label}: the TOML ray run of {g}", r.tail(10))
        out[g] = os.path.join(d, f"toml_{k}")
    return out


first_1d = None
for label, case, program, rays in CASES:
    geom = {"1": "1d", "2": "2d", "3": "3d"}[case[0]]
    first = fixtures.make_dir(work, "first_" + case, case, a.src)   # the main run, without the ray files
    ck.check(os.path.exists(os.path.join(first, "spectrum.out")), f"{label}: the fixture has the files of the main run")
    norays = copy_of(first, "norays_" + case)
    # ray mode restarts the populations of the active atom
    with open(os.path.join(first, "atoms.input")) as f:
        text = f.read()
    assert text.count("ZERO_RADIATION") == 1
    with open(os.path.join(first, "atoms.input"), "w") as f:
        f.write(text.replace("ZERO_RADIATION", "OLD_POPULATIONS  pops.CA.out"))
    with open(os.path.join(first, "ray.input"), "w") as f:
        f.write(rays[-1][0])
    # the ray files of the ray runs of the keyword runs (the fixture <case>_rays)
    names = fixtures.copy_fixture(a.src, case + "_rays", first)
    ck.check(names == sorted(g for _, g in rays), f"{label}: the fixture has the ray files", str(names))

    # --- 1. the conversion
    d = copy_of(first, "conv_" + case)
    before = snapshot(d)
    r = to_state(program, d)
    ck.check(r.returncode == 0, f"{label}: --to-state exits 0", f"(status {r.returncode})\n{r.log[-400:]}")
    ck.check("converted_rays.h5" in r.log, f"{label}: the message names converted_rays.h5", r.log[-300:])
    after = snapshot(d)
    state = ["cs.h5"] if os.path.exists(os.path.join(first, "J.dat")) else []   # (a state file with J.dat only)
    ck.check(sorted(set(after) - set(before)) == sorted(["converted_rays.h5", "converted_result.h5"] + state),
             f"{label}: the conversion writes " + ("cs.h5, " if state else "") + "converted_result.h5 and converted_rays.h5 and no other file",
             str(sorted(set(after) - set(before))))
    ck.check(all(after[f] == before[f] for f in before), f"{label}: the files of the old run are untouched (size, mtime)")
    names = [g for _, g in rays]
    if not os.path.exists(os.path.join(d, "converted_rays.h5")):
        continue

    # --- 2, 3. the groups
    twins = toml_runs(label, program, copy_of(d, "twin_" + case), rays, case)
    check_groups(label, d, names, geom, twins)

    # --- 4. rhanalyze
    # (the XDR side is the XDR reader of the analysis (rhanalyze, format "xdr") on the files of the fixtures: its objects
    # of the inputs, geometry, atmosphere and spectrum, then the rays; the fixtures have no molecules.out, which rhout reads)
    xin = rhanalyze.rhinputs.inputs(os.path.join(d, "input.out"))
    xgeo = rhanalyze.rhgeometry.geometry(os.path.join(d, "geometry.out"))
    xatm = rhanalyze.rhatmos.atmos.__new__(rhanalyze.rhatmos.atmos)
    xatm.filename = os.path.join(d, "atmos.out")
    xatm.read(xgeo)
    xspec = rhanalyze.rhspectrum.spectrum(xin, xgeo, xatm, filename=os.path.join(d, "spectrum.out"), fluxfile=os.path.join(d, "flux.out"))
    xrays = [rhanalyze.rhspectrum.rays(xin, xgeo, xspec, filename=os.path.join(d, g)) for g in sorted(names)]
    h = rhanalyze.rhout(d, format="hdf5", result_file="converted_result.h5", rays_file="converted_rays.h5",
                        **(dict(state_file="cs.h5") if state else {}))
    byname = {r.name: r for r in h.rays}
    found = [os.path.basename(r.filename) for r in xrays]
    ck.check(sorted(byname) == sorted(names), f"{label}: rhanalyze reads the groups of converted_rays.h5 as rays", str(sorted(byname)))
    bad = []
    for xr in xrays:
        hr = byname.get(os.path.basename(xr.filename))
        if hr is None:
            bad.append(xr.filename)
            continue
        for k in sorted(set(vars(xr)) - {"filename", "opac"}):
            if not np.array_equal(np.asarray(getattr(xr, k)), np.asarray(getattr(hr, k))):
                bad.append(k)
        for n, ox in getattr(xr, "opac", {}).items():
            for k in sorted(vars(ox)):
                if not np.array_equal(np.asarray(getattr(ox, k)), np.asarray(getattr(hr.opac[n], k))):
                    bad.append(f"opac[{n}].{k}")
    ck.check(found and not bad, f"{label}: rhanalyze: the rays of converted_rays.h5 are those of the XDR files ({len(found)})", str(bad))

    # --- 5. the provenance
    for f in ("converted_rays.h5", "converted_result.h5") + tuple(state):
        p = attrs(os.path.join(d, f), "provenance")
        c = attrs(os.path.join(d, f), "provenance/converted")
        ck.check(p.get("converted_from") == "keyword run" and int(p.get("inputs_vouched", 1)) == 0 and int(c.get("forced", 1)) == 0,
                 f"{label}: {f}: converted from a keyword run, not vouched, not forced")
        ck.check(all(c.get("ray_" + g) == sha(os.path.join(d, g)) and c.get(f"ray_{g}_size") == str(os.path.getsize(os.path.join(d, g)))
                     and c.get("check_ray_" + g, "").startswith("passed") for g in names),
                 f"{label}: {f}: the ray files are listed (SHA-256, size) and their checks passed", str({k: v for k, v in c.items() if "ray" in k}))

    # --- 6. an ASCII table is left out; no ray file: no ray file
    dd = copy_of(first, "asc_" + case)
    with open(os.path.join(dd, names[0] + ".asc"), "w") as f:
        f.write("2\n0.1 0.2\n0.3 0.4\n")
    r = to_state(program, dd)
    with h5py.File(os.path.join(dd, "converted_rays.h5"), "r") as hh:
        got = sorted(k for k in hh if "I" in hh[k])
    ck.check(r.returncode == 0 and got == sorted(names), f"{label}: a .asc table next to a ray file is not a ray file", f"{r.log[-300:]} {got}")
    r = to_state(program, norays)
    ck.check(r.returncode == 0 and not os.path.exists(os.path.join(norays, "converted_rays.h5")) and
             os.path.exists(os.path.join(norays, "converted_result.h5")), f"{label}: no ray file: no converted_rays.h5", f"{r.log[-300:]}")
    if case == "1d":
        first_1d = first
    if case == "1d_nofield":
        nofield = first

# --- the refusals (1-D, field: 3 values of chi and S in spectrum_0.50, none in spectrum_0.80)
first = first_1d
NEW = ("cs.h5", "converted_result.h5", "converted_rays.h5")


def refused(label, d, needle, force_goes_on=False):
    r = to_state(a.rhf1d, d)
    ck.check(r.returncode == EXIT_FATAL and needle in r.log, f"{label}: refused (status 70, {needle!r})", f"(status {r.returncode})\n{r.log[-400:]}")
    left = [f for f in os.listdir(d) if any(f.startswith(n) for n in NEW)]
    ck.check(not left, f"{label}: no file written", str(left))
    r = to_state(a.rhf1d, d, "--force")
    if force_goes_on:
        ck.check(r.returncode == 0 and os.path.exists(os.path.join(d, "converted_rays.h5")), f"{label}: --force converts", f"(status {r.returncode})\n{r.log[-400:]}")
        return r
    ck.check(r.returncode == EXIT_FATAL and needle in r.log, f"{label}: not forced", f"(status {r.returncode})\n{r.log[-400:]}")
    return r


d = copy_of(first, "cut")
size = os.path.getsize(os.path.join(d, "spectrum_0.50"))
with open(os.path.join(d, "spectrum_0.50"), "r+b") as f:
    f.truncate(size - 8)
refused("a ray file cut by a double", d, "this model needs")

d = copy_of(first, "no_field_file")
shutil.copy(os.path.join(nofield, "spectrum_0.50"), os.path.join(d, "spectrum_0.50"))
refused("the ray file of a model without a field", d, "this model needs")

d = copy_of(first, "head")
poke(os.path.join(d, "spectrum_0.50"), 0, struct.pack(">d", 2.0))
refused("a direction that is none", d, "not a direction")

d = copy_of(first, "index")
with open(os.path.join(first, "spectrum.out"), "rb") as f:
    nspect = struct.unpack(">i", f.read(4))[0]
poke(os.path.join(d, "spectrum_0.50"), 8 + 8 * nspect, struct.pack(">i", 3))            # the count: 3 wavelengths
poke(os.path.join(d, "spectrum_0.50"), 8 + 8 * nspect + 4, struct.pack(">i", nspect))   # the first index: one past the grid
refused("a wavelength index outside the grid", d, "outside the")

d = copy_of(first, "renamed")
os.rename(os.path.join(d, "spectrum_0.50"), os.path.join(d, "spectrum_0.60"))
r = refused("a ray file of another name than its direction", d, "of another direction than its name says", force_goes_on=True)
ck.check("going on (--force)" in r.log, "a ray file of another name: --force says it goes on")
with h5py.File(os.path.join(d, "converted_rays.h5"), "r") as hh:
    ck.check(sorted(k for k in hh if "I" in hh[k]) == ["spectrum_0.60", "spectrum_0.80"], "the renamed ray file is the group spectrum_0.60")
for f in ("converted_rays.h5", "converted_result.h5", "cs.h5"):
    c = attrs(os.path.join(d, f), "provenance/converted")
    ck.check(int(c.get("forced", 0)) == 1 and c.get("check_ray_spectrum_0.60", "").startswith("failed, forced"),
             f"{f}: --force is recorded (forced = 1, the check says failed, forced)", str({k: v for k, v in c.items() if "ray" in k}))

ck.finish("convert_to_rays", work)
