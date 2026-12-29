#!/usr/bin/env python3
"""End-to-end test of the writers of the HDF5 files of a TOML run (Q-99): the cases of failure and of the details of the format.

usage: hdf5_writers.py --rh PATH [--src DIR] [--work DIR] [-v]

 - the name of an HDF5 file that is also the name of another file of the run (an XDR output, the J, J20 or
   statistics file, a species file, a scratch file of the stores) is refused before the run does any work;
 - the name of a ray that is a name at the root of rays.h5 (depth, lambda, x, wave_..., provenance) is refused when
   rays.h5 is written, and accepted when it is not;
 - a 2-D and a 3-D run with several [[output.rays]] complete, with one group per ray, and the netCDF readers open the
   files; the synthesized attribute of x and y is there once;
 - the _Netcdf4Dimid of the scales of every file are 0, 1, 2 ... without gaps;
 - no *.tmp is left, after a run that succeeded and after one that failed (result.h5 is a directory: the
   rename fails, with the reason in the message; state.h5, renamed before it, stays, B-159);
 - a stale rays.h5.tmp of an earlier run is overwritten;
 - /provenance records an input set to "none" as not used, not as unreadable;
 - the data (every dataset outside /provenance) are the same at 1 and 4 threads.

Exit status 77 (ctest: skipped) when h5py or numpy is not installed. 0 = pass."""
import os
import sys

try:
    import h5py
    import numpy as np
except ImportError:
    print("numpy or h5py is not installed: skipped")
    sys.exit(77)

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5check, tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d", "rhsc3d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
PROGRAM = {"1d": a.rhf1d, "2d": a.rhsc2d, "3d": a.rhsc3d}


def output(*lines):
    """An edit: these lines at the start of [output] (a key that is in the case already is a duplicate)."""
    return lambda t: t.replace("[output]\n", "[output]\n" + "".join(l + "\n" for l in lines), 1)


def rays(*entries):
    return lambda t: t.rstrip("\n") + "\n" + "".join("\n[[output.rays]]\n%s\n" % e for e in entries)


def run(label, case, edits=(), threads=1, before=None, expect=RAN):
    edits = (lambda t: t.replace("threads = 1", "threads = %d" % threads),) + tuple(edits)
    d = tomlcases.setup(work, label, case, "toml", edits=edits)
    if before:
        before(d)
    r = execute(PROGRAM[case], d, args=("-i", "run.toml"), timeout=900)
    ck.check(r.returncode in expect, f"{label}: the run ends with status {expect}", f"(status {r.returncode})\n{r.tail(15)}")
    return d, r


def tmp_files(d):
    return sorted(f for f in os.listdir(d) if f.endswith(".tmp"))


def dimids(path):
    ids = []
    with h5py.File(path, "r") as f:
        for k in f:
            if isinstance(f[k], h5py.Dataset) and "_Netcdf4Dimid" in f[k].attrs:
                ids.append(int(f[k].attrs["_Netcdf4Dimid"]))
    return sorted(ids)


def datasets(path):
    out = {}
    with h5py.File(path, "r") as f:
        def visit(name, o):
            if isinstance(o, h5py.Dataset) and not name.startswith("provenance"):
                out[name] = o[()]
        f.visititems(visit)
    return out


# --- 1. a name of an HDF5 file that is the name of another file of the run
CLASHES = [
    ("result_file", "spectrum.out", ()),
    ("state_file", "atmos.out", ()),
    ("diagnostics_file", "metals.out", ()),
    ("diagnostics_file", "opacity.out", ()),
    ("rays_file", "atom.CA.out", ()),
    ("result_file", "stats.toml", ()),
    ("state_file", "background.dat", ()),
    ("diagnostics_file", "J.dat", ()),
    ("result_file", "J20.out", ()),
    ("state_file", "PRD_CA_3-0.dat", ()),
    ("result_file", "molecules.out", ()),
]
for key, name, more in CLASHES:
    label = "clash_%s_%s" % (key, name.replace(".", "_"))
    d, r = run(label, "1d", (output('%s = "%s"' % (key, name), *more),), expect=(EXIT_FATAL,))
    ck.check("output.%s" % key in r.stdout and '"%s"' % name in r.stdout and "overwrite each other" in r.stdout,
             f"{label}: the message names the key and the file", r.tail(6))
    ck.check(not os.path.exists(os.path.join(d, "result.h5")) and not tmp_files(d),
             f"{label}: refused before any work, nothing written", str(sorted(os.listdir(d))))

# --- 2. the names of the rays
for name in ("depth", "lambda", "x", "z", "ray", "element", "provenance", "lambda_air", "wave_foo", "strlen_3"):
    d, r = run("rayname_" + name, "1d", (rays('muz = 0.5\nname = "%s"' % name),), expect=(EXIT_FATAL,))
    ck.check("root of rays.h5" in r.stdout, f"ray name {name}: refused, naming rays.h5", r.tail(5))
d, r = run("rayname_none", "1d", (output('rays_file = "none"'), rays('muz = 0.5\nname = "depth"')))
ck.check(not os.path.exists(os.path.join(d, "depth")) and not os.path.exists(os.path.join(d, "rays.h5")),
         "a ray named depth is fine when rays.h5 is not written (and there is no XDR ray file in a TOML run, Q-100)",
         str(sorted(os.listdir(d))))

# --- 3. several rays in 2-D and 3-D; the netCDF readers; the dimension ids
for case, entries in (("2d", ('mux = 0.3\nmuz = 0.6', 'mux = 0.2\nmuz = 0.8\nname = "second"', 'mux = 0.1\nmuz = 0.9\nname = "third"')),
                      ("3d", ('mux = 0.3\nmuy = 0.3', 'mux = 0.2\nmuy = 0.2\nname = "second"'))):
    label = "rays_" + case
    d, r = run(label, case, (rays(*entries),))
    path = os.path.join(d, "rays.h5")
    ck.check(os.path.isfile(path), f"{label}: rays.h5 is written", str(sorted(os.listdir(d))))
    if os.path.isfile(path):
        with h5py.File(path, "r") as f:
            groups = sorted(k for k in f if isinstance(f[k], h5py.Group) and k != "provenance")
            ck.check(len(groups) == len(entries), f"{label}: one group per ray", str(groups))
            if case == "3d":
                ck.check(all(f[k].attrs.get("synthesized") is not None for k in ("x", "y")), f"{label}: x and y say they are synthesized", "")
        problems, readers = h5check.check_file(path)
        ck.check(not problems, f"{label}: the netCDF readers open rays.h5 ({', '.join(readers) or 'none installed'})", "\n   " + "\n   ".join(problems[:6]))
    for f in ("result.h5", "state.h5", "diagnostics.h5", "rays.h5"):
        p = os.path.join(d, f)
        if os.path.isfile(p):
            ids = dimids(p)
            ck.check(ids == list(range(len(ids))), f"{label}: the _Netcdf4Dimid of {f} are 0 ... {len(ids) - 1}", str(ids))
    ck.check(not tmp_files(d), f"{label}: no .tmp is left", str(tmp_files(d)))

# --- 4. the dimension ids of the files of a 1-D run (which have dimensions of length 0), the provenance
d1, r = run("run_n1", "1d", (rays('muz = 0.5'),), threads=1)
for f in ("result.h5", "state.h5", "diagnostics.h5", "rays.h5"):
    p = os.path.join(d1, f)
    ck.check(os.path.isfile(p), f"1d: {f} is written", "")
    if os.path.isfile(p):
        ids = dimids(p)
        ck.check(ids == list(range(len(ids))), f"1d: the _Netcdf4Dimid of {f} are 0 ... {len(ids) - 1}", str(ids))
        problems, readers = h5check.check_file(p)
        ck.check(not problems, f"1d: the netCDF readers open {f}", "\n   " + "\n   ".join(problems[:6]))
ck.check(not tmp_files(d1), "1d: no .tmp is left after a run", str(tmp_files(d1)))
with h5py.File(os.path.join(d1, "result.h5"), "r") as f:
    inp = {k: (v.decode() if isinstance(v, bytes) else str(v)) for k, v in f["provenance/input"].attrs.items()}
    ck.check("unreadable" not in inp.values(), "provenance: no input is recorded as unreadable", str(inp))
    ck.check(inp.get("opacity_fudge") == "not used" and inp.get("wavelength_table") == "not used",
             "provenance: an input that is \"none\" is recorded as not used", str({k: v for k, v in inp.items() if "path" not in k}))

# --- 5. the same data at 4 threads
d4, r = run("run_n4", "1d", (rays('muz = 0.5'),), threads=4)
for f in ("result.h5", "state.h5", "diagnostics.h5", "rays.h5"):
    x, y = datasets(os.path.join(d1, f)), datasets(os.path.join(d4, f))
    ck.check(sorted(x) == sorted(y), f"threads: {f} has the same datasets at 1 and 4 threads", "")
    worst = 0.0
    bad = []
    for k in x:
        if k not in y or x[k].shape != y[k].shape:
            bad.append(k)
        elif x[k].dtype.kind == "f":
            scale = np.max(np.abs(x[k])) if x[k].size else 0.0
            diff = np.max(np.abs(x[k] - y[k])) / scale if scale > 0 else 0.0
            worst = max(worst, diff)
            if diff > 1e-9:
                bad.append(k)
        elif not np.array_equal(x[k], y[k]):
            bad.append(k)
    ck.check(not bad, f"threads: the data of {f} are the same at 1 and 4 threads (largest relative difference {worst:.1e})", str(bad[:5]))

# --- 6. a failure of the rename of result.h5: no .tmp left; state.h5, published before it (B-159), stays
d, r = run("rename_fails", "1d", before=lambda d: os.mkdir(os.path.join(d, "result.h5")), expect=(EXIT_FATAL,))
ck.check("Unable to rename" in r.stdout and "Is a directory" in r.stdout, "a rename that fails says why", r.tail(6))
ck.check(not tmp_files(d), "no .tmp is left after the failure", str(sorted(os.listdir(d))))
ck.check(os.path.isfile(os.path.join(d, "state.h5")) and not os.path.exists(os.path.join(d, "diagnostics.h5")),
         "state.h5 is published before result.h5 and stays; diagnostics.h5, after it, is not written", str(sorted(os.listdir(d))))

# --- 7. a stale rays.h5.tmp
def stale(d):
    with open(os.path.join(d, "rays.h5.tmp"), "w") as f:
        f.write("not an HDF5 file")


d, r = run("stale_tmp", "1d", (rays('muz = 0.5'),), before=stale)
ck.check(os.path.isfile(os.path.join(d, "rays.h5")) and not tmp_files(d), "a stale rays.h5.tmp is replaced", str(sorted(os.listdir(d))))
with h5py.File(os.path.join(d, "rays.h5"), "r") as f:
    ck.check("spectrum_0.50" in f, "the stale file's rays.h5 has the group of the ray", str(list(f)))

ck.finish("hdf5_writers", work)
