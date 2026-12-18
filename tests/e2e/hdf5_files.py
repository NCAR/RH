#!/usr/bin/env python3
"""End-to-end test of result.h5 of a TOML run (Q-99): netCDF compatibility and reproducibility.

usage: hdf5_files.py --rh PATH [--src DIR] [--work DIR] [-v]

TOML runs of the 1-D (with and without a magnetic field), 2-D and 3-D test cases, a few iterations each:

 - result.h5 is there, and the netCDF4 package (netcdf-c), h5netcdf and xarray open it, read every variable
   of every group, and agree with h5py (rhtest.h5check);
 - two runs of the same case give the same bytes (no time stamps anywhere), at 1 thread and at 4
   (the 3-D case is run once: the check of its format only);
 - the run of the TOML that rh-convert makes of the keyword twin writes HDF5 files that the netCDF readers open too.
   (Dropped: "a keyword file run writes no HDF5 file": rh no longer reads keyword files, Q-122/Q-123.)

Exit status 77 (ctest: skipped) when none of netCDF4, h5netcdf and xarray, or h5py or numpy, is installed. 0 = pass."""
import os
import sys

try:
    import h5py  # noqa: F401
    import numpy  # noqa: F401
except ImportError:
    print("numpy or h5py is not installed: skipped")
    sys.exit(77)

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5check, tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import RAN, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d", "rhsc3d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
PROGRAM = {"1d": a.rhf1d, "1d_nofield": a.rhf1d, "2d": a.rhsc2d, "3d": a.rhsc3d}


def run(label, case, front="toml", threads=1, rays=False):
    edits = (lambda t: t.replace("threads = 1", "threads = %d" % threads),) if front == "toml" else ()
    if rays:
        edits += (lambda t: t.rstrip("\n") + '\n\n[[output.rays]]\nmuz = 0.5\nwavelengths = [3, 40]\n\n[[output.rays]]\nmuz = 0.25\nname = "quarter"\n',)
    d = tomlcases.setup(work, label, case, front, edits=edits)
    r = execute(PROGRAM[case], d, args=("-i", tomlcases.input_name(front)), timeout=900)
    ck.check(r.returncode in RAN, f"{label}: the run completes", f"(status {r.returncode})\n{r.tail(15)}")
    return d


def same_bytes(x, y):
    with open(x, "rb") as f, open(y, "rb") as g:
        return f.read() == g.read()


readers_seen = set()
for case, threads in (("1d", 1), ("1d_nofield", 1), ("2d", 1), ("1d", 4), ("2d", 4), ("3d", 1)):
    label = "%s_n%d" % (case, threads)
    d = run(label, case, threads=threads)
    for fname in ("result.h5", "state.h5", "diagnostics.h5"):
        path = os.path.join(d, fname)
        ck.check(os.path.isfile(path), f"{label}: {fname} is written", "")
        if not os.path.isfile(path):
            continue
        problems, readers = h5check.check_file(path)
        readers_seen.update(readers)
        ck.check(not problems, f"{label}: the netCDF readers open {fname} ({', '.join(readers) or 'none installed'})",
                 "\n   " + "\n   ".join(problems[:6]))
        if case != "3d":
            d2 = run(label + "_again", case, threads=threads) if fname == "result.h5" else d2
            ck.check(same_bytes(path, os.path.join(d2, fname)),
                     f"{label}: two runs of the same case give the same {fname}, byte for byte", "")

if not readers_seen:
    print("none of netCDF4, h5netcdf, xarray is installed: skipped")
    sys.exit(77)

d = run("1d_rays", "1d", rays=True)
path = os.path.join(d, "rays.h5")
ck.check(os.path.isfile(path), "1d_rays: rays.h5 is written", "")
if os.path.isfile(path):
    problems, readers = h5check.check_file(path)
    ck.check(not problems, "1d_rays: the netCDF readers open rays.h5", "\n   " + "\n   ".join(problems[:6]))
    import h5py
    with h5py.File(path, "r") as f:
        ck.check(sorted(k for k in f if isinstance(f[k], h5py.Group) and k != "provenance") == ["quarter", "spectrum_0.50"],
                 "1d_rays: one group per ray", str(sorted(f)))
d2 = run("1d_rays_again", "1d", rays=True)
ck.check(same_bytes(path, os.path.join(d2, "rays.h5")), "1d_rays: two runs give the same rays.h5, byte for byte", "")

# the TOML that rh-convert makes of the keyword twin: its HDF5 files are as readable as those of the hand-written one
d = tomlcases.setup_converted(work, "1d_converted", "1d", a.rhf1d)
r = execute(a.rhf1d, d, args=("-i", "run.toml"), timeout=900)
ck.check(r.returncode in RAN, "1d_converted: the run completes", f"(status {r.returncode})\n{r.tail(15)}")
for fname in ("result.h5", "state.h5", "diagnostics.h5"):
    path = os.path.join(d, fname)
    ck.check(os.path.isfile(path), f"1d_converted: {fname} is written", "")
    if os.path.isfile(path):
        problems, readers = h5check.check_file(path)
        ck.check(not problems, f"1d_converted: the netCDF readers open {fname}", "\n   " + "\n   ".join(problems[:6]))
ck.finish("hdf5_files", work)
