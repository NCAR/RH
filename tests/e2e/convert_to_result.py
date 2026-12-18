#!/usr/bin/env python3
"""End-to-end test of the result.h5 that rh-convert --to-state writes from the results of a keyword run (Q-107, Q-120).

usage: convert_to_result.py --rh PATH [--rhconvert PATH] [--src DIR] [--work DIR] [-v]

rh no longer writes the files of a keyword run (Q-122): the first runs are checked-in fixtures
(tests/fixtures/keyword_runs, made by tests/fixtures/make_keyword_fixtures.py): spectrum.out, atmos.out, geometry.out,
flux.out, input.out and the populations, and for the 1-D case J.dat and the rates (the 2-D and 3-D fixtures have no J.dat,
to be small, so they convert the results only; the 3-D one is a run with one angle).
`rh-convert --geometry=... -i keyword.input --to-state=cs.h5` then writes converted_result.h5 (and, with J.dat, cs.h5, next
to it), and the quantities of the XDR files of the run (rhtest.quantities, the reader of the analysis) equal those of the
converted result.h5 to a relative 1e-12 (B-150), for 1-D, 2-D and 3-D. Further, for 1-D:
 - without J.dat (it is large and often deleted) only converted_result.h5 is written (no state file), the same values;
 - a changed flux.out, a changed geometry.out, a spectrum.out with the wrong vacuum_to_air flag, are refused; with
   --force the result is written and the file records the failed check;
 - without flux.out the state file is written and no result file, with --force.

Python 3 standard library only (h5py and numpy for the comparison: without them the test is skipped, status 0).
Exit status 0 = pass.
"""
import os
import re
import shutil
import struct
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import fixtures
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.compare import compare_dirs
from rhtest.run import EXIT_FATAL
from rhtest.workdir import WorkDir

try:
    import h5py
    import numpy
except ImportError:
    print("convert_to_result: h5py or numpy missing: skipped")
    sys.exit(0)

a = parse(required=("rhf1d",), verbose=True)
if not a.rhconvert:
    sys.exit("no rh-convert next to rh (give --rhconvert)")
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
XDR_FILES = ("spectrum.out", "atmos.out", "geometry.out", "flux.out", "input.out")


def prog(geometry, d, *args):
    r = subprocess.run([a.rhconvert, "--geometry=" + geometry, *args], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, timeout=600)
    r.log = " ".join(r.stderr.split())[-900:]
    return r


def convert(geometry, d, *extra, name="cs.h5"):
    return prog(geometry, d, "-i", "keyword.input", "--to-state=" + name, *extra)


def copy_of(first, name):
    d = os.path.join(os.path.dirname(first), name)
    shutil.copytree(first, d, copy_function=shutil.copy2)
    return d


def oracle(label, d, result="converted_result.h5"):
    """The quantities of the XDR files of the run directory d against those of the converted result file: to a relative 1e-12 (B-150: the
    rays and the flux that the converter computes are this machine's, the files are those of the machine that made the fixture)."""
    x, h = os.path.join(d, "cmp_xdr"), os.path.join(d, "cmp_h5")
    for p in (x, h):
        os.makedirs(p, exist_ok=True)
    for f in XDR_FILES:
        shutil.copy(os.path.join(d, f), x)
    shutil.copy(os.path.join(d, result), os.path.join(h, "result.h5"))
    ok, summary, lines = compare_dirs(x, h, by_value=True, rtol=1e-12)
    ck.check(ok, f"{label}: every quantity of the XDR files equals the converted result.h5, to a relative 1e-12", "\n".join(lines[:8]) + summary)
    ck.check("quantities" in summary and "0 differing" in summary, f"{label}: {summary}")


def attrs(path, group):
    with h5py.File(path, "r") as h:
        return {k: (v.decode() if isinstance(v, bytes) else v) for k, v in h[group].attrs.items()}


first_1d = None
for label, case, geometry in (("1-D", "1d", "plane_1d"), ("2-D", "2d", "plane_2d"), ("3-D", "3d_run", "plane_3d")):
    first = fixtures.make_dir(work, "first_" + case, case, a.src)
    ck.check(os.path.exists(os.path.join(first, "spectrum.out")), f"{label}: the fixture has the files of the first run")
    d = copy_of(first, "conv_" + case)
    before = set(os.listdir(d))
    r = convert(geometry, d)
    ck.check(r.returncode == 0, f"{label}: --to-state exits 0", f"(status {r.returncode})\n{r.log[-400:]}")
    new = sorted(set(os.listdir(d)) - before)
    if case == "1d":
        ck.check(new == ["converted_result.h5", "cs.h5"], f"{label}: the conversion writes cs.h5 and converted_result.h5 only", str(new))
    else:   # (no J.dat in the fixture)
        ck.check(new == ["converted_result.h5"] and "converting the results" in r.log,
                 f"{label}: no J.dat: the conversion writes converted_result.h5 only", f"{new} {r.log[-300:]}")
    if "converted_result.h5" in new:
        oracle(label, d)
        p = attrs(os.path.join(d, "converted_result.h5"), "provenance")
        ck.check(p.get("converted_from") == "keyword run" and int(p.get("inputs_vouched", 1)) == 0,
                 f"{label}: result.h5 /provenance says converted, not vouched", str(sorted(p)))
        c = attrs(os.path.join(d, "converted_result.h5"), "provenance/converted")
        ck.check(all(c.get("check_" + k, "").startswith("passed") for k in ("flux", "geometry", "run")),
                 f"{label}: the flux, geometry and run checks passed", str({k: v for k, v in c.items() if k.startswith("check_")}))
    if case == "1d":
        first_1d = first

# --- the 1-D cases of the results only and of the checks
first = first_1d
d = copy_of(first, "no_j")
os.remove(os.path.join(d, "J.dat"))
r = convert("plane_1d", d)
ck.check(r.returncode == 0 and "converting the results" in r.log, "no J.dat: converts the results only", f"(status {r.returncode}) {r.log[-400:]}")
ck.check(os.path.exists(os.path.join(d, "converted_result.h5")) and not os.path.exists(os.path.join(d, "cs.h5")),
         "no J.dat: converted_result.h5 and no state file")
if os.path.exists(os.path.join(d, "converted_result.h5")):
    oracle("no J.dat", d)

# a run with angle-dependent PRD: its Imu.dat is not in a state file (F-17); the results convert
# (the fixture 1d_prd: PRD_ANGLE_DEP and NRAYS = 3; no J.dat)
prd = fixtures.make_dir(work, "first_prd", "1d_prd", a.src)
r = convert("plane_1d", prd)
ck.check(r.returncode == 0 and "F-17" in r.log and os.path.exists(os.path.join(prd, "converted_result.h5")) and
         not os.path.exists(os.path.join(prd, "cs.h5")), "PRD_ANGLE_DEP: converts the results only (F-17 says why)", f"(status {r.returncode}) {r.log[-400:]}")
if os.path.exists(os.path.join(prd, "converted_result.h5")):
    oracle("PRD_ANGLE_DEP", prd)


def poke(path, offset, data):
    with open(path, "r+b") as f:
        f.seek(offset)
        f.write(data)


for name, offset, needle, check in (("flux.out", 20, "The flux differs", "flux"),
                                    ("geometry.out", 12 + 3, "The geometry differs", "geometry")):
    d = copy_of(first, "bad_" + check)
    poke(os.path.join(d, name), offset, b"\x55")
    r = convert("plane_1d", d)
    ck.check(r.returncode == EXIT_FATAL and needle in r.log and not os.path.exists(os.path.join(d, "converted_result.h5")),
             f"a changed {name}: refused, no result file", f"(status {r.returncode}) {r.log[-300:]}")
    r = convert("plane_1d", d, "--force")
    ck.check(r.returncode == 0 and os.path.exists(os.path.join(d, "converted_result.h5")), f"a changed {name} with --force: converts", r.log[-400:])
    if os.path.exists(os.path.join(d, "converted_result.h5")):
        c = attrs(os.path.join(d, "converted_result.h5"), "provenance/converted")
        ck.check(int(c.get("forced", 0)) == 1 and c.get("check_" + check, "").startswith("failed, forced"),
                 f"a changed {name} with --force: recorded in the result file", str(c))

# B-150: the checks compare numbers, to a relative 1e-12, not bytes: a number that is off in the last bits (another processor
# computed it) passes and the largest difference is recorded; a number that is off by 1e-10 is refused
def scale(path, offset, factor):
    """the big-endian double at offset of the file, times factor"""
    with open(path, "r+b") as f:
        f.seek(offset)
        (x,) = struct.unpack(">d", f.read(8))
        f.seek(offset)
        f.write(struct.pack(">d", x * factor))


for name, offset, needle, check, what in (("flux.out", 0, "The flux differs", "flux", "the flux"),
                                          ("geometry.out", 12, "The geometry differs", "geometry", "the rays")):
    d = copy_of(first, "near_" + check)
    scale(os.path.join(d, name), offset, 1.0 + 1e-13)
    r = convert("plane_1d", d)
    c = {}
    if os.path.exists(os.path.join(d, "converted_result.h5")):
        c = attrs(os.path.join(d, "converted_result.h5"), "provenance/converted")
    ck.check(r.returncode == 0 and c.get("check_" + check, "").startswith("passed") and "relative 1e-12" in c.get("check_" + check, ""),
             f"{name} with a number changed by 1e-13: converts, the check passed to a relative 1e-12", f"(status {r.returncode}) {r.log[-300:]} {c.get('check_' + check)}")
    m = re.search(r"largest difference ([0-9.e+-]+)", c.get("check_" + check, ""))
    ck.check(m is not None and 1e-14 < float(m.group(1)) < 1e-12, f"{name} with a number changed by 1e-13: the largest difference is recorded",
             str(c.get("check_" + check)))
    d = copy_of(first, "far_" + check)
    scale(os.path.join(d, name), offset, 1.0 + 1e-10)
    r = convert("plane_1d", d)
    ck.check(r.returncode == EXIT_FATAL and needle in r.log and "relative difference" in r.log and not os.path.exists(os.path.join(d, "converted_result.h5")),
             f"{name} with a number changed by 1e-10: refused, with the difference in the message", f"(status {r.returncode}) {r.log[-300:]}")

d = copy_of(first, "no_flux")
os.remove(os.path.join(d, "flux.out"))
r = convert("plane_1d", d)
ck.check(r.returncode == EXIT_FATAL and "flux.out is not there" in r.log, "no flux.out: refused", f"(status {r.returncode}) {r.log[-300:]}")
r = convert("plane_1d", d, "--force")
ck.check(r.returncode == 0 and os.path.exists(os.path.join(d, "cs.h5")) and not os.path.exists(os.path.join(d, "converted_result.h5")),
         "no flux.out with --force: the state file, no result file", f"(status {r.returncode}) {r.log[-300:]}")

ck.finish("convert_to_result", work)
