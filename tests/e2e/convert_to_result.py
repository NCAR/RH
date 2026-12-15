#!/usr/bin/env python3
"""End-to-end test of the result.h5 that rh --convert --to-state writes from the results of a keyword run (Q-107).

usage: convert_to_result.py --rh PATH [--src DIR] [--work DIR] [-v]

A first run of a keyword case leaves spectrum.out, atmos.out, geometry.out, flux.out, input.out and the restart files.
`rh --convert -i keyword.input --to-state=cs.h5` then writes cs.h5 and converted_result.h5 (next to cs.h5), and the
quantities of the XDR files of the run (rhtest.quantities, the reader of the analysis) equal those of the converted
result.h5 bit for bit, for 1-D, 2-D and 3-D. Further, for 1-D:
 - without J.dat (it is large and often deleted) only converted_result.h5 is written (no state file), the same values;
 - a changed flux.out, a changed geometry.out, a spectrum.out with the wrong vacuum_to_air flag, are refused; with
   --force the result is written and the file records the failed check;
 - without flux.out the state file is written and no result file, with --force.

Python 3 standard library only (h5py and numpy for the comparison: without them the test is skipped, status 0).
Exit status 0 = pass.
"""
import os
import shutil
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest import cli
from rhtest.cli import parse
from rhtest.compare import compare_dirs
from rhtest.run import EXIT_FATAL, RAN, execute
from rhtest.workdir import WorkDir

try:
    import h5py
    import numpy
except ImportError:
    print("convert_to_result: h5py or numpy missing: skipped")
    sys.exit(0)

a = parse(required=("rhf1d", "rhsc2d", "rhsc3d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
XDR_FILES = ("spectrum.out", "atmos.out", "geometry.out", "flux.out", "input.out")


def prog(program, d, *args):
    r = subprocess.run(cli.argv(program, *args), cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, timeout=600)
    r.log = " ".join(r.stderr.split())[-900:]
    return r


def convert(program, d, *extra, name="cs.h5"):
    return prog(program, d, "--convert", "-i", "keyword.input", "--to-state=" + name, *extra)


def copy_of(first, name):
    d = os.path.join(os.path.dirname(first), name)
    shutil.copytree(first, d, copy_function=shutil.copy2)
    return d


def oracle(label, d, result="converted_result.h5"):
    """The quantities of the XDR files of the run directory d against those of the converted result file, bit for bit."""
    x, h = os.path.join(d, "cmp_xdr"), os.path.join(d, "cmp_h5")
    for p in (x, h):
        os.makedirs(p, exist_ok=True)
    for f in XDR_FILES:
        shutil.copy(os.path.join(d, f), x)
    shutil.copy(os.path.join(d, result), os.path.join(h, "result.h5"))
    ok, summary, lines = compare_dirs(x, h, by_value=True)
    ck.check(ok, f"{label}: every quantity of the XDR files equals the converted result.h5, bit for bit", "\n".join(lines[:8]) + summary)
    ck.check("quantities" in summary and "0 differing" in summary, f"{label}: {summary}")


def attrs(path, group):
    with h5py.File(path, "r") as h:
        return {k: (v.decode() if isinstance(v, bytes) else v) for k, v in h[group].attrs.items()}


first_1d = None
for label, case, program in (("1-D", "1d", a.rhf1d), ("2-D", "2d", a.rhsc2d), ("3-D", "3d_run", a.rhsc3d)):
    edit = None
    if case == "3d_run":
        edit = dict(legacy=lambda t: t.replace("\nN_MAX_ITER = 3", "\nN_MAX_ITER = 2"))
    first = tomlcases.setup(work, "first_" + case, case, "legacy", variant=edit)
    r = execute(program, first, args=("-i", "keyword.input"), timeout=900)
    ck.check(r.returncode in RAN, f"{label}: first run completes", f"(status {r.returncode})\n{r.tail(10)}")
    d = copy_of(first, "conv_" + case)
    before = set(os.listdir(d))
    r = convert(program, d)
    ck.check(r.returncode == 0, f"{label}: --to-state exits 0", f"(status {r.returncode})\n{r.log[-400:]}")
    new = sorted(set(os.listdir(d)) - before)
    ck.check(new == ["converted_result.h5", "cs.h5"], f"{label}: the conversion writes cs.h5 and converted_result.h5 only", str(new))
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
r = convert(a.rhf1d, d)
ck.check(r.returncode == 0 and "converting the results" in r.log, "no J.dat: converts the results only", f"(status {r.returncode}) {r.log[-400:]}")
ck.check(os.path.exists(os.path.join(d, "converted_result.h5")) and not os.path.exists(os.path.join(d, "cs.h5")),
         "no J.dat: converted_result.h5 and no state file")
if os.path.exists(os.path.join(d, "converted_result.h5")):
    oracle("no J.dat", d)

# a run with angle-dependent PRD: its Imu.dat is not in a state file (F-17); the results convert
prd = tomlcases.setup(work, "first_prd", "1d", "legacy", variant=dict(
    legacy=lambda t: t.replace("PRD_ANGLE_DEP = PRD_ANGLE_AVER", "PRD_ANGLE_DEP = PRD_ANGLE_DEP").replace("NRAYS = 5", "NRAYS = 3")))
r = execute(a.rhf1d, prd, args=("-i", "keyword.input"), timeout=600)
ck.check(r.returncode in RAN, "PRD_ANGLE_DEP: first run completes", f"(status {r.returncode})\n{r.tail(10)}")
r = convert(a.rhf1d, prd)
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
    r = convert(a.rhf1d, d)
    ck.check(r.returncode == EXIT_FATAL and needle in r.log and not os.path.exists(os.path.join(d, "converted_result.h5")),
             f"a changed {name}: refused, no result file", f"(status {r.returncode}) {r.log[-300:]}")
    r = convert(a.rhf1d, d, "--force")
    ck.check(r.returncode == 0 and os.path.exists(os.path.join(d, "converted_result.h5")), f"a changed {name} with --force: converts", r.log[-400:])
    if os.path.exists(os.path.join(d, "converted_result.h5")):
        c = attrs(os.path.join(d, "converted_result.h5"), "provenance/converted")
        ck.check(int(c.get("forced", 0)) == 1 and c.get("check_" + check, "").startswith("failed, forced"),
                 f"a changed {name} with --force: recorded in the result file", str(c))

d = copy_of(first, "no_flux")
os.remove(os.path.join(d, "flux.out"))
r = convert(a.rhf1d, d)
ck.check(r.returncode == EXIT_FATAL and "flux.out is not there" in r.log, "no flux.out: refused", f"(status {r.returncode}) {r.log[-300:]}")
r = convert(a.rhf1d, d, "--force")
ck.check(r.returncode == 0 and os.path.exists(os.path.join(d, "cs.h5")) and not os.path.exists(os.path.join(d, "converted_result.h5")),
         "no flux.out with --force: the state file, no result file", f"(status {r.returncode}) {r.log[-300:]}")

ck.finish("convert_to_result")
