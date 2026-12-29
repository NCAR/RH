#!/usr/bin/env python3
"""End-to-end test of the TOML front end (Q-72 b2, Q-122): the hand-written run.toml of a case and the TOML
that rh-convert makes of its keyword twin (keyword.input, atoms.input, molecules.input; tests/rhtest/tomlcases.py)
give, value for value, the same output. Both runs are TOML runs (rh does not read keyword files): the HDF5 files
(result.h5, state.h5, diagnostics.h5) are compared by value (rhtest.h5out.same_run, the datasets; /provenance, which
has the configuration text and the time, is not), the scratch files (background.dat, PRD weights, Imu) and the
other files as before (rhtest.compare.compare_dirs).

usage: toml_equivalence.py --rh PATH [--rhconvert PATH] [--src DIR] [--work DIR] [-v]

Cases: the 1-D field-free FAL-C case and a small 2-D one, a few iterations each; a restart of the 1-D case from
the J and Ca II populations of its first run (the keyword twin is converted to restart.state_file, restart.j and
initial = "old_populations", the state.h5 of the first run is the restart file of both; the hand-written TOML has
the same keys); the 1-D case with two Kurucz line lists (background.kurucz.line_lists against the list file
of the keyword twin, which the converter reads). Every quantity of the hand-written run must exist in the converted
run and be identical. stats.toml (timings) is not compared. The TOML runs must not print a warning or an error
from the options.

Not here, with the reason: the text of the keyword reader's warnings (overridden defaults) and the conversion
output as text are tests of rh-convert (tests/e2e/convert*.py).

Python 3 standard library, numpy and h5py (status 77, skipped, without them). Exit status 0 = pass."""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5cmp, h5out, tomlcases
from rhtest.compare import compare_dirs
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import RAN, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
PROGRAM = {"1d": a.rhf1d, "2d": a.rhsc2d}
INPUTS = tomlcases.INPUT_FILES | {"stats.toml"}
H5 = ["result.h5", "state.h5", "diagnostics.h5"]
CONVERTED, HAND = "converted", "toml"      # the two fronts: the converted keyword twin and the hand-written TOML

def setup(label, front, case, variant, copy_from, copy_names):
    kw = dict(variant=variant, copy_from=copy_from, copy_names=copy_names)
    if front == CONVERTED:
        return tomlcases.setup_converted(work, f"{label}_{front}", case, PROGRAM[case], **kw)
    return tomlcases.setup(work, f"{label}_{front}", case, "toml", like_converted=True, **kw)


def compare(label, case, variant_of=None, copy_from=None, copy_names=None):
    """Run the case from the converted keyword twin and from the hand-written TOML (variant_of(front) gives the
    variant) and compare everything written. copy_from, copy_names: dicts front -> directory, patterns
    (the earlier run of the front). Returns the two directories and the results."""
    dirs, results = {}, {}
    for front in (CONVERTED, HAND):
        d = setup(label, front, case, variant_of("legacy" if front == CONVERTED else "toml") if variant_of else None,
                  copy_from[front] if copy_from else None, copy_names[front] if copy_names else ())
        before = set(os.listdir(d))
        results[front] = execute(PROGRAM[case], d, args=("-i", "run.toml"), timeout=600)
        dirs[front] = d
        ck.check(results[front].returncode in RAN, f"{label}: {front} run completes",
                 f"(status {results[front].returncode})\n{results[front].tail(15)}")
        results[front + "_new"] = set(os.listdir(d)) - before
    conv = sorted(f for f in os.listdir(dirs[CONVERTED]) if f not in INPUTS)
    hand = sorted(f for f in os.listdir(dirs[HAND]) if f not in INPUTS)
    ck.check(len(hand) >= 4, f"{label}: the run writes files", f"({hand})")
    ck.check(conv == hand, f"{label}: the converted twin writes the same files", f"({conv} vs {hand})")
    for front in (CONVERTED, HAND):
        xdr = [f for f in os.listdir(dirs[front]) if f.endswith((".out", "J.dat", "Imu.dat")) and f != "brs.out"]
        ck.check(not xdr, f"{label}: the {front} run writes no XDR output file", f"({xdr})")
    ck.check(all(os.path.isfile(os.path.join(dirs[HAND], f)) for f in H5), f"{label}: the HDF5 files are written")
    have = all(os.path.isfile(os.path.join(dirs[x], f)) for x in dirs for f in H5)
    diff = [f"{f}: {p}" for f in H5 for p in h5cmp.diff(os.path.join(dirs[CONVERTED], f), os.path.join(dirs[HAND], f))] if have else ["a file is missing"]
    ck.check(not diff and h5out.same_run(dirs[CONVERTED], dirs[HAND], files=tuple(H5)),
             f"{label}: the HDF5 output of the converted twin and of the hand-written TOML is the same, value for value",
             "\n" + "\n".join(diff[:12]))
    ok, summary, lines = compare_dirs(dirs[CONVERTED], dirs[HAND], exclude=sorted(INPUTS) + H5, required=())
    ck.check(ok, f"{label}: the scratch and the other files of the two runs are the same ({summary})",
             "\n" + "\n".join(lines[:12]))
    for front in (CONVERTED, HAND):
        out = results[front].stdout
        bad = [l for l in out.splitlines()
               if ("WARNING" in l or "ERROR" in l) and
               any(r in l for r in ("readValues", "readConfigToml", "optionsSet", "optionsFinish",
                                    "setThreadValue"))]
        ck.check(not bad, f"{label}: the {front} run has no warning or error from the options",
                 "\n" + "\n".join(bad))
    return dirs, results


for case in ("1d", "2d"):
    dirs, _ = compare(case, case)
    if case == "1d":
        first = dirs

# a restart: J and the Ca II populations of the first run (its state.h5), old_populations
dirs, results = compare("1d_restart", "1d", tomlcases.restart, first,
                        {CONVERTED: ("state.h5",), HAND: ("state.h5",)})

# a TOML run with Kurucz line lists, against the list file of the keyword twin
dirs, results = compare("1d_kurucz", "1d", tomlcases.kurucz)
for front in (CONVERTED, HAND):
    ck.check("Kurucz lines from file" in results[front].stdout,
             f"1d_kurucz: the {front} run reads the Kurucz lines")

ck.finish("toml_equivalence", work)
