#!/usr/bin/env python3
"""End-to-end test of the TOML front end (Q-72 b2): a run configured by a
hand-written run.toml gives byte-for-byte the files of the same run
configured by keyword.input, atoms.input and molecules.input.

usage: toml_equivalence.py --rh PATH [--src DIR] [--work DIR] [-v]

Cases (tests/rhtest/tomlcases.py): the 1-D field-free FAL-C case and a small
2-D one, a few iterations each; a restart of the 1-D case from the J and Ca II
populations of its first run (restart.j_file with initial = "old_populations");
the 1-D case with two Kurucz line lists (background.kurucz.line_lists against
the list file of the keyword front end). Every file the legacy run wrote (spectrum,
J, background, atmosphere, geometry, opacity, rates, damping, populations)
must exist in the TOML run and be identical. stats.toml (timings)
is not compared. The text on the console may differ (the legacy run warns
about overridden defaults); the TOML run must not print a warning or an
error from the options.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import scratch, tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import RAN, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
PROGRAM = {"1d": a.rhf1d, "2d": a.rhsc2d}
INPUTS = {"keyword.input", "atoms.input", "molecules.input", "run.toml", "out.log",
          "ray.input", "FALC_82_500G_45.B", "stats.toml", "kurucz.input",
          "result.h5", "state.h5", "diagnostics.h5", "rays.h5"}

def compare(label, case, variant_of=None, copy_from=None, copy_names=()):
    """Run the case with both front ends (variant_of(front) gives the variant)
    and compare every file written. Returns the two directories."""
    dirs, results = {}, {}
    for front in ("legacy", "toml"):
        d = tomlcases.setup(work, f"{label}_{front}", case, front,
                            variant=variant_of(front) if variant_of else None,
                            copy_from=copy_from, copy_names=copy_names)
        before = set(os.listdir(d))
        results[front] = execute(PROGRAM[case], d, args=("-i", tomlcases.input_name(front)),
                                 timeout=600)
        dirs[front] = d
        ck.check(results[front].returncode in RAN, f"{label}: {front} run completes",
                 f"(status {results[front].returncode})\n{results[front].tail(15)}")
        results[front + "_new"] = set(os.listdir(d)) - before
    legacy = sorted(f for f in os.listdir(dirs["legacy"]) if f not in INPUTS)
    toml = sorted(f for f in os.listdir(dirs["toml"]) if f not in INPUTS)
    ck.check(len(legacy) >= 6, f"{label}: the run writes files", f"({legacy})")
    ck.check(legacy == toml, f"{label}: the same files", f"({legacy} vs {toml})")
    for f in legacy:
        if f in toml:
            ok, why = scratch.identical(os.path.join(dirs["legacy"], f), os.path.join(dirs["toml"], f))
            ck.check(ok, f"{label}: {f} identical", why)
    out = results["toml"].stdout
    bad = [l for l in out.splitlines()
           if ("WARNING" in l or "ERROR" in l) and
           any(r in l for r in ("readValues", "readConfigToml", "optionsSet", "optionsFinish",
                                "setThreadValue"))]
    ck.check(not bad, f"{label}: the TOML run has no warning or error from the options",
             "\n" + "\n".join(bad))
    return dirs, results


for case in ("1d", "2d"):
    dirs, _ = compare(case, case)
    if case == "1d":
        first = dirs["legacy"]

# a restart: J and the Ca II populations of the first run, old_populations
dirs, results = compare("1d_restart", "1d", tomlcases.restart, first, ("J.dat", "pops.*.out", "radrate.*.out", "collrate.*.out", "damping.*.out"))

# a TOML run with Kurucz line lists, against the list file of the keyword front end
dirs, results = compare("1d_kurucz", "1d", tomlcases.kurucz)
for front in ("legacy", "toml"):
    ck.check("Kurucz lines from file" in results[front].stdout,
             f"1d_kurucz: the {front} run reads the Kurucz lines")

ck.finish("toml_equivalence", work)
