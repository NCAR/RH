#!/usr/bin/env python3
"""End-to-end test of the TOML front end (Q-72 b2): a run configured by a
hand-written run.toml gives byte-for-byte the files of the same run
configured by keyword.input, atoms.input and molecules.input.

usage: toml_equivalence.py --rhf1d P --rhsc2d P [--src DIR] [--work DIR] [-v]

Cases (tests/rhtest/tomlcases.py): the 1-D field-free FAL-C case and a small
2-D one, a few iterations each. Every file the legacy run wrote (spectrum,
J, background, atmosphere, geometry, opacity, rates, damping, populations)
must exist in the TOML run and be identical. time.out (timings)
is not compared. The text on the console may differ (the legacy run warns
about overridden defaults); the TOML run must not print a warning or an
error from the options.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import RAN, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
PROGRAM = {"1d": a.rhf1d, "2d": a.rhsc2d}
INPUTS = {"keyword.input", "atoms.input", "molecules.input", "run.toml", "out.log",
          "ray.input", "FALC_82_500G_45.B", "time.out"}

for case in ("1d", "2d"):
    dirs, results = {}, {}
    for front in ("legacy", "toml"):
        d = tomlcases.setup(work, f"{case}_{front}", case, front)
        results[front] = execute(PROGRAM[case], d, args=("-i", tomlcases.input_name(front)),
                                 timeout=600)
        dirs[front] = d
        ck.check(results[front].returncode in RAN, f"{case}: {front} run completes",
                 f"(status {results[front].returncode})\n{results[front].tail(15)}")
    legacy = sorted(f for f in os.listdir(dirs["legacy"]) if f not in INPUTS)
    toml = sorted(f for f in os.listdir(dirs["toml"]) if f not in INPUTS)
    ck.check(len(legacy) >= 6, f"{case}: the run writes files", f"({legacy})")
    ck.check(legacy == toml, f"{case}: the same files", f"({legacy} vs {toml})")
    for f in legacy:
        if f in toml:
            with open(os.path.join(dirs["legacy"], f), "rb") as x, \
                    open(os.path.join(dirs["toml"], f), "rb") as y:
                ck.check(x.read() == y.read(), f"{case}: {f} identical")
    out = results["toml"].stdout
    bad = [l for l in out.splitlines()
           if ("WARNING" in l or "ERROR" in l) and
           any(r in l for r in ("readValues", "readConfigToml", "optionsSet", "optionsFinish"))]
    ck.check(not bad, f"{case}: the TOML run has no warning or error from the options",
             "\n" + "\n".join(bad))

ck.finish("toml_equivalence", work)
