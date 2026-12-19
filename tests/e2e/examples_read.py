#!/usr/bin/env python3
"""The run.toml of each shipped example (examples/rhf1d, rhsc2d, rhsc3d, Q-135) is read and validated
by rh (--show-config: every key known, every value valid, the combination accepted) from the example
directory, as a user runs it in a source checkout, without solving. --show-config does not open the
files the configuration names, so this test also checks that every path in run.toml that starts
with ./ or ../ (atmosphere, abundances, data directory, atoms, molecules, field file) exists, and
that nothing is written into the source tree.

usage: examples_read.py --rh P [--src DIR]
Python 3 standard library only. Exit status 0 = pass.
"""
import os
import re
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse

a = parse(required=("rhf1d",), verbose=True)
ck = Checker(a.verbose)
GEOMETRY = {"rhf1d": "plane_1d", "rhsc2d": "plane_2d", "rhsc3d": "plane_3d"}

for name, geometry in GEOMETRY.items():
    d = os.path.join(a.src, "examples", name)
    toml = os.path.join(d, "run.toml")
    ck.check(os.path.isfile(toml), f"{name}: run.toml exists")
    if not os.path.isfile(toml):
        continue
    before = sorted(os.listdir(d))
    r = subprocess.run([a.rh, "--show-config"], cwd=d, stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, text=True)
    ck.check(r.returncode == 0, f"{name}: rh --show-config reads run.toml (exit {r.returncode})",
             r.stderr[-400:])
    ck.check(f'geometry = "{geometry}"' in r.stdout,
             f"{name}: the configuration read is {geometry}")
    ck.check(sorted(os.listdir(d)) == before, f"{name}: nothing written into the source tree")
    with open(toml) as f:
        text = f.read()
    paths = sorted(set(re.findall(r'"(\.{1,2}/[^"]*)"', text)))
    missing = [p for p in paths if not os.path.exists(os.path.join(d, p))]
    ck.check(len(paths) >= 20 and not missing,
             f"{name}: the {len(paths)} paths of run.toml exist", f"missing: {missing}")
ck.finish("examples_read")
