#!/usr/bin/env python3
"""The --help texts of the old programs are unchanged (Q-73 b, c): rhf1d, a gcheck
program and solveray (the same text in the three geometries) print byte for byte what they
printed before the one main (tests/data/help_*.txt, made from the base build; the program's
own path in the "Usage:" line is replaced by PROG).

usage: help_text.py --rhf1d P --gcheck1d P --solveray1d P [--src DIR]
Python 3 standard library only. Exit status 0 = pass.
"""
import os
import re
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse

a = parse(required=("rhf1d", "gcheck1d", "solveray1d"), verbose=True)
ck = Checker(a.verbose)
DATA = os.path.join(a.src, "tests", "data")
for program, name in ((a.rhf1d, "rhf1d"), (a.gcheck1d, "gcheck_1d"), (a.solveray1d, "solveray_1d")):
    r = subprocess.run([program, "--help"], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    text = re.sub(r"^Usage: \S+", "Usage: PROG", r.stdout)
    with open(os.path.join(DATA, f"help_{name}.txt")) as f:
        ck.check(r.returncode == 0 and text == f.read(), f"{name} --help is unchanged")
ck.finish("help_text")
