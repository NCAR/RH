#!/usr/bin/env python3
"""The --help text of rh is pinned (tests/data/help_rh.txt; the program's own path in the
"Usage:" line is replaced by PROG): a change of the text is a change of this file, made on
purpose. It is the same text with a geometry and a mode given.

usage: help_text.py --rh P [--src DIR]
Python 3 standard library only. Exit status 0 = pass.
"""
import os
import re
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import cli
from rhtest.check import Checker
from rhtest.cli import parse

a = parse(required=("rhf1d", "gcheck1d", "solveray1d"), verbose=True)
ck = Checker(a.verbose)
with open(os.path.join(a.src, "tests", "data", "help_rh.txt")) as f:
    want = f.read()
for label, args in (("rh --help", [a.rh, "--help"]), ("rh -h", [a.rh, "-h"]),
                    ("rh --geometry=plane_1d --help", cli.argv(a.rhf1d, "--help")),
                    ("rh --mode=gcheck --help", cli.argv(a.gcheck1d, "--help")),
                    ("rh --mode=ray --help", cli.argv(a.solveray1d, "--help"))):
    r = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    text = re.sub(r"^Usage: \S+", "Usage: PROG", r.stdout)
    ck.check(r.returncode == 0 and text == want, f"{label} is the pinned text")
ck.finish("help_text")
