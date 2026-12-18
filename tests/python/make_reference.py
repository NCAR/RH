#!/usr/bin/env python3
"""The C reference of py_api (Q-90): the FAL-C column of the Python test, written as the input file of `api_test dump`
(tests/api/api_test.c, a client of <rh/rh.h> only, linked with librh.so), and solved there with the options of its
options(): the intensity, wavelengths and populations of Ca II land in OUT/falc.dump.

usage: make_reference.py --apitest PATH --out DIR [--src DIR]

A ctest fixture (FIXTURES_SETUP pyref): py_api needs its files. Needs no numpy and no library of its own."""
import os
import subprocess
import sys

import _common as common

a = common.arguments("--apitest", "--out")
try:
    import numpy  # noqa: F401
except ImportError:
    common.skip("numpy is not installed")
col = common.falc(a.src)
os.makedirs(a.out, exist_ok=True)
infile, outfile = os.path.join(a.out, "falc.col"), os.path.join(a.out, "falc.dump")
common.write_column(a.src, infile, col, threads=1)
r = subprocess.run([a.apitest, "dump", a.src, outfile, infile])
sys.exit(r.returncode)
