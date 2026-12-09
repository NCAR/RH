#!/usr/bin/env python3
"""Test of opacity.read_BRS of rhanalyze (B-111): brs.out of the current
format (with the layout record), of M-1 (two format ints) and from before
(neither). Synthetic files, written with the layout of xdr_BRS; with file
arguments the real brs.out files are read as well, as `FILE:NRAYS:MOVING:STOKES`
(the run's properties, to compare with the layout record or, for old
files, to supply).

usage: test_rhopacity_brs.py [FILE:NRAYS:MOVING:STOKES ...]
Needs numpy. Exit status 0 = pass.
"""
import os
import sys
import tempfile
from types import SimpleNamespace as NS

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "python"))

from rhanalyze import xdr
from rhanalyze.rhopacity import opacity

bad = 0


def check(ok, what):
    global bad
    print(("ok    " if ok else "FAIL  ") + what)
    bad += not ok


def pack_brs(nspect, table, bytes_=4, etaexp=100, layout=None, formats=True):
    p = xdr.Packer()
    p.pack_int(0)               # IDL string quirk, see read_string
    p.pack_string(b"atmos")
    p.pack_int(82)
    p.pack_int(nspect)
    for flag in range(2 * nspect):
        p.pack_int(0)
    for r in table:
        p.pack_int(r)
    if formats:
        p.pack_int(bytes_)
        p.pack_int(etaexp)
    if layout:
        for v in layout:
            p.pack_int(v)
    return p.get_buffer()


def read(buf, nrays, moving, stokes):
    with tempfile.TemporaryDirectory() as d:
        with open(os.path.join(d, "brs.out"), "wb") as f:
            f.write(buf)
        o = opacity.__new__(opacity)
        o.rhdir = d
        o.inputs = NS(magneto_optical=False)
        o.geometry = NS(Nrays=nrays)
        o.atmos = NS(moving=moving, stokes=stokes)
        o.read_BRS()
        return o


NS_ = 3
static = [0, 3, 6]
angles = [3 * i for i in range(2 * NS_ * 2)]        # Nrays = 2

# current format, static: layout says static, Nrays 1 (the caller's 5 is ignored)
o = read(pack_brs(NS_, static, layout=[1, 1, 0, 0, 0]), 5, True, True)
check(list(o.bg_recno) == static and (o.bg_bytes, o.bg_etaexp) == (4, 100)
      and not o.bg_moving and not o.bg_stokes, "layout record, static: table from the record, not the arguments")

# current format, moving, Nrays 2: the caller's atmos says static and Nrays 1
o = read(pack_brs(NS_, angles, layout=[1, 2, 1, 0, 0]), 1, False, False)
check(list(o.bg_recno) == angles and o.bg_moving and o.bg_nrays == 2,
      "layout record, moving, Nrays 2: table of 2 Nspect Nrays entries")

# polarized with magneto-optical terms recorded
o = read(pack_brs(NS_, angles, layout=[1, 2, 0, 1, 1]), 1, False, False)
check(o.bg_stokes and o.bg_magneto_optical and list(o.bg_recno) == angles, "layout record, polarized, magneto_optical")

# M-1: two format ints, no layout: the caller's properties decide
o = read(pack_brs(NS_, angles), 2, True, False)
check(list(o.bg_recno) == angles and o.bg_layout is None and (o.bg_bytes, o.bg_etaexp) == (4, 100),
      "M-1 file (two ints): old path, caller's properties")
o = read(pack_brs(NS_, static), 1, False, False)
check(list(o.bg_recno) == static and o.bg_layout is None, "M-1 file, static")

# before M-1: no ints at all: double, etaexp 0
o = read(pack_brs(NS_, static, formats=False), 1, False, False)
check(list(o.bg_recno) == static and (o.bg_bytes, o.bg_etaexp) == (8, 0), "pre-M-1 file (no ints): double, etaexp 0")

# real files
for arg in sys.argv[1:]:
    fn, nr, mv, st = arg.split(":")
    o = read(open(fn, "rb").read(), int(nr), bool(int(mv)), bool(int(st)))
    check(o.bg_layout is not None and (o.bg_nrays, int(o.bg_moving), int(o.bg_stokes)) == (int(nr), int(mv), int(st)),
          f"{fn}: layout record {o.bg_layout}; table of {len(o.bg_recno)} entries, {o.bg_bytes} bytes, etaexp {o.bg_etaexp}")
sys.exit(1 if bad else 0)
