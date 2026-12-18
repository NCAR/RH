#!/usr/bin/env python3
"""The TOML encoder of rh.Options (Q-90): the literal of every kind of value, numpy scalars included, and the
refusals. Needs numpy (exit status 77 without), not the library. Exit status 0 = pass."""
import math
import pathlib
import sys

import _common as common

a = common.arguments()
try:
    import numpy as np
except ImportError:
    common.skip("numpy is not installed")
from rh.options import toml_literal as lit  # noqa: E402

fails = []


def eq(value, want):
    got = lit(value)
    if got != want:
        fails.append(f"{value!r} ({type(value).__name__}): got {got}, want {want}")


def refused(value, exc=TypeError):
    try:
        lit(value)
    except exc:
        return
    except Exception as e:
        fails.append(f"{value!r}: raised {type(e).__name__}, not {exc.__name__}")
        return
    fails.append(f"{value!r}: not refused")


# bool before int: True is an int in Python
eq(True, "true")
eq(False, "false")
eq(np.bool_(True), "true")
eq(np.bool_(False), "false")
eq(0, "0")
eq(-12, "-12")
eq(10**30, str(10**30))
eq(np.int32(7), "7")
eq(np.int64(-3), "-3")
eq(np.uint8(200), "200")
eq(1.0, "1.0")
eq(0.01, "0.01")
eq(1e-300, "1e-300")
eq(1e22, "1e+22")
eq(-2.5e-7, "-2.5e-07")
eq(np.float64(1.0), "1.0")  # repr is 'np.float64(1.0)' on numpy 2
eq(np.float32(0.5), "0.5")
eq(np.float16(2.0), "2.0")
eq(float("nan"), "nan")
eq(np.float64("nan"), "nan")
eq(float("inf"), "inf")
eq(-math.inf, "-inf")
eq(np.float64("-inf"), "-inf")
eq("abc", '"abc"')
eq("", '""')
eq('a"b\\c', '"a\\"b\\\\c"')
eq("line\nbreak\ttab", '"line\\nbreak\\ttab"')
eq("\x01", '"\\u0001"')
eq("café", '"café"')
eq(pathlib.PurePosixPath("/data/x.atom"), '"/data/x.atom"')
eq([], "[]")
eq([1, 2.5, "x", True], '[1, 2.5, "x", true]')
eq((1, 2), "[1, 2]")
eq(np.array([1, 2, 3]), "[1, 2, 3]")
eq(np.array([0.5, 1.5]), "[0.5, 1.5]")
eq({}, "{}")
eq({"file": "a.atom", "active": True}, '{ file = "a.atom", active = true }')
eq({"a b": 1, "c.d": 2, "e-f_1": 3}, '{ "a b" = 1, "c.d" = 2, e-f_1 = 3 }')
eq([{"file": "H.atom"}, {"file": "C.atom", "active": False}], '[{ file = "H.atom" }, { file = "C.atom", active = false }]')
eq({"x": {"y": [1.5, np.float64(2.0)]}}, "{ x = { y = [1.5, 2.0] } }")
refused(None)
refused(b"bytes")
refused(object())
refused({1: 2})
refused([1, None])
refused({"k": complex(1, 2)})

# through Options.__setitem__: a TypeError becomes an InputError (a ValueError) with the key named
import rh  # noqa: E402

try:
    from rh import _capi
    _capi.lib()
except OSError:
    pass  # no library: the part below is in py_api
else:
    o = rh.Options()
    try:
        o["solver.n_max_iter"] = None
    except rh.InputError as e:
        if "solver.n_max_iter" not in str(e):
            fails.append(f"message does not name the key: {e}")
    else:
        fails.append("None was accepted as an option value")
    for bad in ("no.such.key", "solver"):
        try:
            o[bad] = 1
        except rh.InputError:
            pass
        else:
            fails.append(f"key {bad!r} accepted")
    o["solver.n_max_iter"] = np.int64(30)
    o["solver.iter_limit"] = np.float64(1e-3)
    o["lines.vmicro_kms"] = 3
    o["species.atoms"] = [{"file": "x.atom"}, {"file": "y.atom", "active": np.bool_(True)}]
    o.close()
    o.close()
    try:
        o["solver.n_max_iter"] = 1
    except rh.StateError:
        pass
    else:
        fails.append("a closed Options accepted a key")

if fails:
    print("\n".join("FAIL: " + f for f in fails))
    sys.exit(1)
print("options: the encoder and the refusals pass")
