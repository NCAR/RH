#!/usr/bin/env python3
"""The once-per-layout cache of rhtest.run.check_h5 (Q-138), without RH: three small HDF5 files made
with h5py (two of the same layout with different values, one with another shape, one with an extra
attribute), h5check.check_file replaced by a counter. RH_H5_CHECK=1: one call per layout;
RH_H5_CHECK=all: one per file. Needs h5py; exit status 77 (skipped) without."""
import os
import sys
import tempfile
import unittest
from unittest import mock

try:
    import h5py
    import numpy as np
except ImportError:
    print("h5py or numpy is missing: skipped")
    sys.exit(77)

TESTS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, TESTS)
from rhtest import h5check, run   # noqa: E402


def make(d, n=5, extra=False, scale=1.0):
    os.makedirs(d)
    with h5py.File(os.path.join(d, "result.h5"), "w") as f:
        x = f.create_dataset("depth", data=np.arange(n, dtype="f8"))
        x.make_scale("depth")
        g = f.create_group("spectrum")
        i = g.create_dataset("I", data=scale * np.ones(n), dtype="f8")
        i.dims[0].attach_scale(x)
        i.attrs["units"] = "W"
        if extra:
            i.attrs["extra"] = 1


class Cache(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.dirs = {k: os.path.join(self.tmp.name, k) for k in "abcd"}
        make(self.dirs["a"])
        make(self.dirs["b"], scale=2.0)            # same layout, other values
        make(self.dirs["c"], n=6)                  # other shape
        make(self.dirs["d"], extra=True)           # other attributes
        run._H5_SEEN.clear()
        self.calls = []
        p = mock.patch.object(h5check, "check_file", lambda path: (self.calls.append(path), ([], []))[1])
        p.start()
        self.addCleanup(p.stop)

    def check(self, mode, keys):
        with mock.patch.dict(os.environ, {"RH_H5_CHECK": mode}):
            for k in keys:
                run.check_h5(self.dirs[k])
        return len(self.calls)

    def test_same_layout_once(self):
        self.assertEqual(self.check("1", "ab"), 1)
        self.assertEqual(self.check("1", "ab"), 1)        # and not again

    def test_other_layout_checked(self):
        self.assertEqual(self.check("1", "abcd"), 3)      # a=b, c, d

    def test_all(self):
        self.assertEqual(self.check("all", "abcdab"), 6)

    def test_unset(self):
        with mock.patch.dict(os.environ):
            os.environ.pop("RH_H5_CHECK", None)
            run.check_h5(self.dirs["a"])
        self.assertEqual(self.calls, [])

    def test_no_h5py_checks_every_file(self):
        with mock.patch.object(run, "h5_layout", lambda path: None):
            self.assertEqual(self.check("1", "aab"), 3)

    def test_problem_ends_the_test(self):
        with mock.patch.object(h5check, "check_file", lambda path: (["bad"], [])):
            with mock.patch.dict(os.environ, {"RH_H5_CHECK": "1"}):
                with self.assertRaises(SystemExit):
                    run.check_h5(self.dirs["a"])


if __name__ == "__main__":
    unittest.main()
