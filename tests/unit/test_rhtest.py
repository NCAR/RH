#!/usr/bin/env python3
"""Self-test of the readers and comparisons in tests/rhtest on synthetic files
(standard library only, no RH program needed): pops files with an NLTE and an
LTE block, spectrum.out of both layouts with the vacuum-to-air record that
tells them apart (Q-21), solveray output, rhtest.compare, the command line of
compare_spectra.py, and the small helpers run_tests.py relies on. The formats
are the ones of writespect_xdr.c etc. (see rhtest/output.py), written here
independently with struct."""
import os
import struct
import subprocess
import sys
import tempfile
import unittest

TESTS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, TESTS)
from rhtest import baseline, cli, compare, keywords, output, run, scratch, tree   # noqa: E402


def be(values):
    return struct.pack(f">{len(values)}d", *values)


class Files(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def write(self, name, data):
        p = os.path.join(self.tmp.name, name)
        with open(p, "wb") as f:
            f.write(data)
        return p

    # spectrum.out: Nspect, lambda, I[Nspect][n], bool + 200.0, then Q, U, V
    def spectrum(self, name, ns=3, n=4, polarized=False, scale=1.0, bump=None):
        lam = [400.0 + k for k in range(ns)]
        I = [scale * (1.0 + 0.1 * k + 0.01 * j) for k in range(ns) for j in range(n)]
        data = struct.pack(">i", ns) + be(lam) + be(I) + struct.pack(">id", 1, 200.0)
        if polarized:
            for s, base in enumerate((0.01, -0.02, 0.03)):
                arr = [base * (1.0 + k + 0.5 * j) for k in range(ns) for j in range(n)]
                if bump and bump[0] == "QUV"[s]:
                    arr[bump[1]] += bump[2]
                data += be(arr)
        return self.write(name, data), lam, I


class Readers(Files):
    def test_pops_nlte_and_lte(self):
        nl, ns = 3, 5
        nlte = [1.0 + k for k in range(nl * ns)]
        lte = [100.0 + k for k in range(nl * ns)]
        p = self.write("pops.X.out", b"\0" * 12 + struct.pack(">2i", nl, ns) + be(nlte) + be(lte))
        self.assertEqual(output.read_pops_array(p)[:2], (nl, ns))
        self.assertEqual(list(output.read_pops_array(p)[2]), nlte)
        self.assertEqual(list(output.read_pops_array(p, lte=True)[2]), lte)
        self.assertEqual(list(output.read_pops(p)), nlte)
        bad = self.write("pops.bad.out", b"\0" * 12 + struct.pack(">2i", nl, ns) + be(nlte))
        with self.assertRaises(ValueError):
            output.read_pops_array(bad)

    def test_spectrum_layouts(self):
        p, lam, I = self.spectrum("u.out")
        raw, l, arrs, ns = output.read_spectrum_file(p)
        self.assertEqual((ns, list(l), list(arrs["I"]), sorted(arrs)), (3, lam, I, ["I"]))
        q, lam, I = self.spectrum("p.out", polarized=True)
        raw, l, arrs, ns = output.read_spectrum_file(q)
        self.assertEqual(sorted(arrs), ["I", "Q", "U", "V"])
        self.assertEqual(list(arrs["I"]), I)
        self.assertAlmostEqual(arrs["V"][5], 0.03 * (1.0 + 1 + 0.5 * 1))
        # Q-21: the size of the polarized file also fits an unpolarized layout
        # with four times the data; only the record after I tells them apart
        with self.assertRaises(ValueError):
            output.read_spectrum_file(q, stokes=False)
        with self.assertRaises(ValueError):
            output.read_spectrum_file(p, stokes=True)
        self.assertEqual(sorted(output.read_spectrum_file(q, stokes=True)[2]), ["I", "Q", "U", "V"])
        short = self.write("s.out", b"\0\0")
        with self.assertRaises(Exception):
            output.read_spectrum_file(short)
        junk = self.write("j.out", struct.pack(">i", 3) + b"\0" * 100)
        with self.assertRaises(ValueError):
            output.read_spectrum_file(junk)

    def test_old_spectrum_readers(self):
        p, lam, I = self.spectrum("u.out", ns=3, n=4)
        l, rows = output.read_spectrum(p, 4)
        self.assertEqual((list(l), [list(r) for r in rows]), (lam, [I[0:4], I[4:8], I[8:12]]))
        q, lam, I = self.spectrum("p.out", ns=3, n=4, polarized=True)
        l, st = output.read_stokes_spectrum(q, 4)
        self.assertEqual([list(r) for r in st[0]], [I[0:4], I[4:8], I[8:12]])
        self.assertEqual(len(st), 4)

    def test_solveray(self):
        M = 3
        I, Q, U, V = ([s * (k + 1.0) for k in range(M)] for s in (1, 10, 100, 1000))
        data = be([0.5, 0.8]) + be(I) + struct.pack(">i", 0) + be(Q) + be(U) + be(V)
        p = self.write("spectrum_1", data)
        self.assertEqual([list(a) for a in output.read_solveray(p)], [I, Q, U, V])
        u = self.write("spectrum_2", be([0.5, 0.8]) + be(I) + struct.pack(">i", 0))
        self.assertEqual(list(output.read_solveray_intensity(u, M)), I)
        with self.assertRaises(ValueError):
            output.read_solveray(u)

    def test_doubles(self):
        p = self.write("J.dat", struct.pack("=3d", 1.0, 2.0, 3.0))
        self.assertEqual(list(output.read_doubles(p)), [1.0, 2.0, 3.0])
        with self.assertRaises(struct.error):
            output.doubles(b"\0" * 12, 0, 2)


class Compare(Files):
    def cmp(self, a, b, **kw):
        return compare.compare_spectra(a, b, **kw)

    def test_unpolarized(self):
        a, _, _ = self.spectrum("a.out")
        b, _, _ = self.spectrum("b.out", scale=1.0 + 1e-12)
        c, _, _ = self.spectrum("c.out", scale=1.0 + 1e-6)
        self.assertEqual(self.cmp(a, a, tol=1e-9), (0, "match (tol 1e-09): I=0.0e+00"))
        self.assertEqual(self.cmp(a, a, exact=True), (0, "byte-identical"))
        self.assertEqual(self.cmp(a, b, tol=1e-9)[0], 0)
        s, msg = self.cmp(a, c, tol=1e-9)
        self.assertEqual(s, 1)
        self.assertTrue(msg.startswith("MISMATCH (tol 1e-09): I=1.0e-06  worst I at lambda=40"), msg)
        s, msg = self.cmp(a, b, exact=True)
        self.assertEqual(s, 1)
        self.assertTrue(msg.startswith("NOT BYTE-IDENTICAL: ") and msg.endswith(" differing bytes"), msg)

    def test_polarized(self):
        a, _, _ = self.spectrum("a.out", polarized=True)
        b, _, _ = self.spectrum("b.out", polarized=True, bump=("V", 3, 3e-5))
        s, msg = self.cmp(a, b, tol=1e-9)
        self.assertEqual(s, 1)
        self.assertIn("I=0.0e+00  Q=0.0e+00  U=0.0e+00  V=", msg)
        self.assertEqual(self.cmp(a, a, tol=1e-9, stokes=True)[0], 0)
        s, msg = self.cmp(a, a, tol=1e-9, stokes=False)
        self.assertEqual(s, 2)
        self.assertTrue(msg.startswith("UNREADABLE: ") and "unpolarized layout" in msg, msg)

    def test_problems(self):
        a, _, _ = self.spectrum("a.out")
        b, _, _ = self.spectrum("b.out", ns=4)
        self.assertEqual(self.cmp(a, b)[0], 1)
        self.assertTrue(self.cmp(a, b)[1].startswith("WAVELENGTH GRID DIFFERS"))
        c, _, _ = self.spectrum("c.out", n=5)
        self.assertEqual(self.cmp(a, c)[1].split(":")[0], "SIZE DIFFERS")
        s, msg = self.cmp(a, os.path.join(self.tmp.name, "missing.out"))
        self.assertEqual(s, 2)
        self.assertTrue(msg.startswith("UNREADABLE: [Errno 2]"), msg)
        nan = self.write("n.out", struct.pack(">i", 3) + be([400.0, 401.0, 402.0]) +
                         be([float("nan")] + [1.0] * 11) + struct.pack(">id", 1, 200.0))
        self.assertEqual(self.cmp(a, nan), (1, "NON-FINITE VALUES in I"))

    def test_command_line(self):
        a, _, _ = self.spectrum("a.out", polarized=True)
        b, _, _ = self.spectrum("b.out", polarized=True, bump=("Q", 0, 1e-4))
        for args in (["--tol", "1e-9"], ["--tol", "1e-9", "--stokes"], ["--exact"],
                     ["--no-stokes"], ["--tol", "1"]):
            r = subprocess.run([sys.executable, "-I", os.path.join(TESTS, "compare_spectra.py"),
                                a, b, *args], stdout=subprocess.PIPE, universal_newlines=True)
            tol = float(args[args.index("--tol") + 1]) if "--tol" in args else 1e-8
            st = True if "--stokes" in args else (False if "--no-stokes" in args else None)
            status, msg = self.cmp(a, b, tol=tol, exact="--exact" in args, stokes=st)
            self.assertEqual((r.returncode, r.stdout), (status, msg + "\n"), args)


class CompareRay(Files):
    """compare_ray_files() and compare_tables(): the files of ray mode."""

    NH, NSPECT, NCOL, NSPACE = 2, 3, 2, 5
    NDATA = NSPECT * NCOL

    def ray(self, name, stokes=False, scale=1.0, bump=None, indices=(10, 100)):
        # header, I, count; per wavelength index, chi, S; Q, U, V
        out = be([-0.5, 0.5]) + be([scale * (1.0 + k) for k in range(self.NDATA)])
        out += struct.pack(">i", len(indices))
        for la in indices:
            out += struct.pack(">i", la) + be([scale * (2.0 + k) for k in range(self.NSPACE)]) + \
                be([scale * (3.0 + k) for k in range(self.NSPACE)])
        if stokes:
            q = [0.01 * (1 + k) for k in range(self.NDATA)]
            if bump:
                q[bump[0]] += bump[1]
            out += be(q) + be(q) + be(q)
        return self.write(name, out)

    def cmp(self, a, b, stokes=False, **kw):
        return compare.compare_ray_files(a, b, self.NH, self.NSPECT, stokes, **kw)

    def test_identical_and_layouts(self):
        for stokes in (False, True):
            for idx in ((10, 100), ()):
                a, b = self.ray("a", stokes, indices=idx), self.ray("b", stokes, indices=idx)
                self.assertEqual(self.cmp(a, b, stokes, exact=True), (0, "byte-identical"))
                self.assertEqual(self.cmp(a, b, stokes)[0], 0)

    def test_difference_is_found_in_every_part(self):
        a = self.ray("a", True)
        self.assertEqual(self.cmp(a, self.ray("b", True, scale=1.0 + 1e-3), True)[0], 1)    # I, chi, S
        self.assertEqual(self.cmp(a, self.ray("b", True, scale=1.0 + 1e-3), True, tol=1e-2)[0], 0)
        self.assertEqual(self.cmp(a, self.ray("b", True, bump=(2, 1e-3)), True)[0], 1)    # Q, U, V
        self.assertEqual(self.cmp(a, self.ray("b", True, bump=(2, 1e-3)), True, exact=True)[0], 1)
        self.assertEqual(self.cmp(a, self.ray("b", True, indices=(10, 101)), True)[0], 1)  # which wavelengths

    def test_header_and_size(self):
        a = self.ray("a")
        raw = bytearray(output.read_bytes(a))
        raw[0] ^= 0x01                                     # a different mux in the last bit
        b = self.write("b", bytes(raw))
        self.assertEqual(self.cmp(a, b, tol=1.0)[0], 1)    # the header is exact at any tolerance
        self.assertEqual(self.cmp(a, self.ray("c", indices=(10,)))[0], 1)
        self.assertEqual(self.cmp(self.write("d", b"\0" * 10), self.write("e", b"\1" * 10))[0], 2)

    def test_tables(self):
        a = self.write("a.asc", b"2\n 400 1.0 0 0 0\n 401 2.0 0 0 0\n")
        b = self.write("b.asc", b"2\n 400 1.0 0 0 0\n 401 2.00001 0 0 0\n")
        self.assertEqual(compare.compare_tables(a, a, exact=True)[0], 0)
        self.assertEqual(compare.compare_tables(a, b, exact=True)[0], 1)
        self.assertEqual(compare.compare_tables(a, b, tol=1e-4)[0], 0)
        self.assertEqual(compare.compare_tables(a, b, tol=1e-7)[0], 1)
        c = self.write("c.asc", b"1\n 400 1.0 0 0 0\n")
        self.assertEqual(compare.compare_tables(a, c)[0], 1)


class CompareDirs(Files):
    """compare_dirs (run_tests.py --exact-all)"""

    def tree(self, name, files):
        d = os.path.join(self.tmp.name, name)
        for rel, data in files.items():
            p = os.path.join(d, rel)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "wb") as f:
                f.write(data)
        return d

    def test_identical_and_excluded(self):
        a = self.tree("a", {"x.out": b"abc", "log.log": b"1", "sub/y.dat": b"zz"})
        b = self.tree("b", {"x.out": b"abc", "log.log": b"2", "sub/y.dat": b"zz"})
        ok, text, lines = compare.compare_dirs(a, b, exclude=["log.log"], required=())
        self.assertTrue(ok, text)
        self.assertEqual(text, "2 files compared, 2 identical, 0 differing, 0 missing, "
                               "0 symlinks skipped")
        self.assertEqual(lines, [])
        ok, text, lines = compare.compare_dirs(a, b, required=())
        self.assertFalse(ok)
        self.assertIn("differs: log.log", lines[0])

    def test_one_byte_and_sizes(self):
        a = self.tree("a", {"x.out": b"abcdef"})
        b = self.tree("b", {"x.out": b"abcXef"})
        ok, text, lines = compare.compare_dirs(a, b, required=())
        self.assertFalse(ok)
        self.assertIn("first difference at offset 3", lines[0])
        c = self.tree("c", {"x.out": b"abcdefg"})
        ok, text, lines = compare.compare_dirs(a, c, required=())
        self.assertFalse(ok)
        self.assertIn("baseline 6 bytes, candidate 7 bytes, first difference at offset 6", lines[0])

    def test_missing_and_allowed(self):
        a = self.tree("a", {"x.out": b"1", "stats.dat": b"s"})
        b = self.tree("b", {"x.out": b"1"})
        ok, text, lines = compare.compare_dirs(a, b, required=())
        self.assertFalse(ok)
        self.assertIn("missing: stats.dat (only in baseline", lines[0])
        ok, text, lines = compare.compare_dirs(a, b, allow_missing=["stats.*"], required=())
        self.assertTrue(ok, text)
        self.assertIn("1 one-sided, allowed", text)


    def test_exclusion_anchored_at_root(self):
        a = self.tree("a", {"log.log": b"1", "sub/log.log": b"1"})
        b = self.tree("b", {"log.log": b"2", "sub/log.log": b"2"})
        ok, text, lines = compare.compare_dirs(a, b, exclude=["log.log"], required=())
        self.assertFalse(ok)
        self.assertEqual(len(lines), 1)
        self.assertIn("differs: " + os.path.join("sub", "log.log"), lines[0])

    def test_nothing_compared_fails(self):
        a = self.tree("a", {"spectrum.out": b"1"})
        ok, text, lines = compare.compare_dirs(a, os.path.join(self.tmp.name, "nope"))
        self.assertFalse(ok)
        self.assertIn("does not exist", lines[0])
        empty = self.tree("e", {})
        os.makedirs(empty, exist_ok=True)
        ok, text, lines = compare.compare_dirs(empty, empty)
        self.assertFalse(ok)
        self.assertTrue(any("no files in the baseline" in l for l in lines))
        only_log = self.tree("l", {"log.log": b"x"})
        ok, text, lines = compare.compare_dirs(only_log, only_log, exclude=["log.log"])
        self.assertFalse(ok)
        self.assertTrue(any("no files in the candidate" in l for l in lines))

    def test_required_spectrum(self):
        a = self.tree("a", {"x.out": b"1"})
        b = self.tree("b", {"x.out": b"1", "spectrum.out": b"2"})
        ok, text, lines = compare.compare_dirs(a, a)
        self.assertFalse(ok)
        self.assertIn("required file spectrum.out", lines[0])
        ok, text, lines = compare.compare_dirs(a, b)
        self.assertFalse(ok)
        self.assertTrue(any("baseline: no, candidate: yes" in l for l in lines))
        ok, text, lines = compare.compare_dirs(b, b)
        self.assertTrue(ok, lines)

    def test_symlinks(self):
        a = self.tree("a", {"spectrum.out": b"1"})
        b = self.tree("b", {"spectrum.out": b"1"})
        os.symlink("../x", os.path.join(a, "Atoms"))
        os.symlink("../x", os.path.join(b, "Atoms"))
        ok, text, lines = compare.compare_dirs(a, b)
        self.assertTrue(ok, lines)
        self.assertIn("1 symlinks skipped", text)
        os.symlink("../y", os.path.join(a, "Atmos"))
        ok, text, lines = compare.compare_dirs(a, b)
        self.assertFalse(ok)
        self.assertIn("symlink differs: Atmos", lines[0])
        os.symlink("../z", os.path.join(b, "Atmos"))
        ok, text, lines = compare.compare_dirs(a, b)
        self.assertFalse(ok)
        self.assertIn("baseline -> ../y, candidate -> ../z", lines[0])


class Helpers(Files):
    def test_has_stokes_input(self):
        for text, expect in (("  STOKES_INPUT = field.B\n", True), ("STOKES_INPUT = none\n", False),
                             ("STOKES_INPUT=none # no field\n", False),
                             ("  STOKES_INPUT = nonexistent.B\n", True),
                             ("# STOKES_INPUT = field.B\n", False), ("N_THREADS = 1\n", False)):
            p = self.write("keyword.input", text.encode())
            self.assertEqual(keywords.has_stokes_input(p), expect, text)

    def test_log_problem(self):
        for text, expect in (("all fine\n", ""), ("x\nERROR TERMINATING_ERROR: boom\nnext\nmore\n",
                                                  "ERROR TERMINATING_ERROR: boom next "),
                             ("x NAN y\n", "NaN in log"), ("nan values\n", ""),
                             ("Segmentation fault\n", "Segmentation fault "),
                             ("seg\nSegmentation\nrt: runtime error: y\n", "rt: runtime error: y ")):
            p = self.write("log.log", text.encode())
            self.assertEqual(run.log_problem(p), expect, text)
        p = self.write("log.log", ("A" * 200 + " runtime error\n").encode())
        self.assertEqual(len(run.log_problem(p)), 150)

    def test_peak_rss(self):
        d = self.tmp.name
        self.assertIsNone(run.peak_rss_mb(d))
        if sys.platform != "darwin":
            with open(os.path.join(d, "time.txt"), "w") as f:
                f.write("\tMaximum resident set size (kbytes): 102400\n")
            self.assertEqual(run.peak_rss_mb(d), 100)
            with open(os.path.join(d, "time.txt"), "w") as f:
                f.write("\tExit status: 0\n")
            self.assertIsNone(run.peak_rss_mb(d))


class Programs(Files):
    """Which programs a tree has (tree.py) and rh with a geometry and a mode (cli.py), Q-73 c2."""

    def make(self, *names):
        for n in names:
            p = os.path.join(self.tmp.name, n)
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "w") as f:
                f.write("#!/bin/sh\n")
            os.chmod(p, 0o755)
        return self.tmp.name

    def test_resolution(self):
        old = self.make("rhf1d/rhf1d", "rhsc2d/rhsc2d", "rhsc3d/rhsc3d")
        self.assertEqual(tree.program_kind(old), "old")
        self.assertEqual(tree.missing_programs(old), [])
        self.assertEqual(tree.program(old, "2d"), os.path.join(old, "rhsc2d", "rhsc2d"))
        self.assertEqual(tree.missing_programs(old, "rh"), [os.path.join(old, "rh")])
        both = self.make("rh")
        self.assertEqual(tree.program_kind(both), "rh")                   # auto: rh if there is one
        self.assertEqual(tree.program_kind(both, "old"), "old")           # a build of c1 has both
        p = tree.program(both, "3d", mode="ray")
        self.assertEqual((str(p), p.prefix), (os.path.join(both, "rh"), ("--geometry=plane_3d", "--mode=ray")))
        self.assertEqual(tree.program(both, "1d", "old"), os.path.join(both, "rhf1d", "rhf1d"))
        with self.assertRaises(ValueError):
            tree.program_kind(both, "new")
        r = tree.ray_program(both, "2d")                                   # ray mode: rh with --mode=ray
        self.assertEqual((str(r), r.prefix), (os.path.join(both, "rh"), ("--geometry=plane_2d", "--mode=ray")))
        self.assertEqual(tree.ray_program(both, "1d", "old"), os.path.join(both, "rhf1d", "solveray"))

    def test_directory_named_rh_is_no_program(self):
        d = self.make("rh/other")        # (the library has no directory of this name, but a tree might)
        self.assertFalse(tree.has_rh(d))

    def test_cli_names(self):
        a = cli.parse(required=("rhf1d", "solveray2d"), optional=("gcheck1d",),
                      argv=["--rh", "x/rh", "--src", "."])
        self.assertEqual(os.path.basename(a.rh), "rh")
        self.assertEqual(cli.argv(a.rhf1d, "-i", "k"), [a.rh, "--geometry=plane_1d", "-i", "k"])
        self.assertEqual(cli.argv(a.solveray2d), [a.rh, "--geometry=plane_2d", "--mode=ray"])
        self.assertEqual(cli.argv(a.gcheck1d, "--steps", "3")[1:3], ["--geometry=plane_1d", "--mode=gcheck"])
        self.assertEqual(cli.argv("/bin/true"), ["/bin/true"])

    def test_execute_honours_the_prefix(self):
        d = self.make("echo.sh")
        with open(os.path.join(d, "echo.sh"), "w") as f:
            f.write("#!/bin/sh\necho \"$@\"\n")
        r = run.execute(cli.Prog(os.path.join(d, "echo.sh"), "2d", "gcheck"), d, args=("x",), log=None)
        self.assertEqual(r.stdout.strip(), "--geometry=plane_2d --mode=gcheck x")


class SavedBaselineCalls(unittest.TestCase):
    """rhtest.baseline (Q-82): saving a call, finding it again only when the program and the
    contents of the directory before the call are the same, restoring."""

    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work, self.d = os.path.join(tmp.name, "work"), os.path.join(tmp.name, "run")
        os.makedirs(self.work)
        os.makedirs(os.path.join(self.d, "sub"))
        for n, t in (("a.txt", "in"), ("sub/b.txt", "deep")):
            with open(os.path.join(self.d, n), "w") as f:
                f.write(t)
        os.symlink("a.txt", os.path.join(self.d, "link"))

    def test_digest_follows_contents_not_times(self):
        before = baseline.dir_digest(self.d)
        os.utime(os.path.join(self.d, "a.txt"), (1, 1))
        self.assertEqual(baseline.dir_digest(self.d), before)
        with open(os.path.join(self.d, "sub", "b.txt"), "a") as f:
            f.write("x")
        self.assertNotEqual(baseline.dir_digest(self.d), before)

    def test_save_find_restore(self):
        before = baseline.dir_digest(self.d)
        with open(os.path.join(self.d, "out"), "w") as f:       # what the call writes
            f.write("result")
        baseline.save(self.work, "base_x", 0, self.d, 1, "P", before)
        ok = lambda rc: 0 <= rc <= 63
        found = baseline.find(self.work, "base_x", 0, "P", before, ok)
        self.assertEqual(found[0], 1)
        self.assertIsNone(baseline.find(self.work, "base_x", 1, "P", before, ok))        # no such call
        self.assertIsNone(baseline.find(self.work, "base_x", 0, "Q", before, ok))        # another program
        self.assertIsNone(baseline.find(self.work, "base_x", 0, "P", "0" * 64, ok))      # other inputs
        # a directory that differs now is made to be the saved one again, links included
        with open(os.path.join(self.d, "out"), "w") as f:
            f.write("changed")
        os.remove(os.path.join(self.d, "a.txt"))
        baseline.restore(self.d, found[1])
        with open(os.path.join(self.d, "out")) as f:
            self.assertEqual(f.read(), "result")
        self.assertEqual(os.readlink(os.path.join(self.d, "link")), "a.txt")
        self.assertTrue(os.path.isfile(os.path.join(self.d, "a.txt")))

    def test_failed_and_partial_calls_are_not_restored(self):
        before = baseline.dir_digest(self.d)
        baseline.save(self.work, "f", 0, self.d, 70, "P", before)                         # a fatal error
        self.assertIsNone(baseline.find(self.work, "f", 0, "P", before, lambda rc: 0 <= rc <= 63))
        baseline.save(self.work, "p", 0, self.d, 0, "P", before)
        os.remove(os.path.join(self.work, baseline.SAVED, "p", "0", "rc"))                # no rc: partial
        self.assertIsNone(baseline.find(self.work, "p", 0, "P", before, lambda rc: True))

    def test_resave_of_a_restored_call_links_the_files(self):
        before = baseline.dir_digest(self.d)
        baseline.save(self.work, "n", 0, self.d, 0, "P", before)
        src = os.path.join(self.work, baseline.SAVED, "n", "0", "dir")
        other = os.path.join(os.path.dirname(self.work), "work2")
        os.makedirs(other)
        baseline.save(other, "n", 0, self.d, 0, "P", before, from_dir=src)
        a, b = os.path.join(src, "a.txt"), os.path.join(other, baseline.SAVED, "n", "0", "dir", "a.txt")
        self.assertTrue(os.path.samefile(a, b))
        self.assertIsNotNone(baseline.find(other, "n", 0, "P", before, lambda rc: True))

    def test_save_is_best_effort(self):
        before = baseline.dir_digest(self.d)
        blocker = os.path.join(self.work, baseline.SAVED, "x")      # a file where the directory goes
        os.makedirs(os.path.dirname(blocker))
        open(blocker, "w").close()
        self.assertFalse(baseline.save(self.work, "x", 0, self.d, 0, "P", before))
        self.assertTrue(os.path.isfile(blocker))
        # a failure part-way: the partial directory is removed
        orig = baseline.shutil.copytree
        def boom(*a, **kw):
            raise OSError("disk full")
        baseline.shutil.copytree = boom
        try:
            self.assertFalse(baseline.save(self.work, "y", 0, self.d, 0, "P", before))
        finally:
            baseline.shutil.copytree = orig
        self.assertFalse(os.path.lexists(os.path.join(self.work, baseline.SAVED, "y", "0")))
        self.assertIsNone(baseline.find(self.work, "y", 0, "P", before, lambda rc: True))


class BaselineCallKey(unittest.TestCase):
    """run_tests.Suite.call_key (Q-82): the program and its whole argument vector."""

    def test_arguments_are_in_the_key(self):
        sys.path.insert(0, os.path.join(TESTS))
        import run_tests
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        prog = os.path.join(tmp.name, "rh")
        with open(prog, "w") as f:
            f.write("x")
        suite = run_tests.Suite.__new__(run_tests.Suite)
        suite.work, suite.rundir = os.path.join(tmp.name, "w"), os.path.join(tmp.name, "w", "r1")
        suite.baseline_converted = False

        class P(str):
            prefix = ()

        def key(*prefix, rundir=None):
            p = P(prog)
            p.prefix = prefix
            suite.program = lambda *a, **k: p
            suite.rundir = rundir or suite.rundir
            return suite.call_key("b", "1d")

        k = key("--geometry=1d")
        self.assertEqual(k, key("--geometry=1d"))
        self.assertNotEqual(k, key("--geometry=2d"))
        self.assertNotEqual(key("--mode=ray"), key())
        # a path under the run directory is the same call in another work directory
        self.assertEqual(key("-i", suite.rundir + "/x"), key("-i", suite.rundir + "/x", rundir=suite.rundir))


    def test_converter_is_in_the_key_of_a_converted_baseline(self):
        """Q-121: with --baseline-converted the hash of the candidate's converter and its arguments are in the key"""
        sys.path.insert(0, os.path.join(TESTS))
        import run_tests
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        prog, conv = os.path.join(tmp.name, "rh"), os.path.join(tmp.name, "cand", "rh-convert")
        os.makedirs(os.path.dirname(conv))
        for path, text in ((prog, "x"), (conv, "converter v1")):
            with open(path, "w") as f:
                f.write(text)
        os.chmod(conv, 0o755)
        suite = run_tests.Suite.__new__(run_tests.Suite)
        suite.work, suite.rundir = os.path.join(tmp.name, "w"), os.path.join(tmp.name, "w", "r1")
        suite.cand_bin = os.path.dirname(conv)
        suite.program = lambda *a, **k: prog
        suite.baseline_converted = False
        plain = suite.call_key("b", "1d")
        suite.baseline_converted = True
        k1 = suite.call_key("b", "1d")
        self.assertNotEqual(plain, k1)
        self.assertEqual(k1, suite.call_key("b", "1d"))
        self.assertNotEqual(k1, suite.call_key("b", "2d"))        # (--geometry=plane_2d)
        self.assertNotEqual(k1, suite.call_key("b", "1d", ray=True))
        with open(conv, "w") as f:
            f.write("converter v2")
        self.assertNotEqual(k1, suite.call_key("b", "1d"))      # a changed converter: another key


class Converters(Files):
    """tree.converter_kind / converter_argv / reads_toml (Q-121): rh-convert, else rh --convert, else none"""

    def script(self, d, name, text):
        p = os.path.join(d, name)
        with open(p, "w") as f:
            f.write("#!/bin/sh\n" + text)
        os.chmod(p, 0o755)
        return p

    def test_detection(self):
        d = lambda n: os.path.join(self.tmp.name, n)       # noqa: E731
        for n in ("none", "convert", "rh_convert", "old_rh"):
            os.mkdir(d(n))
        self.script(d("none"), "rhf1d", "")                   # an old tree: no rh at all
        self.script(d("convert"), "rh", "echo 'Usage: rh\n -i FILE  a TOML configuration\n --convert  write TOML'\n")
        self.script(d("rh_convert"), "rh", "echo 'TOML --convert'\n")
        self.script(d("rh_convert"), "rh-convert", "")
        self.script(d("old_rh"), "rh", "echo 'Usage: rh keywords only'\n")
        self.assertEqual(tree.converter_kind(d("none")), "none")
        self.assertEqual(tree.converter_kind(d("convert")), "rh --convert")
        self.assertEqual(tree.converter_kind(d("rh_convert")), "rh-convert")        # preferred
        self.assertEqual(tree.converter_kind(d("old_rh")), "none")
        self.assertFalse(tree.reads_toml(d("none")))
        self.assertTrue(tree.reads_toml(d("convert")))
        self.assertFalse(tree.reads_toml(d("old_rh")))
        self.assertIsNone(tree.converter_argv(d("none"), "1d"))
        self.assertEqual(tree.converter_argv(d("rh_convert"), "2d", "ray", "s.h5"),
                         [d("rh_convert") + "/rh-convert", "--geometry=plane_2d", "--mode=ray", "--to-state=s.h5"])
        self.assertEqual(tree.converter_argv(d("convert"), "1d"),
                         [d("convert") + "/rh", "--geometry=plane_1d", "--convert"])
        self.assertEqual(tree.converter_argv(d("convert"), "3d", "ray"),
                         [d("convert") + "/rh", "--geometry=plane_3d", "--mode=ray", "--convert"])


class ScratchFiles(Files):
    """rhtest/scratch.py on headed scratch files made here with struct (the layout of src/io/scratchfile.h)"""
    NSPACE = 2
    HAS = (0, 1, 0)          # hasline per wavelength
    POL = (0, 1, 0)          # ispolarized per wavelength
    BLOCKS = [(0, 3), (3, 9), (12, 9), (21, 9), (30, 9), (39, 3)]   # 2 rays, Stokes, no magneto-optical

    def header(self, kind, valuesize, recsize, reccount, nspect, flags=b"", bom=0x01020304, version=1):
        hs = scratch.header_size(nspect)
        raw = bytearray(hs)
        raw[:10] = b"RHSCRATCH\0"
        struct.pack_into("<IIIIiI", raw, 16, version, kind, bom, valuesize, 100, hs)
        struct.pack_into("<QQ", raw, 40, recsize, reccount)
        struct.pack_into("<iiiiII", raw, 56, 2, 0, 1, 0, nspect, self.NSPACE)
        raw[240:240 + len(flags)] = flags
        return raw

    def background(self, name, count=None):
        flags = bytes(h | (2 * p) for h, p in zip(self.HAS, self.POL))
        nrec = sum(n for _, n in self.BLOCKS)
        raw = self.header(1, 4, self.NSPACE * 4, nrec if count is None else count, 3, flags)
        records = bytes(i % 251 for i in range(nrec * self.NSPACE * 4))   # record r is bytes 8r .. 8r+7 of this
        return self.write(name, bytes(raw) + records), records

    def test_header_and_blocks(self):
        path, _ = self.background("bg.dat")
        h = scratch.read_header(path)
        self.assertEqual((h["kind"], h["valuesize"], h["Nrays"], h["Stokes"], h["Nspect"], h["reccount"]),
                         ("background", 4, 2, 1, 3, 42))
        self.assertEqual(h["hasline"], [False, True, False])
        self.assertEqual(h["ispolarized"], [False, True, False])
        self.assertEqual(scratch.blocks(h), self.BLOCKS)
        self.assertEqual(scratch.offsets(h), [4096 + 8 * first for first, _ in self.BLOCKS])
        self.assertEqual(scratch.file_end(h), 4096 + 8 * 42)

    def test_big_blocks_start_on_a_page(self):
        h = scratch.read_header(self.background("bg.dat")[0])
        h["recsize"] = 4096                   # blocks of 3 and 9 records: 12 KiB and 36 KiB
        self.assertEqual(scratch.offsets(h)[:2], [4096, 4096 + 3 * 4096])
        h["recsize"] = 30001                  # blocks of 90 KB and more: each starts on a page
        off = scratch.offsets(h)
        self.assertTrue(all(o % 4096 == 0 for o in off))

    def test_logical_content_and_comparison(self):
        path, records = self.background("background.dat")
        self.assertEqual(scratch.logical_bytes(path), records)
        plain = self.write("plain.dat", records)         # a keyword run's file
        self.assertEqual(scratch.same_content(path, plain), (True, "%d bytes" % len(records)))
        self.assertEqual(scratch.identical(path, plain)[0], True)
        self.assertEqual(scratch.identical(plain, plain)[0], True)
        bad = bytearray(records)
        bad[100] ^= 1
        other = self.write("other.dat", bytes(bad))
        ok, why = scratch.same_content(path, other)
        self.assertFalse(ok)
        self.assertIn("offset 100", why)
        self.assertFalse(scratch.same_content(path, self.write("short.dat", records[:-8]))[0])
        self.assertFalse(scratch.identical(path, other)[0])

    def test_records_are_decoded(self):
        path, records = self.background("bg.dat")
        decoded = scratch.background_records(path)
        self.assertEqual([f for f, _ in decoded], [f for f, _ in self.BLOCKS])
        self.assertEqual(len(decoded[1][1]), 9)
        self.assertEqual(len(decoded[1][1][0]), self.NSPACE)
        self.assertEqual(decoded[0][1][0].tobytes(), records[:8])

    def test_headerless_and_bad_headers(self):
        self.assertIsNone(scratch.read_header(self.write("none.dat", bytes(300))))
        self.assertIsNone(scratch.read_header(self.write("tiny.dat", b"RH")))
        raw = bytearray(self.header(1, 4, 8, 1, 3))
        raw[24:28] = struct.pack(">I", 0x01020304)
        with self.assertRaisesRegex(ValueError, "other byte order"):
            scratch.read_header(self.write("be.dat", bytes(raw)))
        with self.assertRaisesRegex(ValueError, "header version"):
            scratch.read_header(self.write("v2.dat", bytes(self.header(1, 4, 8, 1, 3, version=2))))
        raw = bytearray(self.header(1, 4, 8, 1, 3))
        struct.pack_into("<I", raw, 36, 8192)
        with self.assertRaisesRegex(ValueError, "header size"):
            scratch.read_header(self.write("hs.dat", bytes(raw)))

    def brs(self, name, table, nspect=3, layout=(1, 2, 0, 1, 0)):
        ints = [0, 5]
        raw = struct.pack(">ii", *ints) + b"atmos\0\0\0" + struct.pack(">ii", self.NSPACE, nspect)
        raw += struct.pack(">%di" % (2 * nspect), *([0, 0] * nspect))
        raw += struct.pack(">%di" % len(table), *table) + struct.pack(">ii", 4, 100) + struct.pack(">5i", *layout)
        return self.write(name, raw)

    def test_index_table_and_pairing_by_index(self):
        path, records = self.background("background.dat")
        h = scratch.read_header(path)
        table = scratch.recno_table(h)
        self.assertEqual(table, [0, 0, 0, 0, 3, 12, 21, 30, 39, 39, 39, 39])
        brs = self.brs("brs.out", table)
        self.assertEqual(scratch.read_brs(brs)["table"], table)
        # a keyword run whose workers finished in another order: blocks permuted, its index says where they are
        rb = self.NSPACE * 4
        order = [(39, 3), (3, 9), (21, 9), (0, 3), (12, 9), (30, 9)]    # (first, nrec) in file order
        newpos, data = {}, b""
        for first, nrec in order:
            newpos[first] = len(data) // rb
            data += records[first * rb:(first + nrec) * rb]
        d2 = os.path.join(self.tmp.name, "kw")
        os.mkdir(d2)
        with open(os.path.join(d2, "background.dat"), "wb") as f:
            f.write(data)
        with open(os.path.join(d2, "brs.out"), "wb") as f:
            f.write(open(self.brs("brs2.out", [newpos[r] for r in table]), "rb").read())
        self.assertFalse(scratch.same_content(path, os.path.join(d2, "background.dat"))[0])   # not by order
        self.assertTrue(scratch.same_by_index(path, os.path.join(d2, "background.dat"))[0])
        self.assertTrue(scratch.identical(path, os.path.join(d2, "background.dat"))[0])
        bad = bytearray(data)
        bad[5] ^= 1
        with open(os.path.join(d2, "background.dat"), "wb") as f:
            f.write(bad)
        ok, why = scratch.same_by_index(path, os.path.join(d2, "background.dat"))
        self.assertFalse(ok)
        self.assertIn("wavelength 2", why)      # the first block of the file is that of wavelength 2

    def test_imu_and_names(self):
        rows = struct.pack("<6d", *range(6))
        raw = self.header(3, 8, self.NSPACE * 8, 3, 0)
        path = self.write("Imu.dat", bytes(raw) + rows)
        self.assertEqual([list(r) for r in scratch.imu_rows(path)], [[0.0, 1.0], [2.0, 3.0], [4.0, 5.0]])
        self.assertEqual(scratch.logical_bytes(path), rows)
        with self.assertRaises(ValueError):
            scratch.background_records(path)
        for name in ("background.dat", "x/PRD_CA_3-0.dat", "Imu.dat", "background.ray"):
            self.assertTrue(scratch.is_scratch_name(name), name)
        for name in ("brs.out", "spectrum.out", "J.dat"):
            self.assertFalse(scratch.is_scratch_name(name), name)

    def test_add_imu_header(self):
        rows = struct.pack("<6d", *range(6))
        plain = self.write("Imu.plain", rows)
        dst = os.path.join(self.tmp.name, "Imu.dat")
        scratch.add_imu_header(plain, dst, 2)
        h = scratch.read_header(dst)
        self.assertEqual((h["kind"], h["reccount"], h["recsize"], h["Nspace"]), ("imu", 3, 16, 2))
        self.assertEqual(scratch.logical_bytes(dst), rows)
        with self.assertRaises(ValueError):
            scratch.add_imu_header(plain, dst, 4)

    def test_compare_dirs_by_logical_content(self):
        path, records = self.background("bg.dat")
        a, b = os.path.join(self.tmp.name, "A"), os.path.join(self.tmp.name, "B")
        for d in (a, b):
            os.mkdir(d)
            with open(os.path.join(d, "spectrum.out"), "wb") as f:
                f.write(b"x")
        shutil_copy = lambda src, dst: open(dst, "wb").write(open(src, "rb").read())   # noqa: E731
        shutil_copy(path, os.path.join(a, "background.dat"))
        with open(os.path.join(b, "background.dat"), "wb") as f:
            f.write(records)
        ok, summary, lines = compare.compare_dirs(b, a)
        self.assertTrue(ok, lines)
        with open(os.path.join(b, "background.dat"), "wb") as f:
            f.write(records[:-1] + b"\xff")
        ok, summary, lines = compare.compare_dirs(b, a)
        self.assertFalse(ok)
        self.assertIn("headed scratch file", lines[0])


if __name__ == "__main__":
    unittest.main()
