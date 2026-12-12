#!/usr/bin/env python3
"""Self-test of the quantity reader (rhtest.quantities), the schema it names things
by (rhtest.schema, docs/OUTPUT.md) and the comparison by value (rhtest.compare:
compare_quantities, compare_dirs by_value) on synthetic run directories written here
with struct, independently of the reader (the formats are those of the writers in
src/io and src/geometry, see docs/OUTPUT.md). Needs numpy; exit status 77 (ctest: skipped)
without it."""
import os
import struct
import sys
import tempfile
import unittest

try:
    import numpy as np
except ImportError:
    print("numpy is not installed: skipped")
    sys.exit(77)

TESTS = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, TESTS)
from rhtest import compare, quantities, schema      # noqa: E402

NSPECT, NRAYS, NLEV = 4, 2, 3


def be(values):
    return struct.pack(">%dd" % len(values), *values)


def bi(*values):
    return struct.pack(">%di" % len(values), *values)


def cs(s):
    """An XDR counted string as xdr_counted_string writes it (short length, then string)."""
    if not s:
        return bi(0)
    b = s.encode()
    return bi(len(s)) + bi(len(b)) + b + b"\0" * (-len(b) % 4)


def ramp(n, start=1.0, step=0.5):
    return [start + step * i for i in range(n)]


def write_run(d, kind="1d", magnetic=False, air=False, polarized=False):
    """A small run directory of the geometry kind ('1d', '2d', '3d'). Returns the dimensions
    (nx, ny, nz) of the grid (1-D: nz = Ndep)."""
    nx, ny, nz = {"1d": (1, 1, 5), "2d": (3, 1, 4), "3d": (3, 2, 4)}[kind]
    nspace = nx * ny * nz
    cols = {"1d": 1, "2d": nx, "3d": nx * ny}[kind]
    out = {}
    if kind == "1d":
        out["geometry.out"] = (bi(0, NRAYS, nz) + be(ramp(NRAYS)) + be(ramp(NRAYS, 0.1, 0.1)) + be(ramp(nz, 0, 1e5))
                               + be(ramp(nz, 1, 1)) + be(ramp(nz, 2, 1)) + be(ramp(nz, 0, 10)))
    elif kind == "2d":
        out["geometry.out"] = (bi(1, NRAYS, nx, nz, 0) + be(ramp(NRAYS)) + be(ramp(NRAYS, 2)) + be(ramp(NRAYS, 3))
                               + be(ramp(nx, 0, 1e5)) + be(ramp(nz, 0, 2e5)) + be(ramp(nspace, 0, 3))
                               + be(ramp(nspace, 1, 3)))
    else:
        out["geometry.out"] = (bi(3, NRAYS, nx, ny, nz, 0) + be(ramp(NRAYS)) + be(ramp(NRAYS, 2)) + be(ramp(NRAYS, 3))
                               + be([1e5, 2e5]) + be(ramp(nz, 0, 2e5)) + be(ramp(nspace, 0, 3))
                               + be(ramp(nspace, 1, 3)) + be(ramp(nspace, 2, 3)))
    out["input.out"] = bi(1, 0, 0, 2, 1) + be([0.5]) + bi(1, 0)
    atm = (bi(NLEV, 2, 0) + be(ramp(nspace, 5000, 1)) + be(ramp(nspace, 1e20, 1e18)) + be(ramp(nspace, 1e3, 1))
           + be(ramp(NLEV * nspace, 1e10, 1e9)) + cs("atmosphere ID") + cs("H ") + be([1.008, 1.0])
           + cs("He") + be([4.0, 0.085]))
    if magnetic:
        atm += bi(1) + be(ramp(nspace)) + be(ramp(nspace, 2)) + be(ramp(nspace, 3))
    else:
        atm += bi(0)
    out["atmos.out"] = atm
    n_i = NSPECT * NRAYS * cols
    spec = bi(NSPECT) + be(ramp(NSPECT, 400, 1)) + be(ramp(n_i, 1, 0.01)) + bi(int(air)) + be([200.0])
    if polarized:
        for k in range(3):
            spec += be(ramp(n_i, 0.1 * (k + 1), 0.001))
    out["spectrum.out"] = spec
    out["flux.out"] = be(ramp(NSPECT * cols, 10, 0.1))
    # J.dat is native-endian: little here, input.out says big_endian = 0
    out["J.dat"] = struct.pack("<%dd" % (NSPECT * nspace), *ramp(NSPECT * nspace, 3, 0.01))
    # atom CA: 3 levels, 2 lines, 2 continua (one hydrogenic, one tabulated), 1 fixed transition
    atom = bi(1, 3, 2, 2, 1) + be([4e-6, 40.08]) + cs("lvl a") + cs("lvl b") + cs("lvl c")
    atom += be([2, 4, 6]) + be([0, 1e-19, 2e-19]) + bi(0, 1, 1)
    for (i, j, l0, shape, x) in ((0, 1, 393.4, 2, 1.5e8), (0, 2, 396.8, 1, 1.4e8)):
        atom += bi(0, i, j, 20, 5) + be([l0]) + bi(shape) + be([x])
    for (i, j, l0, shape, x) in ((1, 2, 100.0, 3, 1e-21), (0, 2, 200.0, 4, 2e-21)):
        atom += bi(1, i, j, 6, 0) + be([l0]) + bi(shape) + be([x])
    atom += be([100.0]) + be(ramp(6, 150, 10)) + be(ramp(6, 1e-21, 1e-22))
    atom += bi(0, 1, 0, 1) + be([500.0, 1.0, 5000.0])
    out["atom.CA.out"] = atom
    out["pops.CA.out"] = cs("atmosphere ID") + bi(3, nspace) + be(ramp(3 * nspace, 1e6, 1e3)) + be(ramp(3 * nspace, 2e6, 1e3))
    out["radrate.CA.out"] = be(ramp(2 * 4 * nspace, 0.5, 0.25))
    out["collrate.CA.out"] = be(ramp(9 * nspace, 7, 0.5))
    out["damping.CA.out"] = be(ramp(3 * nspace, 0.01, 0.01))
    # molecules: H2 (Nv = 2, NJ = 3) and CO (no levels), then nHmin
    mol = bi(2) + cs("H2") + bi(2, 3) + be([7e-19, 3000.0, 9000.0]) + be(ramp(nspace, 1e15, 1e12)) + be(ramp(6, 1e-20, 1e-21))
    mol += cs("CO") + bi(0, 0) + be([1.8e-18, 2000.0, 9000.0]) + be(ramp(nspace, 1e13, 1e10))
    out["molecules.out"] = mol + be(ramp(nspace, 1e10, 1e8))
    out["pops_mol.H2.out"] = cs("atmosphere ID") + bi(2, nspace) + be(ramp(2 * nspace, 1e14, 1e11)) + be(ramp(2 * nspace, 2e14, 1e11))
    # opacity: wavelength 1 and 3 have active transitions (static, so one record each)
    out["asrs.out"] = bi(-1, 0, -1, 1)
    out["opacity.out"] = be(ramp(2 * 2 * nspace, 1e-3, 1e-5))
    for name, data in out.items():
        with open(os.path.join(d, name), "wb") as f:
            f.write(data)
    return nx, ny, nz


class Reader(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def run_dir(self, name, **kw):
        d = os.path.join(self.tmp.name, name)
        os.mkdir(d)
        return d, write_run(d, **kw)

    def test_shapes_follow_the_schema(self):
        for kind in ("1d", "2d", "3d"):
            for kw in ({}, {"magnetic": True, "polarized": True, "air": True}):
                d, (nx, ny, nz) = self.run_dir("%s_%s" % (kind, len(kw)), kind=kind, **kw)
                qs, used = quantities.read_run_files(d)
                self.assertEqual(quantities.check_schema(qs), [], (kind, kw))
                space = {"1d": (nz,), "2d": (nz, nx), "3d": (nz, ny, nx)}[kind]
                cols = space[1:]
                for key, shape in (("result/atmosphere/T", space),
                                   ("result/atmosphere/hydrogen_populations", (NLEV,) + space),
                                   ("result/spectrum/I", (NSPECT, NRAYS) + cols),
                                   ("result/spectrum/flux", (NSPECT,) + cols),
                                   ("state/radiation/J", (NSPECT,) + space),
                                   ("state/atoms/CA/n", (3,) + space),
                                   ("state/atoms/CA/Rij", (4,) + space),
                                   ("diagnostics/atoms/CA/C", (3, 3) + space),
                                   ("diagnostics/atoms/CA/adamp", (2,) + space),
                                   ("state/molecules/H2/nv", (2,) + space),
                                   ("state/molecules/H2/E", (2, 3)),
                                   ("state/molecules/nHmin", space),
                                   ("diagnostics/opacity/chi", (2,) + space),
                                   ("diagnostics/opacity/record", (NSPECT,)),
                                   ("state/atoms/CA/continuum_lambda", (7,)),
                                   ("state/atoms/CA/continuum_alpha", (6,)),
                                   ("state/atoms/CA/line_Aji", (2,))):
                    self.assertEqual(qs[key].data.shape, shape, "%s %s" % (kind, key))
                self.assertNotIn("state/molecules/CO/E", qs)          # Nv = 0: no E
                self.assertEqual(sorted(used), sorted(f for f in os.listdir(d)))
                polar = "result/spectrum/Q" in qs
                self.assertEqual(polar, "magnetic" in kw)
                self.assertIn("result/grid/lambda_air" if kw.get("air") else "result/grid/lambda", qs)
                self.assertNotIn("result/grid/lambda" if kw.get("air") else "result/grid/lambda_air", qs)
                self.assertEqual("state/atoms/CA/line_lambda0_air" in qs, bool(kw.get("air")))
                self.assertEqual("result/atmosphere/B" in qs, bool(kw))
                self.assertEqual(("result/atmosphere@dx" in qs), kind == "3d")

    def test_values_and_order(self):
        d, (nx, ny, nz) = self.run_dir("o", kind="3d")
        qs = quantities.read_run(d)
        # intensity: [lambda, ray, y, x] with x fastest
        I = qs["result/spectrum/I"].data
        flat = np.arange(NSPECT * NRAYS * nx * ny) * 0.01 + 1
        self.assertTrue(np.array_equal(I.ravel(), flat))
        self.assertEqual(I[1, 0, 1, 2], flat[((1 * NRAYS + 0) * ny + 1) * nx + 2])
        self.assertEqual(qs["result/spectrum/I"].dims, ("lambda", "ray", "y", "x"))
        self.assertEqual(qs["state/atoms/CA/n"].dims, ("level_CA", "z", "y", "x"))
        self.assertEqual(qs["result/spectrum/I"].units, "W m^-2 Hz^-1 sr^-1")
        # the radrate file alternates Rij, Rji per transition
        rij = qs["state/atoms/CA/Rij"].data.reshape(4, -1)
        rji = qs["state/atoms/CA/Rji"].data.reshape(4, -1)
        raw = 0.5 + 0.25 * np.arange(2 * 4 * nx * ny * nz)
        self.assertTrue(np.array_equal(rij[1], raw[2 * rij.shape[1]:3 * rij.shape[1]]))
        self.assertTrue(np.array_equal(rji[1], raw[3 * rij.shape[1]:4 * rij.shape[1]]))
        self.assertEqual(str(qs["result/run@stokes_mode"].data), "field_free")
        self.assertEqual(str(qs["result/run@start_j"].data), "old_populations")
        self.assertEqual(list(qs["result/atmosphere/element_id"].data), ["H", "He"])

    def test_unreadable_and_missing(self):
        d, _ = self.run_dir("bad", kind="1d")
        with open(os.path.join(d, "flux.out"), "ab") as f:
            f.write(b"\0" * 8)                     # a ninth wavelength: Nspect disagrees with spectrum.out
        with self.assertRaises(ValueError):
            quantities.read_run(d)
        d, _ = self.run_dir("nogeom", kind="1d")
        os.remove(os.path.join(d, "geometry.out"))
        self.assertEqual(quantities.read_run_files(d), ({}, set()))      # nothing can be shaped: bytes then
        d, _ = self.run_dir("noatom", kind="1d")
        os.remove(os.path.join(d, "atom.CA.out"))
        qs, used = quantities.read_run_files(d)
        self.assertNotIn("radrate.CA.out", used)       # needs the atom file for its shape
        self.assertNotIn("state/atoms/CA/n", qs)

    def test_hdf5_hook(self):
        d = os.path.join(self.tmp.name, "h5")
        os.mkdir(d)
        open(os.path.join(d, "result.h5"), "wb").close()
        with self.assertRaises(NotImplementedError):
            quantities.read_run(d)


class Comparison(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.a = os.path.join(self.tmp.name, "a")
        self.b = os.path.join(self.tmp.name, "b")
        for d in (self.a, self.b):
            os.mkdir(d)
            write_run(d, kind="2d")

    @staticmethod
    def Q(data, dims):
        return quantities.Quantity(np.asarray(data), dims)

    def test_exact_and_tolerance(self):
        x = {"k": self.Q([1.0, np.nan, 3.0], ("a",))}
        res = compare.compare_quantities(x, {"k": self.Q([1.0, np.nan, 3.0], ("a",))})
        self.assertTrue(res.ok)
        self.assertEqual(res.compared, 1)
        res = compare.compare_quantities(x, {"k": self.Q([1.0, np.nan, 3.0 + 1e-15], ("a",))})
        self.assertFalse(res.ok)
        self.assertIn("k: 1 of 3 values differ, first at [a=2]", res.differences[0])
        self.assertTrue(compare.compare_quantities(x, {"k": self.Q([1.0, np.nan, 3.0 + 1e-15], ("a",))},
                                                   exact=1e-12).ok)
        res = compare.compare_quantities(x, {"k": self.Q([1.0, 2.0, 3.0], ("a",))}, exact=1e-3)
        self.assertIn("NaN in different places", res.differences[0])
        res = compare.compare_quantities(x, {"k": self.Q([1.0, np.nan, 3.0], ("b",))})
        self.assertIn("dimensions differ", res.differences[0])
        res = compare.compare_quantities({"s": self.Q(np.array("x"), ())}, {"s": self.Q(np.array("y"), ())})
        self.assertFalse(res.ok)

    def test_one_sided_keys(self):
        a = {"k": self.Q([1.0], ("a",)), "result/grid/lambda": self.Q([1.0], ("lambda",))}
        b = {"k": self.Q([1.0], ("a",)), "extra": self.Q([1.0], ("a",))}
        res = compare.compare_quantities(a, b, expected_one_sided=["result/grid/*"])
        self.assertEqual(res.not_compared, ["result/grid/lambda"])
        self.assertEqual(len(res.missing), 1)
        self.assertIn("extra", res.missing[0])
        self.assertFalse(res.ok)

    def test_dirs_by_value(self):
        ex = ("log.log",)
        ok, text, lines = compare.compare_dirs(self.a, self.b, exclude=ex, by_value=True, required=("spectrum.out",))
        self.assertTrue(ok, lines)
        self.assertIn("files by value", text)
        # one double of a population and one wavelength: both modes fail, the value mode names them
        p = os.path.join(self.b, "pops.CA.out")
        with open(p, "rb") as f:
            raw = bytearray(f.read())
        raw[-16:-8] = struct.pack(">d", 123.0)
        with open(p, "wb") as f:
            f.write(raw)
        p = os.path.join(self.b, "spectrum.out")
        with open(p, "rb") as f:
            raw = bytearray(f.read())
        raw[4 + 8 * 2:4 + 8 * 3] = struct.pack(">d", 1.0)
        with open(p, "wb") as f:
            f.write(raw)
        for bv in (False, True):
            ok, text, lines = compare.compare_dirs(self.a, self.b, exclude=ex, by_value=bv)
            self.assertFalse(ok)
            self.assertEqual(len(lines), 2, lines)
        self.assertTrue(any("state/atoms/CA/n" in l and "level_CA=2" in l for l in lines), lines)
        self.assertTrue(any("result/grid/lambda: 1 of 4 values differ, first at [lambda=2]" in l for l in lines), lines)

    def test_dirs_missing_file(self):
        os.remove(os.path.join(self.b, "flux.out"))
        ok, text, lines = compare.compare_dirs(self.a, self.b, by_value=True)
        self.assertFalse(ok)
        self.assertTrue(any(l.startswith("missing: flux.out") for l in lines), lines)
        self.assertFalse(any("result/spectrum/flux" in l for l in lines), lines)
        ok, text, lines = compare.compare_dirs(self.a, self.b, by_value=True, allow_missing=("flux.out",))
        self.assertTrue(ok, lines)

    def test_file_one_side_cannot_shape(self):
        # without atom.CA.out the reader of side b cannot shape the files that need it: those are
        # compared as bytes (equal here), and the missing file is reported as a file, not as a
        # crowd of quantities
        os.remove(os.path.join(self.b, "atom.CA.out"))
        ok, text, lines = compare.compare_dirs(self.a, self.b, by_value=True)
        self.assertFalse(ok)
        self.assertEqual([l for l in lines if l.startswith("missing: ")], [l for l in lines if "atom.CA.out" in l])
        self.assertFalse(any("quantity" in l for l in lines), lines)
        self.assertEqual(len(lines), 1, lines)

    def test_cross_format(self):
        # the "HDF5 side" is a stub that yields the XDR quantities of directory a as the HDF5 reader
        # would: vacuum wavelengths (HDF5 only), no XDR-only keys
        self.addCleanup(setattr, quantities, "read_h5_run", quantities.read_h5_run)
        h5 = os.path.join(self.tmp.name, "h5")
        os.mkdir(h5)
        open(os.path.join(h5, "result.h5"), "wb").close()
        qs, _ = quantities.read_run_files(self.a)

        def fake(d):
            q = dict(qs)
            q["result@rh_file"] = quantities.Quantity(np.array("result"), ())
            return q, {"result.h5"}
        quantities.read_h5_run = fake
        ok, text, lines = compare.compare_dirs(self.a, h5, required=())
        self.assertTrue(ok, lines)
        self.assertIn("1 not compared", text)
        # a quantity that the schema does not expect on one side only fails
        qs.pop("state/atoms/CA/n")
        ok, text, lines = compare.compare_dirs(self.a, h5, required=())
        self.assertFalse(ok)
        self.assertTrue(any("missing quantity: state/atoms/CA/n" in l for l in lines), lines)


class Schema(unittest.TestCase):
    def test_rows(self):
        keys = [r[0] for r in schema.ROWS]
        self.assertEqual(len(keys), len(set(keys)), "duplicate keys")
        for r in schema.ROWS:
            self.assertEqual(len(r), 8, r[0])
            self.assertIn(r[2], ("f8", "i4", "b", "str"), r[0])
            self.assertIn(r[7], ("both", "xdr", "h5"), r[0])
            self.assertTrue(r[3] != "" or r[2] in ("str", "b"), "units missing: " + r[0])
            self.assertTrue(r[4], "long name missing: " + r[0])

    def test_docs_are_current(self):
        path = os.path.join(os.path.dirname(TESTS), "docs", "OUTPUT.md")
        with open(path) as f:
            text = f.read()
        for f in ("result", "state", "diagnostics"):
            begin, end = "<!-- schema:%s:begin -->\n" % f, "\n<!-- schema:%s:end -->" % f
            self.assertIn(begin, text)
            body = text.split(begin, 1)[1].split(end, 1)[0]
            self.assertEqual(body, schema.markdown(f), "docs/OUTPUT.md is not current: regenerate with "
                             "`python3 -m rhtest.schema` (in tests/) and paste the tables")


if __name__ == "__main__":
    unittest.main()
