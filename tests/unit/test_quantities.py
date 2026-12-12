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


def atom_xdr(active):
    """An atom as xdr_atom writes it: 3 levels, 2 lines, 2 continua (one hydrogenic, one tabulated), 1
    fixed transition."""
    atom = bi(active, 3, 2, 2, 1) + be([4e-6, 40.08]) + cs("lvl a") + cs("lvl b") + cs("lvl c ")
    atom += be([2, 4, 6]) + be([0, 1e-19, 2e-19]) + bi(0, 1, 1)
    for (i, j, l0, shape, x) in ((0, 1, 393.4, 2, 1.5e8), (0, 2, 396.8, 1, 1.4e8)):
        atom += bi(0, i, j, 20, 5) + be([l0]) + bi(shape) + be([x])
    for (i, j, l0, shape, x) in ((1, 2, 100.0, 3, 1e-21), (0, 2, 200.0, 4, 2e-21)):
        atom += bi(1, i, j, 6, 0) + be([l0]) + bi(shape) + be([x])
    atom += be([100.0]) + be(ramp(6, 150, 10)) + be(ramp(6, 1e-21, 1e-22))
    atom += bi(0, 1, 0, 1) + be([500.0, 1.0, 5000.0])
    return atom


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
    out["atom.CA.out"] = atom_xdr(1)
    # atoms.input with the model files (the first line of each is the ID), for the IDs of metals.out; H is passive
    # here, so metals.out has H, Nmetal and the passive FE and MG (Nmetal as the program writes it)
    atoms = [("H", "PASSIVE"), ("CA", "ACTIVE"), ("FE", "PASSIVE"), ("MG", "PASSIVE")]
    out["atoms.input"] = ("# Nmetal\n %d\n\n" % len(atoms) + "".join(
        " %s.atom  %s  LTE_POPULATIONS\n" % a for a in atoms)).encode()
    for ident, _ in atoms:
        out["%s.atom" % ident] = ("# model atom\n\n  %-2s\n\n 3 2 2 1\n" % ident).encode()
    out["metals.out"] = atom_xdr(0) + bi(len(atoms) - 2) + atom_xdr(0) + atom_xdr(0)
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
                self.assertEqual(sorted(set(os.listdir(d)) - used),
                                 sorted(["atoms.input", "H.atom", "CA.atom", "FE.atom", "MG.atom"]))
                self.assertIn("diagnostics/passive_atoms/FE/line_nlambda", qs)
                self.assertNotIn("diagnostics/passive_atoms/CA/g", qs)
                self.assertEqual(int(qs["xdr/metals@nmetal"].data), 2)
                self.assertEqual(int(qs["xdr/geometry@topology"].data), {"1d": 0, "2d": 1, "3d": 3}[kind])
                self.assertEqual(qs["state/atoms/CA/continuum_nlambda"].data.tolist(), [6, 6])
                self.assertEqual(qs["state/atoms/CA/label"].data.tolist(), ["lvl a", "lvl b", "lvl c "])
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
        self.assertEqual(list(qs["result/atmosphere/element_id"].data), ["H ", "He"])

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

    def test_hdf5_reader(self):
        # a result.h5 as the writer makes it, in miniature: dimension scales at the root, datasets attached to
        # them with units, a char array with its strlen dimension, a group attribute; /provenance and
        # rh_version are not quantities
        try:
            import h5py
        except ImportError:
            self.skipTest("h5py is not installed")
        d = os.path.join(self.tmp.name, "h5")
        os.mkdir(d)
        with h5py.File(os.path.join(d, "result.h5"), "w") as f:
            f.attrs["rh_file"], f.attrs["rh_schema"], f.attrs["rh_version"] = "result", "1.0", "x"
            for name, n in (("lambda", 3), ("element", 2), ("strlen_2", 2)):
                f.create_dataset(name, shape=(n,), dtype="f4").make_scale(name)
            lam = f.create_dataset("grid/lambda", data=np.array([1.0, 2.0, 3.0]))
            lam.dims[0].attach_scale(f["lambda"])
            lam.attrs["units"], lam.attrs["long_name"] = "nm", "wavelength in vacuum"
            ids = f.create_dataset("atmosphere/element_id", data=np.array([[b"H", b" "], [b"H", b"e"]], dtype="S1"))
            ids.dims[0].attach_scale(f["element"])
            ids.dims[1].attach_scale(f["strlen_2"])
            f["atmosphere"].attrs["moving"] = np.int8(1)
            f.create_group("provenance").attrs["config_toml"] = "x"
        qs, used = quantities.read_run_files(d)
        self.assertEqual(used, {"result.h5"})
        self.assertEqual(qs["result/grid/lambda"].dims, ("lambda",))
        self.assertEqual(qs["result/grid/lambda"].units, "nm")
        self.assertEqual(list(qs["result/atmosphere/element_id"].data), ["H ", "He"])
        self.assertEqual(qs["result/atmosphere/element_id"].dims, ("element",))
        self.assertEqual(int(qs["result/atmosphere@moving"].data), 1)
        self.assertFalse([k for k in qs if "provenance" in k or "rh_version" in k])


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
        self.assertIn("k: 1 of 3 values differ (bitwise), first at [a=2]", res.differences[0])
        self.assertTrue(compare.compare_quantities(x, {"k": self.Q([1.0, np.nan, 3.0 + 1e-15], ("a",))},
                                                   exact=False, tolerance=1e-12).ok)
        res = compare.compare_quantities(x, {"k": self.Q([1.0, 2.0, 3.0], ("a",))}, exact=False, tolerance=1e-3)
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
        self.assertTrue(any("result/grid/lambda: 1 of 4 values differ (bitwise), first at [lambda=2]" in l for l in lines), lines)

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
        self.assertIn("compared as bytes, not shapeable: ", text)
        self.assertIn("radrate.CA.out", text)

    def test_metals_fallback_is_said(self):
        # atoms.input of one side is gone: metals.out is compared as bytes, and the summary names it
        os.remove(os.path.join(self.b, "atoms.input"))
        ok, text, lines = compare.compare_dirs(self.a, self.b, by_value=True)
        self.assertEqual(lines, ["missing: atoms.input (only in baseline, %d bytes)" % os.path.getsize(
            os.path.join(self.a, "atoms.input"))])
        self.assertIn("1 compared as bytes, not shapeable: metals.out", text)
        # a change in metals.out is a difference by value when atoms.input is there
        p = os.path.join(self.b, "metals.out")
        self.setUp_b()
        with open(p, "rb") as f:
            raw = bytearray(f.read())
        raw[8 + 4 * 4 + 8 * 2 + 5 + 3] ^= 0x01        # a byte of a level label of the first atom
        with open(p, "wb") as f:
            f.write(raw)
        ok, text, lines = compare.compare_dirs(self.a, self.b, by_value=True)
        self.assertFalse(ok)
        self.assertTrue(any("diagnostics/passive_atoms/H/label" in l for l in lines), lines)

    def setUp_b(self):
        import shutil
        shutil.rmtree(self.b)
        os.mkdir(self.b)
        write_run(self.b, kind="2d")

    def test_bitwise(self):
        for x, y in ((0.0, -0.0), (np.nan, -np.nan)):
            res = compare.compare_quantities({"k": self.Q([1.0, x], ("a",))}, {"k": self.Q([1.0, y], ("a",))})
            self.assertFalse(res.ok, (x, y))
            self.assertIn("(bitwise), first at [a=1]", res.differences[0])
        n1 = np.array([0x7ff8000000000000], dtype=np.uint64).view(np.float64)
        n2 = np.array([0x7ff8000000000001], dtype=np.uint64).view(np.float64)
        self.assertFalse(compare.compare_quantities({"k": self.Q(n1, ("a",))}, {"k": self.Q(n2, ("a",))}).ok)
        self.assertTrue(compare.compare_quantities({"k": self.Q(n1, ("a",))}, {"k": self.Q(n1.copy(), ("a",))}).ok)

    def test_signed_zero_files(self):
        for name, off in (("flux.out", 0),):
            for d, v in ((self.a, 0.0), (self.b, -0.0)):
                with open(os.path.join(d, name), "rb") as f:
                    raw = bytearray(f.read())
                raw[off:off + 8] = struct.pack(">d", v)
                with open(os.path.join(d, name), "wb") as f:
                    f.write(raw)
        outcomes = []
        for bv in (False, True):
            ok, text, lines = compare.compare_dirs(self.a, self.b, by_value=bv)
            outcomes.append(ok)
            self.assertTrue(any("flux" in l for l in lines), lines)
        self.assertEqual(outcomes, [False, False])

    def test_dtype(self):
        f32 = {"k": self.Q(np.array([0.5], dtype=np.float32), ("a",))}
        f64 = {"k": self.Q(np.array([0.5]), ("a",))}
        for x, y in ((f32, f64), (f64, f32)):
            res = compare.compare_quantities(x, y)
            self.assertFalse(res.ok)
            self.assertIn("dtype differs: float", res.differences[0])
        i32 = {"k": self.Q(np.array([1], dtype=np.int32), ("a",))}
        i64 = {"k": self.Q(np.array([1], dtype=np.int64), ("a",))}
        self.assertFalse(compare.compare_quantities(i32, i64).ok)
        self.assertFalse(compare.compare_quantities(i32, {"k": self.Q(np.array([1.0]), ("a",))}).ok)
        self.assertFalse(compare.compare_quantities({"k": self.Q(np.array([1.0]), ("a",))}, i32).ok)
        # strings of different widths are equal strings
        self.assertTrue(compare.compare_quantities({"k": self.Q(np.array(["a"]), ("a",))},
                                                   {"k": self.Q(np.array(["a", "bcd"])[:1], ("a",))}).ok)
        self.assertFalse(compare.compare_quantities({"k": self.Q(np.array(["a"]), ("a",))},
                                                    {"k": self.Q(np.array(["a "]), ("a",))}).ok)

    def test_tolerance_infinities(self):
        def c(x, y, tol=1e-9):
            return compare.compare_quantities({"k": self.Q(x, ("a",))}, {"k": self.Q(y, ("a",))},
                                              exact=False, tolerance=tol)
        inf = np.inf
        self.assertFalse(c([inf, 1.0], [5.0, 1.0]).ok)
        self.assertFalse(c([5.0, 1.0], [inf, 1.0]).ok)
        self.assertFalse(c([inf, 1.0], [-inf, 1.0]).ok)
        self.assertTrue(c([inf, 1.0], [inf, 1.0]).ok)
        res = c([inf, 1.0], [inf, 2.0])
        self.assertFalse(res.ok)
        self.assertIn("largest difference", res.differences[0])
        self.assertTrue(c([inf, 1.0], [inf, 1.0 + 1e-12]).ok)
        # the peak comes from both sides: a is zero where b is large
        self.assertFalse(c([0.0, 1e-3], [1.0, 1e-3], 1e-9).ok)
        self.assertTrue(c([1.0, 1e-3], [1.0 + 1e-12, 1e-3]).ok)

    def test_exact_is_a_bool(self):
        x = {"k": self.Q([1.0], ("a",))}
        for bad in (1, 1e-3, 0, None):
            with self.assertRaises(TypeError):
                compare.compare_quantities(x, x, exact=bad)
        with self.assertRaises(ValueError):
            compare.compare_quantities(x, x, exact=False)
        with self.assertRaises(ValueError):
            compare.compare_quantities(x, x, exact=True, tolerance=1e-3)

    def test_dropped_fields_are_compared(self):
        # a changed Nlambda of one line, the atmosphere ID, the topology-independent XDR fields: all
        # fail in value mode, each by its own key
        p = os.path.join(self.b, "atom.CA.out")
        with open(p, "rb") as f:
            raw = bytearray(f.read())
        # the layout: header (5 ints, 2 doubles), 3 labels, g, E, stage; then the first line record
        r = quantities._Reader(bytes(raw), "atom")
        r.ints(5)
        r.doubles(2)
        for _ in range(3):
            r.string()
        r.doubles(6)
        r.ints(3)
        line0 = r.off
        raw[line0 + 4 * 3 + 3] ^= 0x01                # Nlambda of the first line (the 4th int)
        with open(p, "wb") as f:
            f.write(raw)
        p = os.path.join(self.b, "input.out")
        with open(p, "rb") as f:
            raw = bytearray(f.read())
        raw[-4:] = struct.pack(">i", 1)               # big_endian
        with open(p, "wb") as f:
            f.write(raw)
        ok, text, lines = compare.compare_dirs(self.a, self.b, by_value=True)
        self.assertFalse(ok)
        self.assertTrue(any("state/atoms/CA/line_nlambda" in l for l in lines), lines)
        self.assertTrue(any("xdr/input@big_endian" in l for l in lines), lines)
        # big_endian also changes how J.dat is read, so J differs too: three keys, none of them lost
        self.assertTrue(any("state/radiation/J" in l for l in lines), lines)
        self.assertEqual(len(lines), 3, lines)

    def test_excluded_and_irregular_files_are_not_read(self):
        # a corrupt excluded file is not opened, and neither is a symlink to a file
        with open(os.path.join(self.b, "flux.out"), "wb") as f:
            f.write(b"junk")
        with open(os.path.join(self.a, "flux.out"), "wb") as f:
            f.write(b"junk")
        ok, text, lines = compare.compare_dirs(self.a, self.b, by_value=True, exclude=("flux.out",))
        self.assertTrue(ok, lines)
        ok, text, lines = compare.compare_dirs(self.a, self.b, by_value=True)
        self.assertFalse(ok)                          # not excluded: unparseable, an error
        self.assertTrue(any("flux.out" in l for l in lines), lines)

    def test_cross_format(self):
        # the "HDF5 side" is a stub that yields the XDR quantities of directory a as the HDF5 reader
        # would: vacuum wavelengths (HDF5 only), no XDR-only keys
        self.addCleanup(setattr, quantities, "read_h5_run", quantities.read_h5_run)
        h5 = os.path.join(self.tmp.name, "h5")
        os.mkdir(h5)
        open(os.path.join(h5, "result.h5"), "wb").close()
        qs, _ = quantities.read_run_files(self.a)

        def fake(d, files=None):
            q = dict(qs)
            q["result@rh_file"] = quantities.Quantity(np.array("result"), ())
            return q, {"result.h5", "state.h5", "diagnostics.h5"}
        quantities.read_h5_run = fake
        ok, text, lines = compare.compare_dirs(self.a, h5, required=(), allow_missing=("*.atom", "atoms.input"))
        self.assertTrue(ok, lines)
        self.assertIn("1 not compared", text)
        # a quantity that the schema does not expect on one side only fails
        qs.pop("state/atoms/CA/n")
        ok, text, lines = compare.compare_dirs(self.a, h5, required=(), allow_missing=("*.atom", "atoms.input"))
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
        for f in ("result", "state", "diagnostics", "xdr"):
            begin, end = "<!-- schema:%s:begin -->\n" % f, "\n<!-- schema:%s:end -->" % f
            self.assertIn(begin, text)
            body = text.split(begin, 1)[1].split(end, 1)[0]
            self.assertEqual(body, schema.markdown(f), "docs/OUTPUT.md is not current: regenerate with "
                             "`python3 -m rhtest.schema` (in tests/) and paste the tables")


if __name__ == "__main__":
    unittest.main()
