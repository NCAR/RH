#!/usr/bin/env python3
"""End-to-end test: the public API against the program (Q-87 b).

usage: api_vs_rh.py --rh PATH --apitest PATH [--src DIR] [--work DIR]

The FAL-C Ca II column of examples/rhf1d (PRD, five rays) is solved twice:

 - by `rh` on its keyword file (examples/rhf1d, XDR outputs);
 - by tests/api/api_test.c, mode compare: a client of <rh/rh.h> only, with the options of the same run as a TOML
   document, the atmosphere read from Atmos/FALC_82.atmos and converted to the SI units of the descriptor by the
   test (not the library), and no file but the one it is told to write at the end.

 1. The wavelengths, the intensity (all wavelengths and rays) and the populations of Ca II agree to 1e-10 relative.
    The conversions of the units go the other way in the API (the descriptor has SI), so the doubles are not
    expected to be identical, only the roundoff of the conversion; the largest difference is reported.
 2. The API run writes no file (the working directory is checked inside the client, before and after).

Exit status 0 = pass.
"""
import os
import struct
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.output import read_pops_array, read_spectrum
from rhtest.run import execute, prepare
from rhtest.workdir import WorkDir

TOL = 1e-10
NRAYS = 5

a = parse(required=("rhf1d", "apitest"))
work = WorkDir(a.src, a.work)
ck = Checker()

pairs = [("ATMOS_FILE", "../../Atmos/FALC_82.atmos"), ("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"),
         ("NRAYS", str(NRAYS)), ("N_THREADS", "1"), ("PRINT_CPU", "FALSE"), ("KURUCZ_DATA", "none"), ("VACUUM_TO_AIR", "FALSE")]
copy = ("atoms.input", "molecules.input", "ray.input")

d = prepare(work, "rh", "rhf1d", pairs, copy=copy)
r = execute(a.rhf1d, d)
ck.check(r.returncode == 0, "rh: the reference run converges", f"status {r.returncode}")
lam_rh, I_rh = read_spectrum(os.path.join(d, "spectrum.out"), NRAYS)
nl, ns, n_rh = read_pops_array(os.path.join(d, "pops.CA.out"))

d2 = prepare(work, "api", "rhf1d", pairs, copy=copy)
dump = os.path.join(work.join("runs"), "api.bin")
before = sorted(os.listdir(d2))
r2 = execute(a.apitest, d2, args=("compare", a.src, dump))
ck.check(r2.returncode == 0, "api_test compare: runs and checks its own results",
         f"status {r2.returncode}\n" + "\n".join(r2.stdout.split("\n")[-10:]))
ck.check(sorted(os.listdir(d2)) == before or sorted(f for f in os.listdir(d2) if f != "out.log") == [f for f in before if f != "out.log"],
         "the API run wrote no file in its directory", f"{before} -> {sorted(os.listdir(d2))}")

with open(dump, "rb") as f:
    raw = f.read()
nspect, nrays, nlev, ndep = struct.unpack("<4i", raw[:16])
pos = 16
lam = struct.unpack(f"<{nspect}d", raw[pos:pos + 8 * nspect]); pos += 8 * nspect
I = struct.unpack(f"<{nspect * nrays}d", raw[pos:pos + 8 * nspect * nrays]); pos += 8 * nspect * nrays
n = struct.unpack(f"<{nlev * ndep}d", raw[pos:pos + 8 * nlev * ndep])
ck.check((nspect, nrays, nlev, ndep) == (len(lam_rh), NRAYS, nl, ns), "the shapes agree",
         f"api {(nspect, nrays, nlev, ndep)}, rh {(len(lam_rh), NRAYS, nl, ns)}")


def worst(x, y, floor=0.0):
    return max((abs(p - q) / max(abs(q), floor, 1e-300) for p, q in zip(x, y)), default=0.0)


I_flat = [v for row in I_rh for v in row]
dl, dI, dn = worst(lam, lam_rh), worst(I, I_flat), worst(n, n_rh)
print(f"api_vs_rh: max relative difference: wavelength {dl:.3e}, intensity {dI:.3e}, populations {dn:.3e}")
ck.check(max(dl, dI, dn) < TOL, f"wavelengths, intensity and populations agree to {TOL:g}",
         f"{dl:.3e} {dI:.3e} {dn:.3e}")
ck.finish("api_vs_rh", work)
