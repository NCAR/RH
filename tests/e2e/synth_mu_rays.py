#!/usr/bin/env python3
"""End-to-end test: rh_solver_synthesize at a client's mu against [[output.rays]] of the program (Q-125).

usage: synth_mu_rays.py --rh PATH --apitest PATH [--src DIR] [--work DIR] [-v]

The TOML run of the 1-D toy case (FALC_82, Ca II active, 5 rays, solve_ne = "once", one thread, memory stores,
converged to 1e-8) is run by `rh` with [[output.rays]] at three directions that are not directions of its own
quadrature (mu = 0.15, 0.5, 0.8): rays.h5. The same options (the run.toml without the rays) and the same atmosphere
are solved through the API (tests/api/api_test.c, mode synthmu_toml, a client of <rh/rh.h> only), which then
synthesizes at the same three mu. Both make the ray the same way (a state of its own from the converged state of the
main run, one formal solution from its J); what can differ is the main run: the program reads the atmosphere file
and the API gets it converted to SI by a client (the library converts it back: not the same bits, api_vs_rh), and
the program writes its spectrum after the iteration, the library synthesizes (the same loop).

Checked: the largest relative difference of the API's ray against the program's ray at each mu, of the API's main
intensity against that of the program (result.h5), and the bitwise equality of each. The tolerance of the ray is
1e-10 (the one of api_vs_rh for the main intensity, which the ray cannot beat), and it must not exceed ten times the
main intensity's own difference (the ray path adds nothing of its own). Both are printed.

Needs h5py (rays.h5 and result.h5); without it the test says so and passes. Exit status 0 = pass.
"""
import os
import struct
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.cli import parse, prog
from rhtest.run import RAN, execute
from rhtest.workdir import WorkDir

try:
    import h5py
    import numpy
except ImportError:
    print("synth_mu_rays: h5py or numpy is not installed: skipped")
    sys.exit(0)

a = parse(required=("rhf1d", "apitest"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

MUS = ["0.15", "0.5", "0.8"]
TOL = 1e-10


def edits(*pairs):
    def apply(text):
        for old, new in pairs:
            assert text.count(old) == 1, old
            text = text.replace(old, new, 1)
        return text
    return apply


MAIN = edits(('[storage.background]\nstore = "file"\nfile = "background.dat"', '[storage.background]\nstore = "memory"'),
             ('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "memory"'),
             ('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"'),
             ("[data]", '[chemistry]\nsolve_ne = "once"\n\n[data]'),
             ("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", "[solver]\nn_max_iter = 200\niter_limit = 1.0e-8"))


def with_rays(text):
    return text.rstrip("\n") + "\n\n" + "\n".join(f"[[output.rays]]\nmuz = {mu}\nname = \"mu{mu.replace('.', 'p')}\"\n" for mu in MUS)


rh = prog(a.rh, "1d")
plain = tomlcases.setup(work, "plain", "1d_nofield", "toml", edits=[MAIN])
rays = tomlcases.setup(work, "rays", "1d_nofield", "toml", edits=[MAIN, with_rays])
r_plain = execute(rh, plain, ["run.toml"])
r_rays = execute(rh, rays, ["run.toml"])
ck.check(r_plain.ran and r_rays.ran, "the program ran (without and with the rays)", f"{r_plain.returncode} {r_rays.returncode}\n{r_rays.tail(15)}")
if not (r_plain.ran and r_rays.ran):
    ck.finish("synth_mu_rays", work)

# the options for the library: what the program writes or reads as files is refused or ignored by it
# (the stop file, the outputs, the atmosphere file: the client reads and gives it)
doc, section = [], ""
for line in open(os.path.join(plain, "run.toml")).read().splitlines():
    if line.startswith("["):
        section = line
    if line.startswith("stop_file") or (section == "[atmosphere]" and line.startswith("file")):
        continue
    if section == "[output]" and line.endswith("= true"):
        line = line.replace("= true", "= false")
    doc.append(line)
with open(os.path.join(plain, "api.toml"), "w") as f:
    f.write("\n".join(doc) + "\n")
out = os.path.join(plain, "api.bin")
atmos = os.path.join(a.src, "Atmos", "FALC_82.atmos")
cmd = [os.path.abspath(a.apitest), "synthmu_toml", a.src, "api.toml", atmos, out] + MUS
rr = subprocess.run(cmd, cwd=plain, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
ck.check(rr.returncode == 0, "api_test synthmu_toml ran", rr.stdout[-2000:])
if rr.returncode != 0:
    sys.exit(1)
raw = open(out, "rb").read()
nspect, nrays, nmu = struct.unpack("<3i", raw[:12])
pos = 12
mu = numpy.frombuffer(raw, "<f8", nmu, pos)
pos += 8 * nmu
api_main = numpy.frombuffer(raw, "<f8", nspect * nrays, pos).reshape(nspect, nrays)
pos += 8 * nspect * nrays
api_ray = numpy.frombuffer(raw, "<f8", nspect * nmu, pos).reshape(nspect, nmu)

with h5py.File(os.path.join(plain, "result.h5"), "r") as f:
    prog_main = f["spectrum/I"][()].reshape(nspect, nrays)
d_main = numpy.max(numpy.abs(api_main - prog_main) / numpy.abs(prog_main))
bit_main = bool(numpy.array_equal(api_main, prog_main))
print(f"synth_mu_rays: API main intensity vs program: max relative difference {d_main:.3e}, bitwise equal: {bit_main}")

worst = 0.0
with h5py.File(os.path.join(rays, "rays.h5"), "r") as f:
    for k, m in enumerate(MUS):
        g = f[f"mu{m.replace('.', 'p')}"]
        p = g["I"][()].reshape(-1)
        d = numpy.max(numpy.abs(api_ray[:, k] - p) / numpy.abs(p))
        bit = bool(numpy.array_equal(api_ray[:, k], p))
        worst = max(worst, d)
        print(f"synth_mu_rays: mu = {m}: API ray vs the program's ray: max relative difference {d:.3e}, bitwise equal: {bit}")
        ck.check(float(mu[k]) == float(m), f"mu = {m}: the API's mu is the program's")
ck.check(worst < TOL, f"the rays agree to {TOL:g}", f"{worst:.3e}")
ck.check(worst <= 10.0 * max(d_main, 1e-16), "the rays differ by no more than ten times the main intensity does",
         f"ray {worst:.3e}, main {d_main:.3e}")
ck.finish("synth_mu_rays", work)
