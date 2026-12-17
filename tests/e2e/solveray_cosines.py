#!/usr/bin/env python3
"""End-to-end test of the direction cosines of ray mode, B-34.

usage: solveray_cosines.py --rh PATH [--src DIR] [--work DIR] [-v]

ray mode reads two cosines (ray.input, or [ray] of the TOML that rh-convert makes of it)
and derives the third from
mux^2 + muy^2 + muz^2 = 1. A sum of squares just over 1 (an input rounded
up, or FMA contraction) made the root a NaN and the run completed:
polarized 2-D results were NaN (muy only enters Bproject), in 3-D muz was
NaN (a crash here). 2-D runs a short FAL-C case with a magnetic field
(make_field.py), then the ray mode (rh-convert --mode=ray of the keyword and
ray.input files, rh -i run.toml; the spectrum is the group of rays.h5) for:

 2-D: mux = 0.8541662602, muz = 0.52, whose squares sum to 1 + 6e-11 in
      double precision: finite I, Q, U, V, and equal to the run with
      mux = 0.8541662601 to 2e-4 of the peak (muy = 0 against muy = 5e-6,
      so not to rounding); mux = muz = 0.9 is an error that names the
      sum (rh-convert for the keyword file, rh for the TOML of a valid ray
      with the cosines changed). A valid ray gives finite output.
 3-D: mux = 0.8660254038, muy = 0.5 (sum 1 + 3e-11) and mux = 0.6,
      muy = 0.8 (muz = 0) are errors, since muz must be positive (the
      stencil distances divide by it), at rh-convert and at rh on a TOML. These stop before the results of a
      main run are read, so they run in a copy of examples/rhsc3d (a 3-D main
      run would take ~40 s).

Exit status 0 = pass.
"""
import math
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker, maxabs, maxdiff
from rhtest.cli import parse
from rhtest import h5out
import subprocess
from rhtest.run import cli_geometry, copy_dir, execute, make_field, template
from rhtest.workdir import WorkDir

a = parse(required=("rhsc2d", "solveray2d", "solveray3d"), verbose=True,
          src_help="RH source tree (Atoms/, Atmos/, Molecules/, examples/)")
src = a.src
work = WorkDir(src, a.work)
ck = Checker(a.verbose)


def main_run(geo, rhsc):
    """A short run whose directory solveray can start from."""
    d = copy_dir(work, geo, template(src, f"rhsc{geo}"))
    atmos = {"2d": "FALC_03x82", "3d": "FALC_04x04x82"}[geo]
    bfile = work.join(f"field_{geo}.B")
    make_field(src, geo, os.path.join(src, "Atmos", atmos + ".atmos"), bfile)
    with open(os.path.join(d, "keyword.input"), "a") as f:
        f.write(f"  STOKES_INPUT = {bfile}\n  STOKES_MODE = FIELD_FREE\n"
                "  N_MAX_ITER = 2\n  N_THREADS = 1\n")
    execute(rhsc, d).require(bad_text="TERMINATING_ERROR")    # 1: not converged
    return d


def solveray(prog, rundir, name, c1, c2):
    """Ray mode in a copy of rundir with ray.input = c1 c2: the keyword files are converted first (rh-convert
    --mode=ray). Returns (status, output, directory, valid): the status and output of the converter when it
    refuses the cosines (valid False, nothing ran), else of rh (valid True; spectrum: h5out.ray(d))."""
    d = copy_dir(work, name, rundir)
    with open(os.path.join(d, "ray.input"), "w") as f:
        f.write(f"{c1} {c2}\n0\n")
    c = subprocess.run([prog.rhconvert, "--geometry=" + cli_geometry(prog), "--mode=ray", "-i", "keyword.input",
                        "-o", "run.toml"], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                       timeout=300)
    if c.returncode != 0:
        return c.returncode, c.stdout, d, False
    r = execute(prog, d, ["-i", "run.toml"])
    return r.returncode, r.stdout, d, True


def spectrum(d):
    """I, Q, U, V of the ray of d, or None without a ray file"""
    return h5out.ray(d) if os.path.exists(os.path.join(d, "rays.h5")) else None


def toml_ray(prog, valid, name, **cos):
    """rh on a copy of the directory of a valid ray whose [ray] has the cosines of cos (mux, muz or muy): the
    TOML reader's own check. Returns (status, output, ray file written)."""
    d = copy_dir(work, name, valid)
    if os.path.exists(os.path.join(d, "rays.h5")):
        os.remove(os.path.join(d, "rays.h5"))
    path = os.path.join(d, "run.toml")
    with open(path) as f:
        head, tail = f.read().split("[ray]\n", 1)
    sect, rest = tail.split("\n\n", 1)
    lines = []
    for l in sect.split("\n"):
        k = l.split(" = ")[0]
        lines.append(f"{k} = {cos[k]}" if k in cos else l)
    assert all(f"{k} = {v}" in lines for k, v in cos.items()), (sect, cos)
    with open(path, "w") as f:
        f.write(head + "[ray]\n" + "\n".join(lines) + "\n\n" + rest)
    r = execute(prog, d, ["-i", "run.toml"])
    return r.returncode, r.stdout, spectrum(d) is not None


def finite(v):
    return all(math.isfinite(x) for s in v for x in s)


def ray_diff(u, v):
    """Largest difference of any of I, Q, U, V, each relative to its own peak."""
    return max(maxdiff(s, t) / max(maxabs(t), 1e-300) for s, t in zip(u, v))


d2 = main_run("2d", a.rhsc2d)
rc, out, d_up, ok = solveray(a.solveray2d, d2, "ray2d_up", "0.8541662602", "0.52")
f_up = spectrum(d_up) if ok else None
ck.check(rc == 0 and f_up and finite(f_up),
         "2-D: sum of squares 1 + 6e-11 gives finite I, Q, U, V", f"(status {rc})")
rc, out, d_dn, ok = solveray(a.solveray2d, d2, "ray2d_dn", "0.8541662601", "0.52")
f_dn = spectrum(d_dn) if ok else None
if f_up and f_dn:
    err = ray_diff(f_up, f_dn)
    ck.check(err < 2e-4, "2-D: clamped ray equals the ray with the cosine rounded down",
             f"({err:.1e})")
rc, out, d, ok = solveray(a.solveray2d, d2, "ray2d_bad", "0.9", "0.9")
ck.check(rc != 0 and not ok and "mux^2 + muz^2 = 1.62" in out,
         "2-D: mux = muz = 0.9 is an error naming the sum (rh-convert)", f"(status {rc})")
rc, out, d_ok, ok = solveray(a.solveray2d, d2, "ray2d_ok", "0.5", "0.5")
f = spectrum(d_ok) if ok else None
ck.check(rc == 0 and f and finite(f), "2-D: valid ray is finite", f"(status {rc})")
rc, out, written = toml_ray(a.solveray2d, d_ok, "ray2d_bad_toml", mux="0.9", muz="0.9")
ck.check(rc != 0 and "mux^2 + muz^2 = 1.62" in " ".join(out.split()) and not written,
         "2-D: mux = muz = 0.9 in the TOML is an error naming the sum (rh)", f"(status {rc})\n{out[-400:]}")

d3 = copy_dir(work, "3d", template(src, "rhsc3d"))
for name, c1, c2 in (("up", "0.8660254038", "0.5"), ("flat", "0.6", "0.8"),
                     ("bad", "0.9", "0.9")):
    rc, out, d, ok = solveray(a.solveray3d, d3, "ray3d_" + name, c1, c2)
    ck.check(rc != 0 and "no upward component" in out and not ok,
             f"3-D: mux = {c1}, muy = {c2} is an error (muz must be positive; rh-convert)", f"(status {rc})")
# the TOML reader's own check: a converted valid ray (nothing is run) with the cosines changed
rc, out, v3, ok = solveray(a.solveray3d, d3, "ray3d_valid", "0.5", "0.5")
# (rh then stops for want of a main run: only the converted run.toml is used)
for name, c1, c2 in (("up", "0.8660254038", "0.5"), ("flat", "0.6", "0.8")):
    rc, out, written = toml_ray(a.solveray3d, v3, "ray3d_toml_" + name, mux=c1, muy=c2)
    ck.check(rc != 0 and "no upward component" in " ".join(out.split()) and not written,
             f"3-D: mux = {c1}, muy = {c2} in the TOML is an error (muz must be positive; rh)", f"(status {rc})\n{out[-400:]}")

ck.finish("solveray_cosines", work)
