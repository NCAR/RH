#!/usr/bin/env python3
"""End-to-end test of ray mode after a main run with angle-dependent PRD, B-114.

usage: ray_imu.py --rh PATH [--baseline PATH] [--src DIR] [--work DIR] [-v]

The main run writes the Imu of PRD_ANGLE_DEP at the rows 2 (p R + mu) + to_obs (p the
PRD wavelength, R its rays, mu the ray, to_obs 0 or 1), the ray run (one ray) reads 2 p +
to_obs: the wrong rows for every PRD wavelength but the first, and nothing said. Ray mode
with prd.angle_dependence = "full" and active PRD lines now stops with status 70 when
Imu.dat is that of a main run with more than one ray, before any formal solution:

 - a main run with NRAYS = 3 (1-D, Ca II; the keyword files converted by rh-convert, so a
   TOML run that keeps its Imu in a file): ray mode on the converted keyword files (the Imu
   in a file) and on the TOML with the Imu in a file or in memory stops with the same
   text, which names the number of rays, and writes no spectrum;
 - an Imu.dat that is not a whole number of Imu sets of the ray run stops with the
   text of the size check;
 - a main run with NRAYS = 1: ray mode runs, with the Imu in a file or in memory, and
   the two write the same spectrum; with --baseline (the rh of the base commit) the
   spectrum (rays.h5) of the ray mode TOML is that of the base, by value.

The restart is from state.h5 and Imu.dat of the main run (a keyword run's pops.CA.out, J.dat and
headerless Imu.dat are gone with the keyword front end of rh, Q-122).

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest import h5cmp
from rhtest.check import Checker
from rhtest.cli import parse, prog
from rhtest.keywords import edit_file
from rhtest.run import EXIT_FATAL, cli_geometry, copy_dir, execute
from rhtest.workdir import WorkDir
import subprocess

a = parse(required=("rhf1d", "solveray1d"), optional=("baseline",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)


def squash(text):
    return " ".join(text.split())


def spectra(d):
    """The ray output: rays.h5 of a TOML run (Q-100)"""
    return sorted(f for f in os.listdir(d) if f == "rays.h5")


def main_run(name, rays, junk=None):
    """The main run: the keyword files, converted by run.execute; its scratch files have headers (Q-98)."""
    d = tomlcases.setup(work, name, "1d_nofield", "legacy")
    edit_file(os.path.join(d, "keyword.input"), [("NRAYS", rays), ("PRD_ANGLE_DEP", "PRD_ANGLE_DEP")])
    if junk is not None:        # something is at the path of the new Imu.dat: a TOML run makes its own file (Q-98)
        with open(os.path.join(d, "Imu.dat"), "wb") as f:
            f.write(junk)
    r = execute(a.rhf1d, d)
    ck.check(r.ran, f"main run with {rays} ray(s) ran", f"(status {r.returncode})\n{r.tail(15)}")
    ck.check(os.path.exists(os.path.join(d, "Imu.dat")), f"main run with {rays} ray(s) wrote Imu.dat")
    with open(os.path.join(d, "Imu.dat"), "rb") as f:
        head = f.read(4096)
    count = int.from_bytes(head[48:56], "little")
    ck.check(head[:9] == b"RHSCRATCH" and count > 0 and
             os.path.getsize(os.path.join(d, "Imu.dat")) == 4096 + count * int.from_bytes(head[40:48], "little"),
             f"main run with {rays} ray(s): a new Imu.dat with a header and the count of its rows, "
             "whatever was at the path before")
    return d


def ray_dir(name, main):
    """A copy of the main run, ready for ray mode (state.h5 with the J, the populations of Ca II and the PRD rates, the Imu)."""
    d = copy_dir(work, name, main)
    for f in os.listdir(d):
        if f == "rays.h5":
            os.remove(os.path.join(d, f))
    path = os.path.join(d, "atoms.input")
    with open(path) as f:
        atoms = f.read()
    assert atoms.count("ZERO_RADIATION\n") == 1
    with open(path, "w") as f:       # the file name is not kept by the converter: the restart is from state.h5
        f.write(atoms.replace("ZERO_RADIATION\n", "ZERO_RADIATION  pops.CA.out\n"))
    with open(os.path.join(d, "ray.input"), "w") as f:
        f.write("0.5\n0\n")
    return d


def toml_twin(d, memory):
    """run.toml in d, as rh-convert writes it for ray mode, with the Imu in memory or in a file."""
    r = subprocess.run([a.solveray1d.rhconvert, "--geometry=" + cli_geometry(a.solveray1d), "--mode=ray",
                        "-i", "keyword.input"], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                       text=True, timeout=120)
    assert r.returncode == 0, r.stdout
    text = r.stdout
    if memory:
        old = '[storage.imu]\nstore = "file"'
        assert text.count(old) == 1, text
        text = text.replace(old, '[storage.imu]\nstore = "memory"')
    assert text.count('angle_dependence = "full"') == 1
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text)


def fails(label, r, d, needle):
    ck.check(r.returncode == EXIT_FATAL and needle in squash(r.stdout) and not spectra(d), label,
             f"(status {r.returncode}, wanted 70 and {needle!r})\n{r.tail(8)}")


WHAT = "cannot use the Imu of a main run with 3 rays"

# --- 1. three rays: the error, for the file store (the converted keyword files, TOML) and the memory store (TOML)
main3 = main_run("main3", 3, junk=bytes(range(256)) * 400)   # a keyword run's file (headerless, 100 KB)
legacy = ray_dir("ray3_legacy", main3)
fails("3 rays, converted keyword files (Imu in a file): status 70 and the error of B-114",
      execute(a.solveray1d, legacy), legacy, WHAT)
for label, memory in (("file", False), ("memory", True)):
    d = ray_dir(f"ray3_toml_{label}", main3)
    toml_twin(d, memory)
    fails(f"3 rays, TOML, the Imu in a {label} store: status 70 and the error of B-114",
          execute(a.rhf1d, d, ["-i", "run.toml"]), d, WHAT)
r = execute(a.solveray1d, legacy)
ck.check("B-114" in r.stdout and "Imu.dat" in r.stdout, "the error names B-114 and Imu.dat")

# --- 2. a file that is not a whole number of Imu sets
for label, memory in (("file", False), ("memory", True)):
    d = ray_dir(f"ray_short_{label}", main3)
    path = os.path.join(d, "Imu.dat")
    os.truncate(path, os.path.getsize(path) - 82 * 8)   # FALC_82: one row short
    toml_twin(d, memory)
    fails(f"an Imu.dat one row short, {label} store: status 70 and the size check",
          execute(a.rhf1d, d, ["-i", "run.toml"]), d, "not a whole number of the")

# --- 2b. a TOML run refuses an Imu.dat without a header (a keyword run's), Q-98
for label, memory in (("file", False), ("memory", True)):
    d = ray_dir(f"ray_headerless_{label}", main3)
    path = os.path.join(d, "Imu.dat")
    with open(path, "rb") as f:
        raw = f.read()
    assert raw[:9] == b"RHSCRATCH", "the TOML main run writes a header"
    with open(path, "wb") as f:
        f.write(raw[4096:])
    toml_twin(d, memory)
    fails(f"a headerless Imu.dat, {label} store: status 70 and a message about the header",
          execute(a.rhf1d, d, ["-i", "run.toml"]), d, "no header")

# --- 2c. a count of 0 in the header: the run that wrote the file did not finish it (Q-98)
for label, memory in (("file", False), ("memory", True)):
    d = ray_dir(f"ray_count0_{label}", main3)
    with open(os.path.join(d, "Imu.dat"), "r+b") as f:
        f.seek(48)
        f.write(bytes(8))
    toml_twin(d, memory)
    fails(f"an Imu.dat with a record count of 0, {label} store: status 70 and a message about the count",
          execute(a.rhf1d, d, ["-i", "run.toml"]), d, "record count of 0")

# --- 3. one ray: runs, the same spectrum in a file and in memory (and that of the base)
main1 = main_run("main1", 1, junk=b"xyz")
results = {}
for label, memory in (("file", False), ("memory", True)):
    d = ray_dir(f"ray1_{label}", main1)
    toml_twin(d, memory)
    r = execute(a.rhf1d, d, ["-i", "run.toml"])
    ck.check(r.ran and len(spectra(d)) == 1, f"1 ray, the Imu in a {label} store: ray mode runs",
             f"(status {r.returncode})\n{r.tail(10)}")
    results[label] = d
if all(len(spectra(d)) == 1 for d in results.values()):
    ck.check(h5cmp.same(os.path.join(results["file"], "rays.h5"), os.path.join(results["memory"], "rays.h5")),
             "1 ray: the spectrum of the file store is that of the memory store")
if a.baseline:
    d = ray_dir("ray1_base", main1)
    toml_twin(d, False)
    r = execute(prog(a.baseline, "1d"), d, ["-i", "run.toml"])
    ck.check(r.ran and len(spectra(d)) == 1, "1 ray: the base ray run ran", f"(status {r.returncode})")
    if spectra(d) and spectra(results["file"]):
        ck.check(h5cmp.same(os.path.join(d, "rays.h5"), os.path.join(results["file"], "rays.h5")),
                 "1 ray: the spectrum is that of the base (rays.h5, by value)")

ck.finish("ray_imu", work)
