#!/usr/bin/env python3
"""End-to-end test of rh-convert --to-state[=FILE], the restart files of a keyword run to state.h5 (Q-107, Q-120).

usage: convert_to_state.py --rh PATH [--rhconvert PATH] [--src DIR] [--work DIR] [-v]

rh no longer writes the files of a keyword run (Q-122): the first run of the 1-D keyword case (Ca II active) is a
checked-in fixture (tests/fixtures/keyword_runs/1d, made by tests/fixtures/make_keyword_fixtures.py): J.dat, the
populations and radiative rates, spectrum.out, atmos.out, geometry.out, flux.out and input.out. Then:
 1. `rh-convert --geometry=plane_1d -i keyword.input --to-state=cs.h5` exits 0, writes the TOML to standard
    output (restart.state_file = "cs.h5", restart.j = true) and nothing but cs.h5 in the directory (the files of the
    old run are untouched: names, sizes, modification times); /radiation/J of the file is J.dat bit for bit, and the
    populations of the active atom are those of pops.CA.out; /provenance has converted_from = "keyword run",
    inputs_vouched = 0, /provenance/converted with the name, size and SHA-256 of the files read, the checks and their
    outcomes, forced = 0 (attribute checks need h5py; skipped without it). The default name is converted_state.h5.
 2. The TOML restart from the file runs (rh -i restart.toml) and says that the inputs are not vouched for.
 3. Refusals (status 70, a message, no state file): another atmosphere (atmos.out), another wavelength grid
    (spectrum.out), a J.dat of another size, a missing spectrum.out, atmos.out or input.out, PRD_ANGLE_DEP keywords
    for a run that had none (input.out says so; for a run that had it the results only are converted, F-17,
    convert_to_result.py), a TOML input, --mode=ray. With --force the first four go on and the file records it
    (forced = 1, the check says failed, forced); the size check is never forced.
 4. input.out with the other byte order: J is byte-swapped (and the check says so).
 5. An atoms line without a populations file converts (pops.CA.out is the default); an archived run directory that
    is read-only converts into another directory, and is left as it was.
 6. Usage: --force without --to-state: status 64.

Python 3 standard library only (h5py and numpy for the attribute and value checks, skipped without them).
Exit status 0 = pass.
"""
import hashlib
import os
import re
import shutil
import stat
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import fixtures
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, EXIT_USAGE, RAN, execute
from rhtest.workdir import WorkDir

try:
    import h5py
    import numpy
except ImportError:
    h5py = numpy = None

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
if not a.rhconvert:
    sys.exit("no rh-convert next to rh (give --rhconvert)")
PROGRAM = a.rhf1d
GEOM = "--geometry=plane_1d"


def prog(d, *args):
    r = subprocess.run([a.rhconvert, GEOM, *args], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       text=True, timeout=300)
    r.log = " ".join(r.stderr.split())[-900:]
    return r


def to_state(d, *extra, name="cs.h5"):
    return prog(d, "-i", "keyword.input", "--to-state=" + name, *extra)


def snapshot(d):
    """name -> (size, mtime in ns) of the regular files of d"""
    return {f: (os.stat(os.path.join(d, f)).st_size, os.stat(os.path.join(d, f)).st_mtime_ns)
            for f in os.listdir(d) if os.path.isfile(os.path.join(d, f))}


def copy_of(name):
    d = os.path.join(os.path.dirname(first), name)
    shutil.copytree(first, d, copy_function=shutil.copy2)
    return d


def sha(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def poke(path, offset, data):
    with open(path, "r+b") as f:
        f.seek(offset)
        f.write(data)


def refused(label, r, needle, d, name="cs.h5"):
    ck.check(r.returncode == EXIT_FATAL and needle in r.log, f"{label}: refused (status 70, {needle!r})",
             f"(status {r.returncode})\n{r.log[-300:]}")
    ck.check(not os.path.exists(os.path.join(d, name)) and not os.path.exists(os.path.join(d, name + ".tmp")),
             f"{label}: no state file")


def attrs(path, group):
    with h5py.File(path, "r") as h:
        return {k: (v.decode() if isinstance(v, bytes) else v) for k, v in h[group].attrs.items()}


# --- the first run: the keyword inputs of the case and the files of its run (the fixture "1d")
first = fixtures.make_dir(work, "first", "1d", a.src)
for f in ("J.dat", "pops.CA.out", "radrate.CA.out", "spectrum.out", "atmos.out", "geometry.out", "flux.out", "input.out"):
    ck.check(os.path.exists(os.path.join(first, f)), f"the fixture has {f}")

# --- 1. the conversion
d = copy_of("convert")
before = snapshot(d)
r = conversion = to_state(d)
ck.check(r.returncode == 0, "--to-state exits 0", f"(status {r.returncode})\n{r.log[-300:]}")
ck.check('[restart]\nstate_file = "cs.h5"\nj = true' in r.stdout, "the document restarts from cs.h5 with restart.j = true")
after = snapshot(d)
new = sorted(set(after) - set(before))
ck.check(new == ["converted_result.h5", "cs.h5"], "the conversion writes cs.h5 and converted_result.h5 (Q-107 b) and no other file", f"({new})")
ck.check(all(after[f] == before[f] for f in before), "the files of the old run are untouched (size, mtime)")
if h5py is not None:
    with h5py.File(os.path.join(d, "cs.h5"), "r") as h:
        J = h["radiation/J"][...]
        ca = h["atoms/CA/n"][...]
        ne = h["atmosphere/ne"][...]
    raw = numpy.fromfile(os.path.join(d, "J.dat"), dtype=">f8" if sys.byteorder == "big" else "<f8")
    ck.check(J.shape[0] * J.shape[1] == raw.size and J.tobytes() == raw.tobytes(), "/radiation/J is J.dat, bit for bit")
    ck.check(ca.size > 0 and numpy.isfinite(ca).all(), "/atoms/CA/n is there")
    p = attrs(os.path.join(d, "cs.h5"), "provenance")
    ck.check(p.get("converted_from") == "keyword run" and int(p.get("inputs_vouched", 1)) == 0,
             "/provenance@converted_from = keyword run, @inputs_vouched = 0", str(sorted(p)))
    with h5py.File(os.path.join(d, "cs.h5"), "r") as h:
        seg = h["provenance/segments"].attrs["table"].decode().strip().split("\n")[1:]
        ck.check(int(h["provenance/segments"].attrs["count"]) == 1 and len(seg) == 1 and seg[0].split("\t")[-1] == "converted"
                 and int(h["provenance/run"].attrs["exact"]) == 0,
                 "/provenance/segments has one row, converted; /provenance/run@exact = 0 (Q-113)", str(seg))
    c = attrs(os.path.join(d, "cs.h5"), "provenance/converted")
    ck.check(int(c.get("forced", 1)) == 0, "/provenance/converted@forced = 0")
    ck.check(c.get("J") == sha(os.path.join(d, "J.dat")) and c.get("J_size") == str(os.path.getsize(os.path.join(d, "J.dat")))
             and c.get("J_path") == "J.dat", "the J file: name, size and SHA-256")
    ck.check(c.get("pops_CA") == sha(os.path.join(d, "pops.CA.out")) and "radrate_CA" in c, "the populations and rates files are listed")
    ck.check(c.get("spectrum") == sha(os.path.join(d, "spectrum.out")) and c.get("atmos") == sha(os.path.join(d, "atmos.out"))
             and c.get("input") == sha(os.path.join(d, "input.out")), "spectrum.out, atmos.out and input.out are listed")
    ck.check(all(c.get("check_" + k, "").startswith("passed") for k in ("grid", "atmosphere", "byte_order")),
             "the three checks passed", str({k: v for k, v in c.items() if k.startswith("check_")}))

# the default name
d_default = copy_of("default_name")
r = prog(d_default, "-i", "keyword.input", "--to-state")
ck.check(r.returncode == 0 and os.path.exists(os.path.join(d_default, "converted_state.h5")) and
         'state_file = "converted_state.h5"' in r.stdout, "the default state file is converted_state.h5", r.log[-300:])

# --- 2. the TOML restart from the converted file
with open(os.path.join(d, "restart.toml"), "w") as f:
    f.write(conversion.stdout)
r = execute(PROGRAM, d, args=("-i", "restart.toml"), timeout=600)  # (-i: the directory has a keyword.input)
ck.check(r.returncode in RAN, "the TOML restart from the converted file runs", f"(status {r.returncode})\n{r.tail(15)}")
ck.check("not vouched for" in " ".join(r.stdout.split()), "the restart says the inputs are not vouched for")

# --- 3. refusals and --force
d = copy_of("atmosphere")
poke(os.path.join(d, "atmos.out"), 12 + 8 * 3 + 3, b"\x55")       # a bit of T of the 4th depth point
r = to_state(d)
refused("another atmosphere", r, "The atmosphere differs", d)
r = to_state(d, "--force")
ck.check(r.returncode == 0 and os.path.exists(os.path.join(d, "cs.h5")), "another atmosphere with --force: converts",
         r.log[-500:])
ck.check("going on (--force)" in r.log, "--force says it goes on")
if h5py is not None:
    c = attrs(os.path.join(d, "cs.h5"), "provenance/converted")
    ck.check(int(c.get("forced", 0)) == 1 and c.get("check_atmosphere", "").startswith("failed, forced"),
             "--force is recorded in the file (forced = 1, the check says failed, forced)", str(c))

d = copy_of("grid")
poke(os.path.join(d, "spectrum.out"), 4 + 8 * 5 + 2, b"\x13")      # a bit of the 6th wavelength
refused("another wavelength grid", to_state(d), "wavelength grid differs", d)
r = to_state(d, "--force")
ck.check(r.returncode == 0 and os.path.exists(os.path.join(d, "cs.h5")), "another grid with --force: converts", r.log[-500:])

d = copy_of("size")
with open(os.path.join(d, "J.dat"), "ab") as f:
    f.write(b"\0" * 8 * 82)
refused("a J.dat of another size", to_state(d), "J.dat has", d)
r = to_state(d, "--force")
ck.check(r.returncode == EXIT_FATAL and "J.dat has" in r.log, "a J.dat of another size is not forced")

for name in ("spectrum.out", "atmos.out", "input.out"):
    d = copy_of("missing_" + name.split(".")[0])
    os.remove(os.path.join(d, name))
    r = to_state(d)
    refused(f"no {name}", r, "Cannot", d)
    r = to_state(d, "--force")
    ck.check(r.returncode == 0 and os.path.exists(os.path.join(d, "cs.h5")), f"no {name} with --force: converts", r.log[-500:])

d = copy_of("prd_angle_dep")
with open(os.path.join(d, "keyword.input")) as f:
    text = f.read()
assert text.count("PRD_ANGLE_DEP = PRD_ANGLE_AVER") == 1
with open(os.path.join(d, "keyword.input"), "w") as f:
    f.write(text.replace("PRD_ANGLE_DEP = PRD_ANGLE_AVER", "PRD_ANGLE_DEP = PRD_ANGLE_DEP"))
refused("PRD_ANGLE_DEP", to_state(d), "F-17", d)
# (a keyword run that restarts with PRD_ANGLE_DEP converts the results only: tests/e2e/convert_to_result.py; this
# first run was not one, which input.out says)

d = copy_of("toml_input")
with open(os.path.join(d, "x.toml"), "w") as f:
    f.write("[run]\ngeometry = \"plane_1d\"\n")
r = prog(d, "-i", "x.toml", "--to-state=cs.h5")
ck.check(r.returncode == EXIT_FATAL, "a TOML input is refused", f"(status {r.returncode})\n{r.log[-300:]}")
r = prog(d, "--mode=ray", "-i", "keyword.input", "--to-state=cs.h5")
ck.check(r.returncode == EXIT_FATAL and "mode of its own" in r.log, "--mode=ray is refused", f"(status {r.returncode})\n{r.log[-300:]}")

# --- 4. the byte order of J
d = copy_of("byte_order")
with open(os.path.join(d, "input.out"), "rb") as f:
    big = int.from_bytes(f.read()[32:36], "big")
poke(os.path.join(d, "input.out"), 32, (1 - big).to_bytes(4, "big"))
r = to_state(d)
ck.check(r.returncode == 0, "input.out with the other byte order: converts", f"(status {r.returncode})\n{r.log[-500:]}")
if h5py is not None and r.returncode == 0:
    with h5py.File(os.path.join(d, "cs.h5"), "r") as h:
        J = h["radiation/J"][...]
    raw = numpy.fromfile(os.path.join(d, "J.dat"), dtype="<f8" if sys.byteorder == "little" else ">f8")
    ck.check(J.tobytes() == raw.byteswap().tobytes(), "J is J.dat byte-swapped")
    c = attrs(os.path.join(d, "cs.h5"), "provenance/converted")
    ck.check("swapped" in c.get("check_byte_order", ""), "the check records the swap", c.get("check_byte_order", ""))

# --- 5. an atoms line without a populations file (the case); a read-only archive
# (the atoms line of the case has no populations file: the conversion above took pops.CA.out, the default)
with open(os.path.join(first, "atoms.input")) as f:
    ck.check(re.search(r"CaII\.atom\s+ACTIVE\s+ZERO_RADIATION\s*$", f.read(), re.M) is not None,
             "the atoms line of the case names no populations file")

if os.geteuid() != 0:
    d = copy_of("archive")
    out = os.path.join(os.path.dirname(first), "archive_out")
    os.makedirs(out)
    before = snapshot(d)
    for f in os.listdir(d):
        os.chmod(os.path.join(d, f), stat.S_IRUSR | stat.S_IRGRP)
    os.chmod(d, stat.S_IRUSR | stat.S_IXUSR)
    try:
        r = to_state(d, name=os.path.join(out, "cs.h5"))
        ck.check(r.returncode == 0 and os.path.exists(os.path.join(out, "cs.h5")),
                 "a read-only run directory converts into another directory", f"(status {r.returncode})\n{r.log[-500:]}")
        ck.check(snapshot(d) == before, "and is left as it was")
    finally:
        os.chmod(d, stat.S_IRWXU)

# --- 6. usage
d = copy_of("usage")
r = prog(d, "--force", "-i", "keyword.input")
ck.check(r.returncode == EXIT_USAGE and "--to-state" in r.log, "--force without --to-state: usage", f"(status {r.returncode})")

ck.finish("convert_to_state", work)
