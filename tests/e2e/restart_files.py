#!/usr/bin/env python3
"""End-to-end test of the restart files read by the program (Q-77 b).

usage: restart_files.py --rh PATH --twosolves PATH [--src DIR] [--work DIR] [-v]

A first run of the 1-D case with PRD_ANGLE_DEP (three rays, so that it
writes Imu.dat) leaves J.dat, Imu.dat, pops.CA.out and radrate.CA.out. Then:

 - the TOML restart with the Imu in a memory store (storage.imu.store =
   "memory", new with Q-77 b) and the one with the file store write the same
   spectrum, J and populations, byte for byte, and the memory restart leaves
   Imu.dat as it was;
 - an Imu.dat one row short and a missing Imu.dat stop the memory restart
   with status 70 and the text of the reader;
 - a J.dat that cannot be written stops a restart at the start (the core
   opened it r+ and so does the program), while the ray mode, which writes
   no J, reads it;
 - the library-client checks: a client that attaches no J, no J20 (BACKGROUND_
   POLARIZATION) or no filled Imu store gets RH_E_STATE from initSolution
   (the driver twosolves, RH_TWO_SOLVES_OMIT).

Python 3 standard library only. Exit status 0 = pass.
"""
import filecmp
import os
import shutil
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest import run
from rhtest.cli import parse
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "solveray1d", "twosolves"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)


def rep(old, new):
    def f(text):
        assert text.count(old) == 1, old
        return text.replace(old, new, 1)
    return f


def same(x, y):
    return os.path.exists(x) and os.path.exists(y) and filecmp.cmp(x, y, shallow=False)


def squash(text):
    return " ".join(text.split())


PRD_DEP = [rep("n_rays = 5", "n_rays = 3"), rep('angle_dependence = "averaged"', 'angle_dependence = "full"')]
MEMORY = rep('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"')
COPY = ("J.dat", "pops.CA.out", "radrate.CA.out", "Imu.dat")


def toml_restart(name, edits=()):
    return tomlcases.setup(work, name, "1d_nofield", "toml", variant=tomlcases.restart("toml"),
                           edits=PRD_DEP + list(edits), copy_from=first, copy_names=COPY)


def toml_run(d):
    return run.execute(a.rhf1d, d, ["-i", "run.toml"])


def fails(label, r, needle):
    ck.check(r.returncode == run.EXIT_FATAL and needle in squash(r.stdout), label,
             f"(status {r.returncode}, wanted 70 and {needle!r})\n{r.stdout[-600:]}")


first = tomlcases.setup(work, "first", "1d_nofield", "toml", edits=PRD_DEP)
r = toml_run(first)
ck.check(r.ran, "first run ran", f"(status {r.returncode})")
for f in COPY + ("spectrum.out",):
    ck.check(os.path.exists(os.path.join(first, f)), f"first run wrote {f}")

# --- 1. the Imu restart in memory and in a file: the same run
by_file = toml_restart("restart_imu_file")
by_memory = toml_restart("restart_imu_memory", [MEMORY])
ck.check(toml_run(by_file).ran, "restart with the Imu in a file ran")
r = toml_run(by_memory)
ck.check(r.ran, "restart with the Imu in memory ran", f"(status {r.returncode})\n{r.stdout[-500:]}")
for f in ("spectrum.out", "J.dat", "pops.CA.out"):
    ck.check(same(os.path.join(by_file, f), os.path.join(by_memory, f)),
             f"memory and file Imu restarts: {f} identical")
ck.check(same(os.path.join(first, "Imu.dat"), os.path.join(by_memory, "Imu.dat")),
         "the memory restart leaves Imu.dat as it was")

# --- 2. the Imu file: one row short, missing
ROW = 82 * 8   # FALC_82
short = toml_restart("imu_short", [MEMORY])
path = os.path.join(short, "Imu.dat")
os.truncate(path, os.path.getsize(path) - ROW)
fails("an Imu.dat one row short stops the memory restart (status 70, the sizes)", toml_run(short), "Imu.dat has")
missing = toml_restart("imu_missing", [MEMORY])
os.remove(os.path.join(missing, "Imu.dat"))
fails("a missing Imu.dat stops the memory restart (status 70)", toml_run(missing),
      "Unable to open input file Imu.dat")

# --- 3. J.dat opened read and write when the run rewrites it
readonly = toml_restart("readonly_j")
os.chmod(os.path.join(readonly, "J.dat"), 0o444)
if os.access(os.path.join(readonly, "J.dat"), os.W_OK):
    print("  (J.dat stays writable for this user: the read-only cases are skipped)")
else:
    fails("a read-only J.dat stops a restart at the start (permission r+)", toml_run(readonly),
          "Unable to open input file J.dat with permission r+")
    # ray mode writes no J: a read-only J.dat is read
    main = tomlcases.setup(work, "main_legacy", "1d_nofield", "legacy")
    ck.check(run.execute(a.rhf1d, main, ["keyword.input"]).ran, "main run of the ray case ran")
    ray = tomlcases.setup(work, "ray", "1d_nofield", "legacy", variant=tomlcases.restart("legacy"), copy_from=main,
                          copy_names=("J.dat", "pops.CA.out", "radrate.CA.out", "background.dat", "*.ray", "brs.out",
                                      "metals.out", "molecules.out", "PRD_*.dat"))
    with open(os.path.join(ray, "ray.input"), "w") as f:
        f.write("0.5\n0\n")
    os.chmod(os.path.join(ray, "J.dat"), 0o444)
    r = run.execute(a.solveray1d, ray, ["keyword.input"])
    ck.check(r.ran and any(f.startswith("spectrum_") for f in os.listdir(ray)),
             "ray mode reads a read-only J.dat", f"(status {r.returncode})\n{r.stdout[-600:]}")

# --- 4. a library client that did not attach what a restart needs: RH_E_STATE
os.environ["RH_TWO_SOLVES"] = "solve"
j20_first = tomlcases.setup(work, "first_j20", "1d_nofield", "legacy")
with open(os.path.join(j20_first, "keyword.input"), "a") as f:
    f.write("BACKGROUND_POLARIZATION = TRUE\n")
ck.check(run.execute(a.rhf1d, j20_first, ["keyword.input"]).ran, "first run with BACKGROUND_POLARIZATION ran")
j20 = tomlcases.setup(work, "omit_j20", "1d_nofield", "legacy", variant=tomlcases.restart("legacy"),
                      copy_from=j20_first, copy_names=("J.dat", "J20.out", "pops.CA.out", "radrate.CA.out"))
with open(os.path.join(j20, "keyword.input"), "a") as f:
    f.write("BACKGROUND_POLARIZATION = TRUE\n")
for what, d, args in (("J", toml_restart("omit_j"), ["-i", "run.toml"]),
                      ("J20", j20, []),
                      ("Imu", toml_restart("omit_imu", [MEMORY]), ["-i", "run.toml"])):
    os.environ["RH_TWO_SOLVES_OMIT"] = what
    r = run.execute(a.twosolves, d, args)
    needle = "of an earlier run (STARTING_J = OLD_J)"
    fails(f"a client with no {what} attached: initSolution stops with RH_E_STATE (status 70)", r, needle)
    ck.check("rhReadRestart" in squash(r.stdout), f"the message for {what} names rhReadRestart")
os.environ.pop("RH_TWO_SOLVES_OMIT")

ck.finish("restart_files", work)
