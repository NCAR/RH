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

Q-77 c: restart files under other names than the first run wrote (restart.j_file
!= output.j_file, restart.imu_file other than Imu.dat, populations and rates), for
the 1-D case with the field: the same spectrum and J, the restart files untouched
and a restart file named but absent stops at the program's reader with status 70.
For the PRD_ANGLE_DEP case: the memory store reads restart.imu_file, the file store
writes its own Imu.dat and leaves the restart file as it was, and restart files the
run does not write need no write permission (read-only copies).

Q-78 c: the J20.out of a restart is opened for writing only when it is the one the run
writes (next to the output J file), as for J.dat: restart files in ref/ (read-only, with
BACKGROUND_POLARIZATION) and the outputs in out/ (output.dir) leave ref/ untouched and
write out/J.dat and out/J20.out; and dir = "." is the working directory (the J restart
under the written name is opened for writing, so a read-only J.dat stops the run at the
start, as for the keyword file).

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


# A restart with prd.angle_dependence = "full" names the Imu of the earlier run (Q-77 c)
IMU_FILE = rep('[restart]\nj_file = "J.dat"', '[restart]\nj_file = "J.dat"\nimu_file = "Imu.dat"')


def toml_restart(name, edits=()):
    return tomlcases.setup(work, name, "1d_nofield", "toml", variant=tomlcases.restart("toml"),
                           edits=PRD_DEP + [IMU_FILE] + list(edits), copy_from=first, copy_names=COPY)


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
    # output.dir = "." is the working directory: the same path, the same permission (Q-78 c)
    dot = toml_restart("readonly_j_dot", [rep("[output]\n", '[output]\ndir = "."\n')])
    os.chmod(os.path.join(dot, "J.dat"), 0o444)
    fails("with output.dir = \".\" a read-only J.dat stops a restart at the start too (permission r+)", toml_run(dot),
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

# --- 5. the names of the restart files (Q-77 c): other than the first run wrote
c_first = tomlcases.setup(work, "c_first", "1d", "toml")
r = run.execute(a.rhf1d, c_first, ["-i", "run.toml"])
ck.check(r.ran, "c first run ran", f"(status {r.returncode})")
for f in ("J.dat", "pops.CA.out", "radrate.CA.out", "spectrum.out"):
    ck.check(os.path.exists(os.path.join(c_first, f)), f"the first run wrote {f}")

C_COPY = ("J.dat", "pops.CA.out", "radrate.CA.out")
coupled = tomlcases.setup(work, "same_names", "1d", "toml", variant=tomlcases.restart("toml"),
                          copy_from=c_first, copy_names=C_COPY)
r = run.execute(a.rhf1d, coupled, ["-i", "run.toml"])
ck.check(r.ran, "restart under the written names ran", f"(status {r.returncode})")

NAMES = (("J.dat", "Jold.dat"), ("pops.CA.out", "oldpops.out"), ("radrate.CA.out", "oldrate.out"))
other = tomlcases.setup(work, "other_names", "1d", "toml", variant=tomlcases.restart("toml"), edits=[
    rep('j_file = "J.dat"\n\n[output]', 'j_file = "Jold.dat"\n\n[output]'),
    rep('populations_file = "pops.CA.out"', 'populations_file = "oldpops.out"'),
    rep('radrate_file = "radrate.CA.out"', 'radrate_file = "oldrate.out"'),
    rep('damping = true\nj_file = "J.dat"', 'damping = true\nj_file = "Jnew.dat"'),
])
for src, dst in NAMES:
    shutil.copy(os.path.join(c_first, src), os.path.join(other, dst))
r = run.execute(a.rhf1d, other, ["-i", "run.toml"])
ck.check(r.ran, "restart under other names ran", f"(status {r.returncode})")
ck.check(same(os.path.join(coupled, "spectrum.out"), os.path.join(other, "spectrum.out")),
         "the spectra of the two restarts are identical")
ck.check(os.path.exists(os.path.join(other, "Jnew.dat")) and
         same(os.path.join(coupled, "J.dat"), os.path.join(other, "Jnew.dat")),
         "output.j_file is written under its own name, with the J of the other restart")
for src, dst in NAMES:
    ck.check(same(os.path.join(c_first, src), os.path.join(other, dst)), f"the restart file {dst} is left untouched")
ck.check(not os.path.exists(os.path.join(other, "J.dat")), "no J.dat is written when output.j_file is Jnew.dat")

for name, edit, needle in (
        ("absent_j", rep('j_file = "J.dat"\n\n[output]', 'j_file = "nojfile.dat"\n\n[output]'), "nojfile.dat"),
        ("absent_pops", rep('populations_file = "pops.CA.out"', 'populations_file = "nopops.out"'), "nopops.out"),
        ("absent_radrate", rep('radrate_file = "radrate.CA.out"', 'radrate_file = "norate.out"'), "norate.out")):
    d = tomlcases.setup(work, name, "1d", "toml", variant=tomlcases.restart("toml"), edits=[edit],
                        copy_from=c_first, copy_names=C_COPY)
    r = run.execute(a.rhf1d, d, ["-i", "run.toml"])
    ck.check(r.returncode == run.EXIT_FATAL and needle in " ".join(r.stdout.split()),
             f"{name}: status 70 and the name of the file", f"(status {r.returncode})\n{r.stdout[-500:]}")

# --- 6. the Imu restart under another name than Imu.dat (Q-77 c): the memory store reads restart.imu_file
# (not Imu.dat), the file store writes its own Imu.dat and leaves the restart file as it was
OLD_NAMES = (("J.dat", "Jold.dat"), ("Imu.dat", "Imuold.dat"), ("pops.CA.out", "oldpops.out"),
             ("radrate.CA.out", "oldrate.out"))
RENAME = [rep('[restart]\nj_file = "J.dat"\nimu_file = "Imu.dat"', '[restart]\nj_file = "Jold.dat"\nimu_file = "Imuold.dat"'),
          rep('populations_file = "pops.CA.out"', 'populations_file = "oldpops.out"'),
          rep('radrate_file = "radrate.CA.out"', 'radrate_file = "oldrate.out"'),
          rep('damping = true\nj_file = "J.dat"', 'damping = true\nj_file = "Jnew.dat"')]


def renamed(name, edits=()):
    d = tomlcases.setup(work, name, "1d_nofield", "toml", variant=tomlcases.restart("toml"),
                        edits=PRD_DEP + [IMU_FILE] + RENAME + list(edits))
    for src, dst in OLD_NAMES:
        shutil.copy(os.path.join(first, src), os.path.join(d, dst))
    return d


for label, edits in (("memory", [MEMORY]), ("file", [])):
    d = renamed(f"names_imu_{label}", edits)
    r = toml_run(d)
    ck.check(r.ran, f"restart under other names, the Imu in a {label} store, ran", f"(status {r.returncode})\n{r.stdout[-500:]}")
    for f, g in (("spectrum.out", "spectrum.out"), ("Jnew.dat", "J.dat")):
        ck.check(same(os.path.join(by_file, g), os.path.join(d, f)), f"{label} store, other names: {f} as the restart under the written names")
    ck.check(same(os.path.join(first, "Imu.dat"), os.path.join(d, "Imuold.dat")),
             f"{label} store, other names: Imuold.dat is left as it was")
    if label == "file":
        ck.check(os.path.exists(os.path.join(d, "Imu.dat")) and same(os.path.join(by_file, "Imu.dat"), os.path.join(d, "Imu.dat")),
                 "file store, other names: a new Imu.dat with the rows the restart under the written names left")
    else:
        ck.check(not os.path.exists(os.path.join(d, "Imu.dat")), "memory store, other names: no Imu.dat is written")

# --- 7. restart files that the run does not write need no write permission
ro = renamed("names_read_only")
for _, dst in OLD_NAMES:
    os.chmod(os.path.join(ro, dst), 0o444)
r = toml_run(ro)
ck.check(r.ran, "restart under other names from read-only files ran", f"(status {r.returncode})\n{r.stdout[-600:]}")
ck.check(same(os.path.join(by_file, "spectrum.out"), os.path.join(ro, "spectrum.out")),
         "read-only restart files: the spectrum is that of the restart under the written names")
for src, dst in OLD_NAMES:
    ck.check(same(os.path.join(first, src), os.path.join(ro, dst)), f"the read-only restart file {dst} is left untouched")

# --- 8. J20.out of a restart in another directory than the outputs (Q-78 c): read-only restart
# files in ref/, the run writes out/J.dat and out/J20.out
POL = rep("[prd]", "[polarization]\nbackground_polarization = true\n\n[prd]")
p_first = tomlcases.setup(work, "pol_first", "1d_nofield", "toml", edits=[POL])
ck.check(toml_run(p_first).ran, "first run with background_polarization ran")
for f in ("J.dat", "J20.out"):
    ck.check(os.path.exists(os.path.join(p_first, f)), f"the first run wrote {f}")
ref_dir = tomlcases.setup(work, "ref_out", "1d_nofield", "toml", variant=tomlcases.restart("toml"), copy_from=p_first,
                          copy_names=("pops.CA.out", "radrate.CA.out"),
                          edits=[POL, rep('[restart]\nj_file = "J.dat"', '[restart]\nj_file = "ref/J.dat"'),
                                 rep("[output]\n", '[output]\ndir = "out"\n')])
os.mkdir(os.path.join(ref_dir, "ref"))
os.mkdir(os.path.join(ref_dir, "out"))
for f in ("J.dat", "J20.out"):
    shutil.copy(os.path.join(p_first, f), os.path.join(ref_dir, "ref", f))
    os.chmod(os.path.join(ref_dir, "ref", f), 0o444)
r = toml_run(ref_dir)
if os.access(os.path.join(ref_dir, "ref", "J20.out"), os.W_OK):
    print("  (the restart files stay writable for this user: the read-only check is not made)")
ck.check(r.ran, "a restart from read-only ref/J.dat and ref/J20.out with output.dir = out runs",
         f"(status {r.returncode})\n{r.stdout[-600:]}")
for f in ("J.dat", "J20.out"):
    ck.check(os.path.exists(os.path.join(ref_dir, "out", f)), f"out/{f} is written")
    ck.check(same(os.path.join(p_first, f), os.path.join(ref_dir, "ref", f)), f"ref/{f} is left untouched")
ck.check(not os.path.exists(os.path.join(ref_dir, "J20.out")), "no J20.out in the working directory")

ck.finish("restart_files", work)
