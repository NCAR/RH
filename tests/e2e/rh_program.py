#!/usr/bin/env python3
"""End-to-end test of the one program rh (Q-73 b, c, Q-122): its three modes, its front ends and its errors.
rh reads TOML files only (Q-123): the keyword twins of tests/rhtest/tomlcases.py are converted by rh-convert, and what
rh gives for the converted twin must be what it gives for the hand-written TOML. That rh gives what the old
programs gave is `run_tests.py --exact-all` against a baseline build, not this test; gcheck mode has
tests/e2e/solver_g.py and the gcheck part of this one.

usage: rh_program.py --rh P [--config-only-3d] [--src DIR] [--work DIR] [-v]

The cases of tests/rhtest/tomlcases.py (1-D and 2-D as in toml_equivalence, 3-D
the smallest atmosphere that exists, FALC_04x04x82), a few iterations each:

 1. run mode: `rh run.toml` for the converted keyword twin (rh-convert --geometry=plane_Nd) and for the hand-written
    TOML write the same files (the HDF5 files by value, the scratch files byte for byte), with the same status (the
    console text and stats.toml, which has the timings, are not compared);
 2. gcheck mode in 1-D and 2-D (one thread): `rh run.toml` with run.mode = "gcheck" (the converted twin, with the
    keyword file's fixed-point settings, to which the mode is added: rh-convert has no gcheck mode; and the
    hand-written TOML with solver.method = "fixed_point") gives the same lines "gcheck:", exit status and files;
 3. the configuration: --show-config of rh on a TOML file, with run.geometry and run.mode
    set when --geometry or --mode is given and derived else;
 4. the errors, with their statuses: geometry or mode in conflict between the command line and
    the file, a TOML file without run.geometry, a gcheck option outside gcheck mode, -i and an
    argument, an unknown geometry or mode, gcheck mode with another solver method;
 5. ray mode (Q-73 c) after a main run, in 1-D (with a field, so that the background
    is recomputed for the ray; and without, with the ASCII table and the list of
    wavelengths or none), 2-D and 3-D: `rh run.toml` of the TOML that rh-convert --mode=ray makes of the keyword
    twin (ray.input and the atoms' pops file) and of the hand-written TOML with [ray], mode = "ray" and [restart]
    write the same quantities (rays.h5, the HDF5 files by value), with the same status and the same wavelengths;
    the [ray] of the two as --show-config prints it is the same;
 6. the errors of [ray].

Dropped in Q-122 (they test how the keyword reader of the old rh handled the files, or the text rh --convert wrote;
the converter's tests, tests/e2e/convert*.py, own them): rh on a keyword file without --geometry; the
--show-config and --convert of rh on keyword files (run.geometry set by --geometry, run.mode derived), the
--convert in gcheck mode; the text of the converted ray TOML ([ray], run.mode, restart.state_file, old_populations,
ray.ascii_table from XDR_ENDIAN, ray.background_file only when BACKGROUND_RAY_FILE is set), mux and muy of the 3-D
conversion, the [ray] and restart.j of --show-config of the keyword file; the errors of ray.input (the
values out of range, the counts, the index that is no number) and of `--mode=ray` without a ray.input; the
gcheck errors that name the keyword (SOLVER = FIXED_POINT), --lag and the other usage errors on a keyword file
(the same errors are checked on the TOML file).

--config-only-3d (the sanitizer builds of ctest pass it) leaves out the 3-D runs, which
take long under a sanitizer; the configuration of item 3 is checked in 3-D in any case.

Python 3 standard library, numpy and h5py (status 77, skipped, without them). Exit status 0 = pass.
"""
import os
import re
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5cmp, h5out, run as runmod, scratch, tomlcases   # (h5out: status 77 without numpy and h5py)
from rhtest.compare import compare_dirs
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN, copy_dir, execute
from rhtest.workdir import WorkDir

import argparse

_p = argparse.ArgumentParser(add_help=False)
_p.add_argument("--config-only-3d", action="store_true")
_flags, _rest = _p.parse_known_args()
a = parse(required=("rhf1d", "rhsc2d", "rhsc3d", "solveray1d", "solveray2d", "solveray3d"), verbose=True, argv=_rest)
a.config_only_3d = _flags.config_only_3d
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
GEOMETRY = {"1d": "plane_1d", "2d": "plane_2d", "3d": "plane_3d"}
PROG = {"1d": a.rhf1d, "2d": a.rhsc2d, "3d": a.rhsc3d}              # (rh-convert's geometry and mode)
RAYPROG = {"1d": a.solveray1d, "2d": a.solveray2d, "3d": a.solveray3d}
INPUTS = tomlcases.INPUT_FILES
NOT_COMPARED = {"log.log", "time.txt", "stats.toml",
                "result.h5", "state.h5", "diagnostics.h5", "rays.h5"}   # (the HDF5 files: by value, below)
USAGE = 64


def written(d):
    return sorted(f for f in os.listdir(d) if f not in INPUTS and f not in NOT_COMPARED)


def read(d, f):
    with open(os.path.join(d, f), "rb") as x:
        return x.read()


def put(d, f, text):
    with open(os.path.join(d, f), "w") as x:
        x.write(text)


H5 = ("result.h5", "state.h5", "diagnostics.h5", "rays.h5")


def same_files(label, d1, d2, rays=False):
    """What the run of the converted keyword twin d1 wrote and what the run of the hand-written TOML d2 wrote: the same
    files, the HDF5 files with the same values (h5cmp.diff, /provenance excepted), the scratch files and the
    other files byte for byte. rays: rays.h5 is there"""
    f1, f2 = written(d1), written(d2)
    h1 = [f for f in H5 if os.path.isfile(os.path.join(d1, f))]
    h2 = [f for f in H5 if os.path.isfile(os.path.join(d2, f))]
    ck.check(len(f2) + len(h2) >= 4, f"{label}: the run writes files", f"({f2} and {h2})")
    ck.check(f1 == f2, f"{label}: the converted twin writes the same files", f"({f1} vs {f2})")
    for d in (d1, d2):
        xdr = [f for f in written(d) if f.endswith((".out", "J.dat", "Imu.dat")) and f != "brs.out"]
        ck.check(not xdr, f"{label}: the run writes no XDR output file", f"({xdr})")
    ck.check(h1 == h2 and (not rays or "rays.h5" in h2) and len(h2) >= 1, f"{label}: the same HDF5 files are written", f"({h1} vs {h2})")
    diff = [f"{f}: {p}" for f in h2 if f in h1 for p in h5cmp.diff(os.path.join(d1, f), os.path.join(d2, f))]
    ck.check(not diff, f"{label}: the HDF5 files have the same values ({', '.join(h2)})", "\n" + "\n".join(diff[:10]))
    ok, summary, lines = compare_dirs(d1, d2, exclude=sorted(INPUTS | NOT_COMPARED), required=())
    ck.check(ok, f"{label}: the scratch and the other files are the same ({summary})", "\n" + "\n".join(lines[:10]))


# --- 1. run mode
MAIN = {}   # the directories of the main runs of the converted twins, which ray mode (5) starts from
MAINT = {}  # the same of the hand-written TOML: its scratch files have headers (Q-98), which a TOML ray run needs
for geom in ("1d", "2d", "3d"):
    case = "3d_run" if geom == "3d" else geom
    if geom == "3d" and a.config_only_3d:
        continue  # (under a sanitizer: the configuration below, not the run)
    conv = tomlcases.setup_converted(work, f"{geom}_rh_converted", case, PROG[geom])
    r_conv = execute(a.rh, conv, args=("run.toml",), timeout=900)
    ck.check(r_conv.returncode in RAN, f"{geom}: rh on the converted keyword twin completes",
             f"(status {r_conv.returncode})\n{r_conv.tail(15)}")
    MAIN[geom] = conv

    toml = tomlcases.setup(work, f"{geom}_rh_toml", case, "toml", like_converted=True)
    r = execute(a.rh, toml, args=("run.toml",), timeout=900)
    ck.check(r.returncode == r_conv.returncode, f"{geom}: rh on the hand-written TOML, the same status",
             f"({r.returncode} vs {r_conv.returncode})\n{r.tail(15)}")
    same_files(f"{geom} rh run.toml", conv, toml)
    MAINT[geom] = toml

# --- 2. gcheck mode
G_LEGACY = "\nSOLVER = FIXED_POINT\nNG_ORDER = 0\nPRD_NG_ORDER = 0\nPRD_ITER_LIMIT = 0\n"
GCHECK_ARGS = ("--steps", "3", "--lag", "1")


def gcheck_setup(geom, name, front):
    """The converted keyword twin with the fixed-point settings (rh-convert has no gcheck mode: the mode is
    added to its TOML), or the hand-written TOML (front "toml")"""
    mode = lambda t: t.replace('geometry = "%s"' % GEOMETRY[geom], 'geometry = "%s"\nmode = "gcheck"' % GEOMETRY[geom], 1)
    if front == "converted":
        d = tomlcases.setup(work, name, geom, "legacy")
        with open(os.path.join(d, "keyword.input"), "a") as f:
            f.write(G_LEGACY)
        runmod.convert_keywords(PROG[geom], d)
        text = read(d, "run.toml").decode()
        assert 'geometry = "%s"' % GEOMETRY[geom] in text, text[:300]
        put(d, "run.toml", mode(text))
    else:
        d = tomlcases.setup(work, name, geom, "toml", like_converted=True)
        text = mode(read(d, "run.toml").decode()).replace("[solver]", '[solver]\nmethod = "fixed_point"', 1)
        put(d, "run.toml", text)
    return d


def gcheck_lines(r):
    """The lines of gcheck, without the time per evaluation"""
    return [re.sub(r"[0-9.]+ s per evaluation", "T s per evaluation", l)
            for l in r.stdout.splitlines() if l.startswith("gcheck:")]


for geom in ("1d", "2d"):
    old = gcheck_setup(geom, f"{geom}_gcheck_conv", "converted")
    r_old = execute(a.rh, old, args=(*GCHECK_ARGS, "run.toml"), timeout=900)
    lines_old = gcheck_lines(r_old)
    ck.check(len(lines_old) >= 2 and r_old.returncode == 0, f"{geom}: rh gcheck on the converted keyword twin completes",
             f"(status {r_old.returncode})\n{r_old.tail(15)}")
    d = gcheck_setup(geom, f"{geom}_gcheck_toml", "toml")
    r = execute(a.rh, d, args=(*GCHECK_ARGS, "run.toml"), timeout=900)
    ck.check(r.returncode == r_old.returncode, f"{geom} gcheck: rh on the hand-written TOML, the same status",
             f"({r.returncode} vs {r_old.returncode})\n{r.tail(15)}")
    ck.check(gcheck_lines(r) == lines_old, f"{geom} gcheck: rh on the hand-written TOML, the same gcheck lines",
             f"\n{gcheck_lines(r)}\nvs\n{lines_old}")
    # what gcheck writes (the background file, the PRD weights)
    ck.check(written(d) == written(old) and
             all(scratch.identical(os.path.join(d, f), os.path.join(old, f))[0] for f in written(d)),
             f"{geom} gcheck: rh on the hand-written TOML writes the same files", f"({written(d)} vs {written(old)})")

# --- 3. the configuration
LINE = re.compile(r"^#? ?(geometry|mode) = .*$", re.M)


def config(program, d, *args):
    r = execute(program, d, args=args, timeout=120, log=None)
    return r


for geom in ("1d", "2d", "3d"):
    t = tomlcases.setup(work, f"{geom}_config_toml", "3d_run" if geom == "3d" else geom, "toml")
    tn = tomlcases.setup(work, f"{geom}_config_nogeometry", "3d_run" if geom == "3d" else geom, "toml")
    put(tn, "run.toml", read(tn, "run.toml").decode().replace('geometry = "%s"\n' % GEOMETRY[geom], "", 1))
    g = f"--geometry={GEOMETRY[geom]}"
    rt = config(a.rh, t, "--show-config", "run.toml")
    ck.check(rt.returncode == 0 and f'\ngeometry = "{GEOMETRY[geom]}"\n' in rt.stdout,
             f"{geom}: --show-config of a TOML file runs, run.geometry is set")
    ck.check('# mode = "run"  # derived' in rt.stdout, f"{geom}: run.mode is derived when not given")
    r = config(a.rh, tn, g, "--show-config", "run.toml")
    ck.check(r.returncode == 0 and f'\ngeometry = "{GEOMETRY[geom]}"\n' in r.stdout,
             f"{geom}: --show-config with --geometry and a file without run.geometry: run.geometry is set",
             f"(status {r.returncode})\n{r.stdout[-300:]}")
    tf = tomlcases.setup(work, f"{geom}_config_fixed_point", "3d_run" if geom == "3d" else geom, "toml",
                         edits=(lambda x: x.replace("[solver]", '[solver]\nmethod = "fixed_point"', 1),))   # (gcheck mode needs it)
    r2 = config(a.rh, tf, "--mode=gcheck", "--show-config", "run.toml")
    ck.check('\nmode = "gcheck"\n' in r2.stdout, f"{geom}: --show-config with --mode=gcheck: run.mode is set",
             f"(status {r2.returncode})\n{r2.stdout[-300:]}")

# --- 4. the errors
t = tomlcases.setup(work, "errors_toml", "1d", "toml")
tr = tomlcases.setup(work, "errors_toml_nogeometry", "1d", "toml")
put(tr, "run.toml", read(t, "run.toml").decode().replace('geometry = "plane_1d"\n', ""))
tm = tomlcases.setup(work, "errors_toml_mode", "1d", "toml")
put(tm, "run.toml", read(t, "run.toml").decode().replace('geometry = "plane_1d"', 'geometry = "plane_1d"\nmode = "run"'))
tray = tomlcases.setup(work, "errors_toml_ray", "1d", "toml")
put(tray, "run.toml", read(t, "run.toml").decode().replace('geometry = "plane_1d"', 'geometry = "plane_1d"\nmode = "ray"'))
tg = tomlcases.setup(work, "errors_toml_gcheck", "1d", "toml")
put(tg, "run.toml", read(t, "run.toml").decode().replace('geometry = "plane_1d"', 'geometry = "plane_1d"\nmode = "gcheck"'))
tt = tomlcases.setup(work, "errors_toml_runint", "1d", "toml")
put(tt, "run.toml", "run = 3\n")


def fails(label, program, d, args, status, *needles):
    r = execute(program, d, args=args, timeout=120)
    ck.check(r.returncode == status, f"{label}: status {status}", f"(got {r.returncode})\n{r.tail(8)}")
    for n in needles:
        ck.check(n in r.stdout, f"{label}: says \"{n}\"", f"\n{r.tail(8)}")
    ck.check(written(d) == [], f"{label}: writes no output file", f"({written(d)})")


fails("no run.geometry", a.rh, tr, ("run.toml",), EXIT_FATAL, "run.geometry is required (or --geometry)")
fails("geometry conflict", a.rh, t, ("--geometry=plane_2d", "run.toml"), EXIT_FATAL, "--geometry=plane_2d",
      'run.geometry = "plane_1d"')
fails("mode conflict", a.rh, tm, ("--mode=gcheck", "run.toml"), EXIT_FATAL, "--mode=gcheck", 'run.mode = "run"')
fails("mode conflict, the other way", a.rh, tg, ("--mode=run", "run.toml"), EXIT_FATAL, "--mode=run", 'run.mode = "gcheck"')
fails("[run] is not a table", a.rh, tt, ("run.toml",), EXIT_FATAL, '"run" is a table, not an integer')
fails("ray mode in the file, without [ray]", a.rh, tray, ("run.toml",), EXIT_FATAL, "ray.muz is required in ray mode",
      "run.mode = \"ray\" needs restart.state_file")
fails("mode conflict with ray in the file", a.rh, tray, ("--mode=gcheck", "run.toml"), EXIT_FATAL, "--mode=gcheck",
      'run.mode = "ray"')
fails("gcheck option outside gcheck mode", a.rh, t, ("--steps", "3", "run.toml"), USAGE,
      "'--steps' is for gcheck mode only")
fails("gcheck option, TOML in run mode", a.rh, t, ("--fd", "run.toml"), USAGE, "'--fd' is for gcheck mode only")
fails("gcheck value, checked in gcheck mode", a.rh, tg, ("--lag", "9", "--steps", "3", "run.toml"), EXIT_FATAL,
      "need 1 <= --lag <= --steps")
fails("-i and an argument", a.rh, t, ("-i", "run.toml", "run.toml"), USAGE, "given twice")
fails("two arguments", a.rh, t, ("run.toml", "other.toml"), USAGE, "unexpected argument")
fails("unknown geometry", a.rh, t, ("--geometry=plane_4d", "run.toml"), USAGE, "plane_4d")
fails("unknown mode", a.rh, t, ("--mode=fast", "run.toml"), USAGE, "'fast'")
fails("gcheck mode with another solver, TOML", a.rh, t, ("--mode=gcheck", "run.toml"), EXIT_FATAL,
      "gcheck mode checks the map G of solver.method = \"fixed_point\"")
r = execute(a.rh, t, args=("--help",), timeout=60, log=None)
ck.check(r.returncode == 0 and "1 to 63 completed with problems" in r.stdout and "--geometry=NAME" in r.stdout
         and "--mode=NAME" in r.stdout and "Ray mode exits with 0 (success), 64 or 70." in r.stdout,
         "rh --help: the options and the exit statuses")

# --- 5. ray mode: after a main run, one ray
RAY_INPUT = {"1d": "0.5\n3\n10 100 200\n",       # muz; 3 wavelengths (chi and S are written for them)
             "1d_ascii": "0.5\n2\n10 100\n",      # + XDR_ENDIAN = FALSE: the ASCII table
             "1d_zero": "0.5\n0\n",              # no wavelengths; BACKGROUND_RAY_FILE named
             "2d": "0.5 0.5\n2\n10 100\n",       # mux muz
             "3d": "0.3 0.4\n2\n10 100\n"}       # mux muy (mux^2 + muy^2 < 1: B-34)
RAY_KEYWORDS = {"1d_ascii": "XDR_ENDIAN = FALSE\n", "1d_zero": "BACKGROUND_RAY_FILE = mybackground.ray\n"}
RAY_TOML = {"1d_ascii": "ascii_table = true\n", "1d_zero": 'background_file = "mybackground.ray"\n'}   # (the same, as keys of [ray])
RAY_GEOM = {"1d": "1d", "1d_ascii": "1d", "1d_zero": "1d", "2d": "2d", "3d": "3d"}
COSINES = {"1d": ("muz",), "2d": ("mux", "muz"), "3d": ("mux", "muy")}


def ray_section(case, extra=""):
    """The [ray] table of ray.input of the case (a key of RAY_INPUT), as the hand-written TOML has it"""
    rows = RAY_INPUT[case].splitlines()
    n = int(rows[1])
    waves = rows[2].split() if n else []
    out = "\n[ray]\n"
    out += "".join(f"{k} = {v}\n" for k, v in zip(COSINES[RAY_GEOM[case]], rows[0].split()))
    out += "wavelengths = [%s]\n" % ", ".join(waves)
    return out + extra


def ray_text(text, case, extra=""):
    """The hand-written TOML text of a main run, as the TOML of ray mode for the case: run.mode, the restart from
    the state.h5 of the main run (J and the populations of Ca II), [ray]"""
    geom = RAY_GEOM[case]
    for old, new in (('geometry = "%s"' % GEOMETRY[geom], 'geometry = "%s"\nmode = "ray"' % GEOMETRY[geom]),
                     ("[output]", '[restart]\nstate_file = "state.h5"\nj = true\n\n[output]'),
                     ('active = true, initial = "zero_radiation"', 'active = true, initial = "old_populations"')):
        assert text.count(old) == 1, (old, text)
        text = text.replace(old, new)
    return text.rstrip("\n") + "\n" + ray_section(case, extra)


def ray_dir_conv(name, case, main):
    """A copy of the directory of a converted main run, ready for ray mode as a keyword file: the active Ca II atom
    names its populations file, and ray.input; converted with rh-convert --mode=ray. The state.h5 of the main run is
    the restart file."""
    d = copy_dir(work, name, main)
    atoms = read(d, "atoms.input").decode()
    assert atoms.count("ZERO_RADIATION\n") == 1
    put(d, "atoms.input", atoms.replace("ZERO_RADIATION\n", "ZERO_RADIATION  pops.CA.out\n"))
    put(d, "ray.input", RAY_INPUT[case])
    if case in RAY_KEYWORDS:
        with open(os.path.join(d, "keyword.input"), "a") as f:
            f.write(RAY_KEYWORDS[case])
    runmod.convert_keywords(RAYPROG[RAY_GEOM[case]], d)
    return d


def ray_dir_toml(name, case, main):
    """A copy of the directory of a hand-written main run with the TOML of ray mode"""
    d = copy_dir(work, name, main)
    put(d, "run.toml", ray_text(read(d, "run.toml").decode(), case, RAY_TOML.get(case, "")))
    return d


def ray_files(d):
    return [f for f in os.listdir(d) if f.startswith("spectrum_") or f == "rays.h5"]


def ray_table(text):
    """The lines of the table [ray] of a configuration, as set (--show-config marks the others)"""
    out, inside = [], False
    for line in text.splitlines():
        if line.startswith("["):
            inside = (line == "[ray]")
        elif inside and line.strip():
            out.append(re.sub(r"\s+# (default|derived)$", "", line.lstrip("# ")))
    return out


# a main run without the field, for the cases that need no field (the ASCII table, no wavelengths)
nofield = tomlcases.setup_converted(work, "1d_nofield_main", "1d_nofield", a.rhf1d)
r = execute(a.rh, nofield, args=("run.toml",), timeout=900)
ck.check(r.returncode in RAN, "1d without field: the main run completes (converted twin)", f"(status {r.returncode})\n{r.tail(15)}")
MAIN["1d_ascii"] = MAIN["1d_zero"] = nofield
nofield_t = tomlcases.setup(work, "1d_nofield_main_toml", "1d_nofield", "toml")
r = execute(a.rh, nofield_t, args=("run.toml",), timeout=900)
ck.check(r.returncode in RAN, "1d without field: the main run of the hand-written TOML completes", f"(status {r.returncode})\n{r.tail(15)}")
MAINT["1d_ascii"] = MAINT["1d_zero"] = nofield_t

for case, main in MAIN.items():
    geom = RAY_GEOM.get(case, case)
    if case not in RAY_INPUT:
        continue
    label = f"ray {case}"
    old = ray_dir_conv(f"{case}_ray_conv", case, main)
    r_old = execute(a.rh, old, args=("run.toml",), timeout=900)
    ck.check(r_old.returncode == 0 and len(ray_files(old)) >= 1, f"{label}: rh run.toml of the converted keyword twin completes",
             f"(status {r_old.returncode})\n{r_old.tail(15)}")
    if case == "1d_ascii":
        ck.check(any(f.endswith(".asc") for f in ray_files(old)), f"{label}: the ASCII table is written")

    toml = ray_dir_toml(f"{case}_ray_toml", case, MAINT[case])
    r = execute(a.rh, toml, args=("run.toml",), timeout=900)
    ck.check(r.returncode == r_old.returncode, f"{label}: rh on the hand-written TOML, the same status",
             f"({r.returncode} vs {r_old.returncode})\n{r.tail(15)}")
    same_files(f"{label} rh run.toml", old, toml, rays=True)
    ck.check([l for l in r.stdout.splitlines() if l.startswith("Processing")] ==
             [l for l in r_old.stdout.splitlines() if l.startswith("Processing")],
             f"{label}: the same wavelengths are processed")

    # the configuration read back from the hand-written TOML is the one of the converted twin
    c1 = execute(a.rh, old, args=("--show-config", "run.toml"), timeout=120, log=None)
    c2 = execute(a.rh, toml, args=("--show-config", "run.toml"), timeout=120, log=None)
    ck.check(c1.returncode == 0 and c2.returncode == 0 and len(ray_table(c2.stdout)) >= 2 and
             ray_table(c1.stdout) == ray_table(c2.stdout) and
             all(("restart" in t.stdout and 'state_file = "state.h5"' in t.stdout) for t in (c1, c2)),
             f"{label}: --show-config: the same [ray] and restart.state_file for the converted twin and the hand-written TOML",
             f"\n{ray_table(c1.stdout)}\nvs\n{ray_table(c2.stdout)}")
    ck.check('\nmode = "ray"\n' in c1.stdout and '\nmode = "ray"\n' in c2.stdout,
             f"{label}: --show-config: run.mode is ray")

# --- 6. the errors of [ray]
# (the errors of the input come before any model is read: the directories need no main run, only the state.h5)
BASE = {"1d": ("1d_nofield", "1d_zero", nofield_t), "2d": ("2d", "2d", MAINT.get("2d")), "3d": ("3d_run", "3d", MAINT.get("3d"))}
Ntoml = [0]


def ray_toml(name, edit):
    """A directory with the TOML file of ray mode for geometry name (1d, 2d, 3d), edited"""
    Ntoml[0] += 1
    case, ray_case, main = BASE[name]
    # ray mode reads the state.h5 of a main run: that of the hand-written main run of the geometry (1-D: without the field)
    dd = tomlcases.setup(work, f"ray_toml_{name}_{Ntoml[0]}", case, "toml",
                         copy_from=main, copy_names=("state.h5",) if main else (), like_converted=True)
    put(dd, "run.toml", edit(ray_text(read(dd, "run.toml").decode(), ray_case)))
    return dd


def swap(old, new):
    def edit(text):
        assert text.count(old) == 1, (old, text)
        return text.replace(old, new)
    return edit


def ray_fails(label, name, edit, status, *needles):
    dd = ray_toml(name, edit)
    r = execute(a.rh, dd, args=("run.toml",), timeout=300)
    ck.check(r.returncode == status, f"ray {label}: status {status}", f"(got {r.returncode})\n{r.tail(8)}")
    for n in needles:
        ck.check(n in r.stdout, f"ray {label}: says \"{n}\"", f"\n{r.tail(8)}")
    ck.check(ray_files(dd) == [], f"ray {label}: writes no spectrum", f"({ray_files(dd)})")


muz1, mux3, muy3 = "muz = 0.5\n", "mux = 0.3\n", "muy = 0.4\n"
ray_fails("1d: muz out of range", "1d", swap(muz1, "muz = 1.5\n"), EXIT_FATAL, "ray.muz = 1.5 does not lie in the interval (0, 1]")
ray_fails("1d: muz zero", "1d", swap(muz1, "muz = 0.0\n"), EXIT_FATAL, "ray.muz = 0 does not lie")
ray_fails("1d: muz missing", "1d", swap(muz1, ""), EXIT_FATAL, "ray.muz is required in ray mode in plane_1d")
ray_fails("1d: mux is for 2-D and 3-D", "1d", swap(muz1, muz1 + "mux = 0.1\n"), EXIT_FATAL,
          "ray.mux is for plane_2d and plane_3d only")
ray_fails("1d: muy is for 3-D", "1d", swap(muz1, muz1 + "muy = 0.1\n"), EXIT_FATAL, "ray.muy is for plane_3d only")
ray_fails("2d: ascii_table is for 1-D", "2d", swap("wavelengths = [", "ascii_table = true\nwavelengths = ["), EXIT_FATAL,
          "ray.ascii_table is for plane_1d only")
ray_fails("2d: mux out of range", "2d", swap("mux = 0.5\n", "mux = 1.0\n"), EXIT_FATAL,
          "ray.mux = 1 does not lie in the interval (-1, 1)")
ray_fails("2d: inconsistent cosines", "2d", swap("mux = 0.5\nmuz = 0.5\n", "mux = 0.9\nmuz = 0.9\n"), EXIT_FATAL,
          "mux^2 + muz^2 = 1.62 exceeds 1")
ray_fails("3d: muz is for 1-D and 2-D", "3d", swap(mux3, mux3 + "muz = 0.1\n"), EXIT_FATAL, "ray.muz is for plane_1d and plane_2d only")
ray_fails("3d: no upward component", "3d", swap(mux3 + muy3, "mux = 0.9\nmuy = 0.9\n"), EXIT_FATAL,
          "leave no upward component")
ray_fails("3d: muy missing", "3d", swap(muy3, ""), EXIT_FATAL, "ray.muy is required in ray mode in plane_3d")
ray_fails("1d: wavelengths are integers", "1d", swap("wavelengths = []", 'wavelengths = ["a"]'), EXIT_FATAL,
          "ray.wavelengths must be an array of integers")
ray_fails("1d: a wavelength beyond the grid", "1d", swap("wavelengths = []", "wavelengths = [99999]"), EXIT_FATAL,
          "Illegal value of wave_index[n]: 99999")
ray_fails("1d: a negative wavelength", "1d", swap("wavelengths = []", "wavelengths = [-1]"), EXIT_FATAL,
          "Illegal value of wave_index[n]:   -1")
ray_fails("1d: without restart.state_file", "1d",
          lambda t: swap(', initial = "old_populations"', "")(swap('[restart]\nstate_file = "state.h5"\nj = true\n\n', "")(t)),
          EXIT_FATAL,
          'run.mode = "ray" needs restart.state_file and restart.j = true')
dd = ray_toml("1d", swap('mode = "ray"\n', ""))
r = execute(a.rh, dd, args=("run.toml",), timeout=60)
ck.check(r.returncode == EXIT_FATAL and "[ray] is for run.mode = \"ray\"" in r.stdout, "ray: [ray] in run mode is an error",
         f"(status {r.returncode})\n{r.tail(8)}")

ck.finish("rh_program", work)
