#!/usr/bin/env python3
"""End-to-end test of the one program rh (Q-73 b): rh runs literally the same
sequence as rhf1d, rhsc2d, rhsc3d and the gcheck programs.

usage: rh_program.py --rh P --rhf1d P --rhsc2d P --rhsc3d P --gcheck1d P
                     [--gcheck2d P] [--src DIR] [--work DIR] [-v]

The cases of tests/rhtest/tomlcases.py (1-D and 2-D as in toml_equivalence, 3-D
the smallest atmosphere that exists, FALC_04x04x82), a few iterations each:

 1. run mode: `rh --geometry=plane_Nd keyword.input` and `rh run.toml` (run.geometry
    from the file) write every file the old program writes, byte for byte (the
    console text and time.out, which has the timings, are not compared);
 2. gcheck mode in 1-D (and 2-D at one thread, with --gcheck2d): `rh --mode=gcheck`
    on the keyword file and on the TOML twin (run.mode = "gcheck",
    solver.method = "fixed_point") gives the lines "gcheck:" and the exit status of
    the old gcheck program;
 3. the configuration: --show-config and --convert of rh equal those of the old
    program, up to the lines of run.geometry and run.mode (set instead of derived
    when --geometry or --mode is given; run.mode = "gcheck" written by --convert);
 4. the errors, with their statuses: no geometry for a keyword file, geometry or
    mode in conflict between the command line and the file, a TOML file without
    run.geometry, ray mode, a gcheck option outside gcheck mode, -i and an
    argument, an unknown geometry or mode, gcheck mode with another solver method,
    and the old programs, which take none of --geometry, --mode (a usage error).

--config-only-3d (the sanitizer builds of ctest pass it) leaves out the 3-D runs, which
take long under a sanitizer; the configuration of item 3 is checked in 3-D in any case.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import re
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN, execute
from rhtest.workdir import WorkDir

import argparse

_p = argparse.ArgumentParser(add_help=False)
_p.add_argument("--config-only-3d", action="store_true")
_flags, _rest = _p.parse_known_args()
a = parse(required=("rh", "rhf1d", "rhsc2d", "rhsc3d", "gcheck1d"), optional=("gcheck2d",), verbose=True,
          argv=_rest)
a.config_only_3d = _flags.config_only_3d
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
OLD = {"1d": a.rhf1d, "2d": a.rhsc2d, "3d": a.rhsc3d}
GEOMETRY = {"1d": "plane_1d", "2d": "plane_2d", "3d": "plane_3d"}
INPUTS = tomlcases.INPUT_FILES
NOT_COMPARED = {"time.out", "log.log", "time.txt", "stats.toml"}
USAGE = 64


def written(d):
    return sorted(f for f in os.listdir(d) if f not in INPUTS and f not in NOT_COMPARED)


def read(d, f):
    with open(os.path.join(d, f), "rb") as x:
        return x.read()


def same_files(label, d1, d2):
    f1, f2 = written(d1), written(d2)
    ck.check(len(f1) >= 6, f"{label}: the run writes files", f"({f1})")
    ck.check(f1 == f2, f"{label}: the same files", f"({f1} vs {f2})")
    for f in f1:
        if f in f2:
            ck.check(read(d1, f) == read(d2, f), f"{label}: {f} identical")


# --- 1. run mode
for geom in ("1d", "2d", "3d"):
    case = "3d_run" if geom == "3d" else geom
    if geom == "3d" and a.config_only_3d:
        continue  # (under a sanitizer: the configuration below, not the run)
    old = tomlcases.setup(work, f"{geom}_old", case, "legacy")
    r_old = execute(OLD[geom], old, args=("-i", "keyword.input"), timeout=900)
    ck.check(r_old.returncode in RAN, f"{geom}: the old program completes", f"(status {r_old.returncode})\n{r_old.tail(15)}")

    legacy = tomlcases.setup(work, f"{geom}_rh_legacy", case, "legacy")
    r = execute(a.rh, legacy, args=(f"--geometry={GEOMETRY[geom]}", "keyword.input"), timeout=900)
    ck.check(r.returncode == r_old.returncode, f"{geom}: rh on the keyword file, the same status",
             f"({r.returncode} vs {r_old.returncode})\n{r.tail(15)}")
    same_files(f"{geom} rh keyword.input", old, legacy)

    toml = tomlcases.setup(work, f"{geom}_rh_toml", case, "toml")
    r = execute(a.rh, toml, args=("run.toml",), timeout=900)
    ck.check(r.returncode == r_old.returncode, f"{geom}: rh on the TOML twin, the same status",
             f"({r.returncode} vs {r_old.returncode})\n{r.tail(15)}")
    same_files(f"{geom} rh run.toml", old, toml)

# --- 2. gcheck mode
G_LEGACY = "\nSOLVER = FIXED_POINT\nNG_ORDER = 0\nPRD_NG_ORDER = 0\nPRD_ITER_LIMIT = 0\n"
GCHECK_ARGS = ("--steps", "3", "--lag", "1")


def gcheck_setup(geom, name, front, threads):
    d = tomlcases.setup(work, name, geom, front)
    if front == "legacy":
        with open(os.path.join(d, "keyword.input"), "a") as f:
            f.write(G_LEGACY)
    else:
        text = read(d, "run.toml").decode()
        text = text.replace('geometry = "%s"' % GEOMETRY[geom], 'geometry = "%s"\nmode = "gcheck"' % GEOMETRY[geom])
        text = text.replace("[solver]", '[solver]\nmethod = "fixed_point"', 1)
        with open(os.path.join(d, "run.toml"), "w") as f:
            f.write(text)
    if threads != "1":
        for fn in ("keyword.input", "run.toml"):
            p = os.path.join(d, fn)
            if os.path.exists(p):
                t = read(d, fn).decode().replace("N_THREADS = 1", f"N_THREADS = {threads}").replace(
                    "threads = 1", f"threads = {threads}")
                with open(p, "w") as f:
                    f.write(t)
    return d


def gcheck_lines(r):
    """The lines of gcheck, without the time per evaluation"""
    return [re.sub(r"[0-9.]+ s per evaluation", "T s per evaluation", l)
            for l in r.stdout.splitlines() if l.startswith("gcheck:")]


gchecks = [("1d", a.gcheck1d, "1")]
if a.gcheck2d:
    gchecks.append(("2d", a.gcheck2d, "1"))
for geom, program, threads in gchecks:
    old = gcheck_setup(geom, f"{geom}_gcheck_old", "legacy", threads)
    r_old = execute(program, old, args=GCHECK_ARGS, timeout=900)
    lines_old = gcheck_lines(r_old)
    ck.check(len(lines_old) >= 2 and r_old.returncode == 0, f"{geom}: the old gcheck program completes",
             f"(status {r_old.returncode})\n{r_old.tail(15)}")
    for front, name, args in (("legacy", "gcheck_rh_legacy", (f"--geometry={GEOMETRY[geom]}", "--mode=gcheck", *GCHECK_ARGS, "keyword.input")),
                              ("toml", "gcheck_rh_toml", (*GCHECK_ARGS, "run.toml"))):
        d = gcheck_setup(geom, f"{geom}_{name}", front, threads)
        r = execute(a.rh, d, args=args, timeout=900)
        ck.check(r.returncode == r_old.returncode, f"{geom} gcheck: rh on {front}, the same status",
                 f"({r.returncode} vs {r_old.returncode})\n{r.tail(15)}")
        ck.check(gcheck_lines(r) == lines_old, f"{geom} gcheck: rh on {front}, the same gcheck lines",
                 f"\n{gcheck_lines(r)}\nvs\n{lines_old}")
        # what gcheck writes (the background file, the PRD weights) is the old program's
        ck.check(written(d) == written(old) and all(read(d, f) == read(old, f) for f in written(d)),
                 f"{geom} gcheck: rh on {front} writes the files of the old program", f"({written(d)} vs {written(old)})")

# the old gcheck program on the TOML twin (run.mode = "gcheck") gives its keyword-file run's lines
d = gcheck_setup("1d", "1d_gcheck_old_toml", "toml", "1")
r_old = execute(a.gcheck1d, gcheck_setup("1d", "1d_gcheck_old_kw", "legacy", "1"), args=GCHECK_ARGS, timeout=900)
r = execute(a.gcheck1d, d, args=(*GCHECK_ARGS, "-i", "run.toml"), timeout=900)
ck.check(r.returncode == r_old.returncode == 0 and gcheck_lines(r) == gcheck_lines(r_old) and len(gcheck_lines(r)) >= 2,
         "1d: the old gcheck program on the TOML twin equals its keyword-file run", f"(status {r.returncode})\n{r.tail(8)}")

# --- 3. the configuration
LINE = re.compile(r"^#? ?(geometry|mode) = .*$", re.M)


def config(program, d, *args):
    r = execute(program, d, args=args, timeout=120, log=None)
    return r


def strip_run(text):
    return LINE.sub("", text)


for geom in ("1d", "2d", "3d"):
    d = tomlcases.setup(work, f"{geom}_config", "3d_run" if geom == "3d" else geom, "legacy")
    t = tomlcases.setup(work, f"{geom}_config_toml", "3d_run" if geom == "3d" else geom, "toml")
    g = f"--geometry={GEOMETRY[geom]}"
    o = config(OLD[geom], d, "--show-config")
    r = config(a.rh, d, g, "--show-config", "keyword.input")
    ck.check(o.returncode == 0 and r.returncode == 0, f"{geom}: --show-config of rh and of the old program run")
    ck.check(strip_run(o.stdout) == strip_run(r.stdout), f"{geom}: --show-config of rh equals the old program's"
             " (but run.geometry and run.mode)")
    ck.check(f'\ngeometry = "{GEOMETRY[geom]}"\n' in r.stdout and f'\n# geometry = "{GEOMETRY[geom]}"  # derived' in o.stdout,
             f"{geom}: run.geometry is set with --geometry, derived for the old program")
    ck.check('# mode = "run"  # derived' in r.stdout, f"{geom}: run.mode is derived when not given")
    r2 = config(a.rh, d, g, "--mode=gcheck", "--show-config", "keyword.input")
    ck.check('\nmode = "gcheck"\n' in r2.stdout, f"{geom}: --show-config with --mode=gcheck: run.mode is set",
             f"(status {r2.returncode})\n{r2.stdout[-300:]}")
    o = config(OLD[geom], t, "--show-config", "-i", "run.toml")
    r = config(a.rh, t, "--show-config", "run.toml")
    ck.check(o.stdout == r.stdout and o.returncode == 0, f"{geom}: --show-config of a TOML file: rh equals the old program")
    o = config(OLD[geom], d, "--convert")
    r = config(a.rh, d, g, "--convert", "keyword.input")
    ck.check(o.returncode == 0 and o.stdout == r.stdout, f"{geom}: --convert of rh equals the old program's")
    ck.check('\nmode = "run"' not in r.stdout and '"gcheck"' not in r.stdout,
             f"{geom}: --convert writes no run.mode for run")

# --convert in gcheck mode (the keyword file with the fixed-point settings)
d = gcheck_setup("1d", "1d_convert_gcheck", "legacy", "1")
r = config(a.rh, d, "--geometry=plane_1d", "--mode=gcheck", "--convert", "keyword.input")
ck.check(r.returncode == 0 and 'mode = "gcheck"' in r.stdout and 'geometry = "plane_1d"' in r.stdout,
         "1d: --convert with --mode=gcheck writes run.mode", f"\n{r.stdout[-400:]}")

# --- 4. the errors
d = tomlcases.setup(work, "errors_legacy", "1d", "legacy")
t = tomlcases.setup(work, "errors_toml", "1d", "toml")
tr = tomlcases.setup(work, "errors_toml_nogeometry", "1d", "toml")
with open(os.path.join(tr, "run.toml"), "w") as f:
    f.write(read(t, "run.toml").decode().replace('geometry = "plane_1d"\n', ""))
tm = tomlcases.setup(work, "errors_toml_mode", "1d", "toml")
with open(os.path.join(tm, "run.toml"), "w") as f:
    f.write(read(t, "run.toml").decode().replace('geometry = "plane_1d"', 'geometry = "plane_1d"\nmode = "run"'))
tray = tomlcases.setup(work, "errors_toml_ray", "1d", "toml")
with open(os.path.join(tray, "run.toml"), "w") as f:
    f.write(read(t, "run.toml").decode().replace('geometry = "plane_1d"', 'geometry = "plane_1d"\nmode = "ray"'))


tg = tomlcases.setup(work, "errors_toml_gcheck", "1d", "toml")
with open(os.path.join(tg, "run.toml"), "w") as f:
    f.write(read(t, "run.toml").decode().replace('geometry = "plane_1d"', 'geometry = "plane_1d"\nmode = "gcheck"'))
tt = tomlcases.setup(work, "errors_toml_runint", "1d", "toml")
with open(os.path.join(tt, "run.toml"), "w") as f:
    f.write("run = 3\n")


def fails(label, program, d, args, status, *needles):
    r = execute(program, d, args=args, timeout=120)
    ck.check(r.returncode == status, f"{label}: status {status}", f"(got {r.returncode})\n{r.tail(8)}")
    for n in needles:
        ck.check(n in r.stdout, f"{label}: says \"{n}\"", f"\n{r.tail(8)}")
    ck.check(written(d) == [], f"{label}: writes no output file", f"({written(d)})")


fails("no geometry for a keyword file", a.rh, d, ("keyword.input",), EXIT_FATAL, "legacy keyword files need --geometry")
fails("no geometry, the default input", a.rh, d, (), EXIT_FATAL, "legacy keyword files need --geometry")
fails("no run.geometry", a.rh, tr, ("run.toml",), EXIT_FATAL, "run.geometry is required (or --geometry)")
fails("geometry conflict", a.rh, t, ("--geometry=plane_2d", "run.toml"), EXIT_FATAL, "--geometry=plane_2d",
      'run.geometry = "plane_1d"')
fails("mode conflict", a.rh, tm, ("--mode=gcheck", "run.toml"), EXIT_FATAL, "--mode=gcheck", 'run.mode = "run"')
fails("mode conflict, the other way", a.rh, tg, ("--mode=run", "run.toml"), EXIT_FATAL, "--mode=run", 'run.mode = "gcheck"')
fails("[run] is not a table", a.rh, tt, ("run.toml",), EXIT_FATAL, '"run" is a table, not an integer')
fails("ray mode in the file", a.rh, tray, ("run.toml",), EXIT_FATAL, "ray mode is Q-73 (c)")
fails("ray mode on the command line", a.rh, d, ("--geometry=plane_1d", "--mode=ray", "keyword.input"), EXIT_FATAL,
      "ray mode is Q-73 (c)")
fails("gcheck option outside gcheck mode", a.rh, d, ("--geometry=plane_1d", "--steps", "3", "keyword.input"), USAGE,
      "'--steps' is for gcheck mode only")
fails("gcheck option, TOML in run mode", a.rh, t, ("--fd", "run.toml"), USAGE, "'--fd' is for gcheck mode only")
fails("gcheck value, checked in gcheck mode", a.rh, d, ("--geometry=plane_1d", "--mode=gcheck", "--lag", "9", "--steps", "3",
                                                      "keyword.input"), EXIT_FATAL, "need 1 <= --lag <= --steps")
fails("-i and an argument", a.rh, d, ("--geometry=plane_1d", "-i", "keyword.input", "keyword.input"), USAGE, "given twice")
fails("two arguments", a.rh, d, ("--geometry=plane_1d", "keyword.input", "other.input"), USAGE, "unexpected argument")
fails("unknown geometry", a.rh, d, ("--geometry=plane_4d", "keyword.input"), USAGE, "plane_4d")
fails("unknown mode", a.rh, d, ("--geometry=plane_1d", "--mode=fast", "keyword.input"), USAGE, "'fast'")
fails("gcheck mode with another solver, TOML", a.rh, t, ("--mode=gcheck", "run.toml"), EXIT_FATAL,
      "gcheck mode checks the map G of solver.method = \"fixed_point\"")
fails("gcheck mode with another solver, keyword file", a.rh, d, ("--geometry=plane_1d", "--mode=gcheck", "keyword.input"),
      EXIT_FATAL, "gcheck checks the map G of SOLVER = FIXED_POINT")
fails("old program: --geometry", a.rhf1d, d, ("--geometry=plane_1d",), USAGE, "unrecognized option")
fails("old program: --mode", a.rhsc2d, d, ("--mode=run",), USAGE, "unrecognized option")
fails("old program: a gcheck option", a.rhf1d, d, ("--steps", "10"), USAGE, "unrecognized option")
fails("old program: a second argument", a.rhf1d, d, ("keyword.input",), USAGE, "unexpected argument")
r = execute(a.rh, d, args=("--help",), timeout=60, log=None)
ck.check(r.returncode == 0 and "1 to 63 completed with problems" in r.stdout and "--geometry=NAME" in r.stdout
         and "--mode=NAME" in r.stdout, "rh --help: the options and the exit statuses")

ck.finish("rh_program", work)
