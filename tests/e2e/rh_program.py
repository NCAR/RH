#!/usr/bin/env python3
"""End-to-end test of the one program rh (Q-73 b, c): its three modes, its front ends and its errors.
The old programs it replaced are gone (Q-73 c2). That rh gives what they gave is
`run_tests.py --exact-all` against the build of c1 for run mode and for ray mode (the
ray cases of tests/README.md; 3-D ray mode not), not this test; gcheck mode has
tests/e2e/solver_g.py and the gcheck part of this one, which do not compare with
the old programs.

usage: rh_program.py --rh P [--config-only-3d] [--src DIR] [--work DIR] [-v]

The cases of tests/rhtest/tomlcases.py (1-D and 2-D as in toml_equivalence, 3-D
the smallest atmosphere that exists, FALC_04x04x82), a few iterations each:

 1. run mode: `rh --geometry=plane_Nd keyword.input` and `rh run.toml` (run.geometry
    from the file) write every file, byte for byte alike, with the same status (the
    console text and stats.toml, which has the timings, are not compared);
 2. gcheck mode in 1-D and 2-D (one thread): `rh --mode=gcheck` on the keyword file and on
    the TOML twin (run.mode = "gcheck", solver.method = "fixed_point") gives the same lines
    "gcheck:", exit status and files;
 3. the configuration: --show-config and --convert of rh, with run.geometry and run.mode
    set when --geometry or --mode is given and derived else (run.mode = "gcheck" written
    by --convert);
 4. the errors, with their statuses: no geometry for a keyword file, geometry or
    mode in conflict between the command line and the file, a TOML file without
    run.geometry, a gcheck option outside gcheck mode, -i and an
    argument, an unknown geometry or mode, gcheck mode with another solver method;
 5. ray mode (Q-73 c) after a main run, in 1-D (with a field, so that the background
    is recomputed for the ray; and without, with the ASCII table and the list of
    wavelengths or none), 2-D and 3-D: `rh --mode=ray` on the keyword file (ray.input)
    and on the TOML twin that --convert writes ([ray]) write the same quantities (the XDR ray
    file of the keyword run against the group of rays.h5 of the TOML run, Q-100), with the
    same status; --convert and --show-config of ray mode; the errors of
    ray.input and of [ray].

--config-only-3d (the sanitizer builds of ctest pass it) leaves out the 3-D runs, which
take long under a sanitizer; the configuration of item 3 is checked in 3-D in any case.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import re
import shutil
import struct
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import scratch, tomlcases
from rhtest.compare import compare_dirs
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN, copy_dir, execute
from rhtest.workdir import WorkDir

import argparse

_p = argparse.ArgumentParser(add_help=False)
_p.add_argument("--config-only-3d", action="store_true")
_flags, _rest = _p.parse_known_args()
a = parse(required=("rhf1d",), verbose=True, argv=_rest)   # (a.rh: the program; a.rhf1d: with --geometry=plane_1d)
a.config_only_3d = _flags.config_only_3d
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
GEOMETRY = {"1d": "plane_1d", "2d": "plane_2d", "3d": "plane_3d"}
INPUTS = tomlcases.INPUT_FILES
NOT_COMPARED = {"log.log", "time.txt", "stats.toml",
                "result.h5", "state.h5", "diagnostics.h5", "rays.h5"}   # (the HDF5 files: the TOML run only, Q-99)
USAGE = 64


def written(d):
    return sorted(f for f in os.listdir(d) if f not in INPUTS and f not in NOT_COMPARED)


def read(d, f):
    with open(os.path.join(d, f), "rb") as x:
        return x.read()


H5 = ("result.h5", "state.h5", "diagnostics.h5", "rays.h5")


def same_files(label, d1, d2, rays=False):
    """What the keyword run d1 wrote (the XDR files) and what the TOML run d2 wrote (the HDF5 files,
    no XDR file: Q-100): the same quantities (compare_dirs by value). rays: the XDR ray files
    of d1 (spectrum_*) are in rays.h5 of d2: the intensities are compared apart"""
    f1 = written(d1)
    ck.check(len(f1) >= 6, f"{label}: the run writes files", f"({f1})")
    xdr = [f for f in written(d2) if f.endswith((".out", "J.dat", "Imu.dat")) and f != "brs.out"]
    ck.check(not xdr, f"{label}: the TOML run writes no XDR output file", f"({xdr})")
    ok, summary, lines = compare_dirs(d1, d2, exclude=sorted(INPUTS | {"log.log", "time.txt", "stats.toml"}),
                                      by_value=True, allow_missing=("spectrum_*",) if rays else ())
    ck.check(ok, f"{label}: the same quantities ({summary})", "\n" + "\n".join(lines[:10]))
    if rays:
        for f in sorted(f for f in os.listdir(d1) if f.startswith("spectrum_") and not f.endswith(".asc")):
            if os.path.exists(os.path.join(d2, f)):
                continue                  # (an XDR file in the TOML run: the check above)
            ck.check(ray_same(d1, f, d2), f"{label}: the intensities of {f} are in rays.h5, value for value")


def ray_same(d1, f, d2):
    """The ray file f (XDR: the direction, then I) of d1 and the group of that name (or the only one) of
    the rays.h5 of d2: the same intensities"""
    import h5py
    import numpy as np
    path = os.path.join(d2, "rays.h5")
    if not os.path.exists(path):
        return False
    with h5py.File(path) as h:
        groups = [k for k, v in h.items() if isinstance(v, h5py.Group) and "I" in v]
        if len(groups) != 1:
            return False
        I = h[groups[0]]["I"][()].reshape(-1)
    raw = read(d1, f)
    for nhead in (1, 2):             # the direction: muz (1-D), mux and muz or muy (2-D, 3-D)
        if len(raw) >= 8 * (nhead + I.size):
            x = np.frombuffer(raw[8 * nhead: 8 * (nhead + I.size)], dtype=">f8")
            if np.array_equal(x, I):
                return True
    return False


# --- 1. run mode
MAIN = {}   # the directories of the main runs, which ray mode (5) starts from
MAINT = {}  # the same on the TOML twin: its scratch files have headers (Q-98), which a TOML ray run needs
for geom in ("1d", "2d", "3d"):
    case = "3d_run" if geom == "3d" else geom
    if geom == "3d" and a.config_only_3d:
        continue  # (under a sanitizer: the configuration below, not the run)
    legacy = tomlcases.setup(work, f"{geom}_rh_legacy", case, "legacy")
    r_old = execute(a.rh, legacy, args=(f"--geometry={GEOMETRY[geom]}", "keyword.input"), timeout=900)
    ck.check(r_old.returncode in RAN, f"{geom}: rh on the keyword file completes",
             f"(status {r_old.returncode})\n{r_old.tail(15)}")
    MAIN[geom] = legacy

    toml = tomlcases.setup(work, f"{geom}_rh_toml", case, "toml")
    r = execute(a.rh, toml, args=("run.toml",), timeout=900)
    ck.check(r.returncode == r_old.returncode, f"{geom}: rh on the TOML twin, the same status",
             f"({r.returncode} vs {r_old.returncode})\n{r.tail(15)}")
    same_files(f"{geom} rh run.toml", legacy, toml)
    MAINT[geom] = toml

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


for geom, threads in (("1d", "1"), ("2d", "1")):
    old = gcheck_setup(geom, f"{geom}_gcheck_kw", "legacy", threads)
    r_old = execute(a.rh, old, args=(f"--geometry={GEOMETRY[geom]}", "--mode=gcheck", *GCHECK_ARGS, "keyword.input"),
                    timeout=900)
    lines_old = gcheck_lines(r_old)
    ck.check(len(lines_old) >= 2 and r_old.returncode == 0, f"{geom}: rh gcheck on the keyword file completes",
             f"(status {r_old.returncode})\n{r_old.tail(15)}")
    d = gcheck_setup(geom, f"{geom}_gcheck_toml", "toml", threads)
    r = execute(a.rh, d, args=(*GCHECK_ARGS, "run.toml"), timeout=900)
    ck.check(r.returncode == r_old.returncode, f"{geom} gcheck: rh on the TOML twin, the same status",
             f"({r.returncode} vs {r_old.returncode})\n{r.tail(15)}")
    ck.check(gcheck_lines(r) == lines_old, f"{geom} gcheck: rh on the TOML twin, the same gcheck lines",
             f"\n{gcheck_lines(r)}\nvs\n{lines_old}")
    # what gcheck writes (the background file, the PRD weights)
    ck.check(written(d) == written(old) and
             all(scratch.identical(os.path.join(d, f), os.path.join(old, f))[0] for f in written(d)),
             f"{geom} gcheck: rh on the TOML twin writes the same files", f"({written(d)} vs {written(old)})")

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
    r = config(a.rh, d, g, "--show-config", "keyword.input")
    ck.check(r.returncode == 0, f"{geom}: --show-config of rh on the keyword file runs")
    ck.check(f'\ngeometry = "{GEOMETRY[geom]}"\n' in r.stdout, f"{geom}: run.geometry is set with --geometry")
    ck.check('# mode = "run"  # derived' in r.stdout, f"{geom}: run.mode is derived when not given")
    r2 = config(a.rh, d, g, "--mode=gcheck", "--show-config", "keyword.input")
    ck.check('\nmode = "gcheck"\n' in r2.stdout, f"{geom}: --show-config with --mode=gcheck: run.mode is set",
             f"(status {r2.returncode})\n{r2.stdout[-300:]}")
    rt = config(a.rh, t, "--show-config", "run.toml")
    ck.check(rt.returncode == 0 and f'\ngeometry = "{GEOMETRY[geom]}"\n' in rt.stdout,
             f"{geom}: --show-config of a TOML file runs, run.geometry is set")
    r = config(a.rh, d, g, "--convert", "keyword.input")
    ck.check(r.returncode == 0 and f'geometry = "{GEOMETRY[geom]}"' in r.stdout, f"{geom}: --convert of rh writes run.geometry")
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
os.remove(os.path.join(d, "ray.input"))   # (the keyword file of the errors has no ray.input)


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
fails("ray mode in the file, without [ray]", a.rh, tray, ("run.toml",), EXIT_FATAL, "ray.muz is required in ray mode",
      "run.mode = \"ray\" needs restart.state_file")
fails("ray mode on the command line, without ray.input", a.rh, d, ("--geometry=plane_1d", "--mode=ray", "keyword.input"),
      EXIT_FATAL, "Unable to open inputfile ray.input")
fails("mode conflict with ray in the file", a.rh, tray, ("--mode=gcheck", "run.toml"), EXIT_FATAL, "--mode=gcheck",
      'run.mode = "ray"')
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
r = execute(a.rh, d, args=("--help",), timeout=60, log=None)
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
RAY_GEOM = {"1d": "1d", "1d_ascii": "1d", "1d_zero": "1d", "2d": "2d", "3d": "3d"}


def ray_dir(name, main, text, extra="", keyword=True):
    """A copy of the directory of a main run, ready for ray mode: the active Ca II atom names its
    populations file (ray mode starts from the populations and the J of the main run), and ray.input"""
    d = copy_dir(work, name, main)
    if keyword:     # (the TOML twin names the populations in run.toml)
        atoms = read(d, "atoms.input").decode()
        assert atoms.count("ZERO_RADIATION\n") == 1
        with open(os.path.join(d, "atoms.input"), "w") as f:
            f.write(atoms.replace("ZERO_RADIATION\n", "ZERO_RADIATION  pops.CA.out\n"))
    with open(os.path.join(d, "ray.input"), "w") as f:
        f.write(text)
    if extra:
        with open(os.path.join(d, "keyword.input"), "a") as f:
            f.write(extra)
    return d


def convert_text(d, *args):
    """What --convert writes to standard output (the warnings of the keyword file are on stderr)"""
    r = subprocess.run([a.rh, *args, "--convert", "keyword.input"], cwd=d, stdout=subprocess.PIPE,
                       stderr=subprocess.DEVNULL, text=True, timeout=120)
    return r.returncode, r.stdout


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


# a main run without the field, for the cases that need XDR_ENDIAN = FALSE or no field
nofield = tomlcases.setup(work, "1d_nofield_main", "1d_nofield", "legacy")
r = execute(a.rhf1d, nofield, args=("keyword.input",), timeout=900)
ck.check(r.returncode in RAN, "1d without field: the main run completes", f"(status {r.returncode})\n{r.tail(15)}")
MAIN["1d_ascii"] = MAIN["1d_zero"] = nofield
nofield_t = tomlcases.setup(work, "1d_nofield_main_toml", "1d_nofield", "toml")
r = execute(a.rh, nofield_t, args=("run.toml",), timeout=900)
ck.check(r.returncode in RAN, "1d without field: the main run on the TOML twin completes", f"(status {r.returncode})\n{r.tail(15)}")
MAINT["1d_ascii"] = MAINT["1d_zero"] = nofield_t

for case, main in MAIN.items():
    geom = RAY_GEOM.get(case, case)
    if case not in RAY_INPUT:
        continue
    g = f"--geometry={GEOMETRY[geom]}"
    label = f"ray {case}"
    old = ray_dir(f"{case}_ray_rh", main, RAY_INPUT[case], RAY_KEYWORDS.get(case, ""))
    r_old = execute(a.rh, old, args=(g, "--mode=ray", "keyword.input"), timeout=900)
    ck.check(r_old.returncode == 0 and len(ray_files(old)) >= 1, f"{label}: rh --mode=ray on the keyword file completes",
             f"(status {r_old.returncode})\n{r_old.tail(15)}")
    if case == "1d_ascii":
        ck.check(any(f.endswith(".asc") for f in ray_files(old)), f"{label}: the ASCII table is written")

    # the TOML twin, as --convert writes it
    status, text = convert_text(old, g, "--mode=ray")
    ck.check(status == 0 and 'mode = "ray"' in text and "[ray]" in text and
             "[restart]" in text and "old_populations" in text,
             f"{label}: --convert writes [ray], run.mode, restart.state_file and the atoms' old populations",
             f"(status {status})\n{text[-400:]}")
    ck.check(("ascii_table = true" in text) == (case == "1d_ascii"), f"{label}: ray.ascii_table from XDR_ENDIAN")
    ck.check(("mybackground.ray" in text) == (case == "1d_zero"),
             f"{label}: ray.background_file only when BACKGROUND_RAY_FILE is set")
    toml = ray_dir(f"{case}_ray_toml", MAINT[case], RAY_INPUT[case], keyword=False)
    os.remove(os.path.join(toml, "ray.input"))
    with open(os.path.join(toml, "run.toml"), "w") as f:
        f.write(text)
    r = execute(a.rh, toml, args=("run.toml",), timeout=900)
    ck.check(r.returncode == r_old.returncode, f"{label}: rh on the TOML twin, the same status",
             f"({r.returncode} vs {r_old.returncode})\n{r.tail(15)}")
    same_files(f"{label} rh run.toml", old, toml, rays=True)
    ck.check([l for l in r.stdout.splitlines() if l.startswith("Processing")] ==
             [l for l in r_old.stdout.splitlines() if l.startswith("Processing")],
             f"{label}: the same wavelengths are processed")

    # the configuration read back from the twin is the one of the keyword file
    c1 = execute(a.rh, old, args=(g, "--mode=ray", "--show-config", "keyword.input"), timeout=120, log=None)
    c2 = execute(a.rh, toml, args=("--show-config", "run.toml"), timeout=120, log=None)
    ck.check(c1.returncode == 0 and c2.returncode == 0 and len(ray_table(c1.stdout)) >= 2 and
             ray_table(c1.stdout) == ray_table(c2.stdout) and
             all(("restart" in t.stdout and 'state_file = "state.h5"' in t.stdout) for t in (c1, c2)),
             f"{label}: --show-config: the same [ray] and restart.state_file for the keyword file and its twin",
             f"\n{ray_table(c1.stdout)}\nvs\n{ray_table(c2.stdout)}")
    ck.check('\nmode = "ray"\n' in c1.stdout and 'mode = "ray"' in c2.stdout and
             '# j = true  # derived' in execute(a.rh, old, args=(g, "--show-config", "--mode=ray", "keyword.input"),
                                                          timeout=120, log=None).stdout,
             f"{label}: --show-config: run.mode is ray, and restart.j derived for the keyword file")


# the configuration of ray mode in 3-D, which the sanitizer builds do not run: --convert and
# --show-config need a ray.input and no main run (the 3-D ray.input of the template has muy = 1: B-34)
d3 = ray_dir("3d_ray_config", tomlcases.setup(work, "3d_ray_config_base", "3d_run", "legacy"), RAY_INPUT["3d"])
status, text = convert_text(d3, "--geometry=plane_3d", "--mode=ray")
ck.check(status == 0 and "mux = 0.3" in text and "muy = 0.4" in text and "muz" not in text,
         "ray 3d: --convert writes mux and muy", f"(status {status})\n{text[-300:]}")

# --- 6. the errors of ray.input and [ray]
# (the errors of the input come before any model is read: the directories need no main run)


def stub_pops(d):
    """A populations file that only has the right form (header and n block of one level at one depth): the
    program reads the file of OLD_POPULATIONS before the model (Q-77), the checks against the model come later,
    so that errors found in between (a wavelength beyond the grid) need no main run"""
    ID = b"stub"
    with open(os.path.join(d, "pops.CA.out"), "wb") as f:
        f.write(struct.pack(">ii", len(ID), len(ID)) + ID + struct.pack(">iidd", 1, 1, 1.0, 1.0))
    return d


BASE = {"1d": stub_pops(tomlcases.setup(work, "ray_errors_1d", "1d_nofield", "legacy")),
        "2d": tomlcases.setup(work, "ray_errors_2d", "2d", "legacy"),
        "3d": tomlcases.setup(work, "ray_errors_3d", "3d_run", "legacy")}
rd = ray_dir("ray_errors_dir", BASE["1d"], RAY_INPUT["1d_zero"])
conv = {}
for name in ("1d", "2d", "3d"):
    d_ = ray_dir(f"ray_errors_conv_{name}", BASE[name], RAY_INPUT["1d_zero" if name == "1d" else name])
    conv[name] = convert_text(d_, f"--geometry={GEOMETRY[name]}", "--mode=ray")[1]
Ntoml = [0]


def ray_toml(name, edit):
    """A directory with the TOML file of ray mode for geometry name (1d, 2d, 3d): the converted one, edited"""
    Ntoml[0] += 1
    dd = ray_dir(f"ray_toml_{name}_{Ntoml[0]}", BASE[name], RAY_INPUT["1d_zero" if name == "1d" else name])
    # ray mode reads the state.h5 of a main run: that of the TOML main run of the geometry (1-D: without the field)
    main = nofield_t if name == "1d" else MAINT.get(name)
    if main is not None:
        shutil.copy(os.path.join(main, "state.h5"), dd)
    with open(os.path.join(dd, "run.toml"), "w") as f:
        f.write(edit(conv[name]))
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

# ray.input of the keyword front end
def ray_input_fails(label, name, text, status, *needles):
    dd = ray_dir(f"ray_input_{name}", BASE[name[:2]], text)
    r = execute(a.rh, dd, args=(f"--geometry={GEOMETRY[name[:2]]}", "--mode=ray", "keyword.input"), timeout=300)
    ck.check(r.returncode == status, f"ray.input {label}: status {status}", f"(got {r.returncode})\n{r.tail(8)}")
    for n in needles:
        ck.check(n in r.stdout, f"ray.input {label}: says \"{n}\"", f"\n{r.tail(8)}")
    ck.check(ray_files(dd) == [], f"ray.input {label}: writes no spectrum", f"({ray_files(dd)})")


ray_input_fails("1d muz out of range", "1d_muz", "1.5\n0\n", EXIT_FATAL, "Value of muz = 1.500000 does not lie in interval <0.0, 1.0]")
ray_input_fails("1d without a count", "1d_count", "0.5\n", EXIT_FATAL, "At checkpoint 2. Needed at least 1, read -1 item")
ray_input_fails("1d fewer indices than the count", "1d_few", "0.5\n3\n10 100\n", EXIT_FATAL, "At checkpoint 3. Needed at least 3, read 2 items")
ray_input_fails("1d more indices than the count", "1d_many", "0.5\n1\n10 100\n", EXIT_FATAL,
                "ray.input has more wavelength indices than the 1 that its count gives")
ray_input_fails("1d an index that is no number", "1d_text", "0.5\n2\n10 x\n", EXIT_FATAL, "Wavelength index 2 of ray.input is not an integer")
ray_input_fails("1d a negative count", "1d_neg", "0.5\n-1\n", EXIT_FATAL, "cannot be negative")
ray_input_fails("1d an index beyond the grid", "1d_big", "0.5\n1\n99999\n", EXIT_FATAL, "Illegal value of wave_index[n]: 99999")
ray_input_fails("2d mux out of range", "2d_mux", "1.0 0.5\n0\n", EXIT_FATAL, "Value of mux = 1.000000 does not lie in interval <-1.0, 1.0>")
ray_input_fails("2d inconsistent", "2d_sum", "0.9 0.9\n0\n", EXIT_FATAL, "mux^2 + muz^2 = 1.62")
ray_input_fails("3d no upward component", "3d_up", "0.6 0.8\n0\n", EXIT_FATAL, "no upward component")
ray_input_fails("3d muy out of range", "3d_muy", "0.1 1.0\n0\n", EXIT_FATAL, "Value of muy = 1.000000 does not lie in interval <-1.0, 1.0>")
r = execute(a.rh, rd, args=("--geometry=plane_1d", "--mode=ray", "--show-keywords"), timeout=60, log=None)
ck.check(r.returncode == 0, "ray: --show-keywords needs no ray.input to be right")

ck.finish("rh_program", work)
