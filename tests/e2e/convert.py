#!/usr/bin/env python3
"""End-to-end test of rh-convert, the converter keyword.input -> TOML (Q-72 c, Q-120).

usage: convert.py --rh PATH [--rhconvert PATH] [--src DIR] [--work DIR] [-v]

For the keyword-file cases of tests/rhtest/tomlcases.py (the 1-D field-free
case, with two Kurucz line lists, restarted with OLD_J from the J and the Ca II
populations of its first run, the small 2-D case, and the configuration of the
3-D one, which is not run):
 1. `rh-convert --geometry=... -i keyword.input` exits 0, writes only the TOML document to standard output
    and no file, and the document parses (tomllib, where the interpreter has it).
 2. `rh --show-config` of the converted document exits 0, and the document runs without a warning from the options
    (rh no longer reads keyword files, Q-122: the comparison of --show-config of the keyword file with that of the
    document is gone; the equality of the runs is that of run_tests.py --via-toml and toml_equivalence.py).
 3. For the cases that run: the converted document runs, writes its HDF5 files and no XDR file (the comparison with
    the files of the run of the keyword file is gone for the same reason). The restart case restarts from the state.h5
    of the run of the converted first case (the keyword restart from J.dat and pops.CA.out is restart.state_file).
 4. A case with every kind of keyword that is not a rename (settings the legacy
    front end ignores or accepts at an "off" value, N_THREADS = 0, a radrate name,
    COOLING_OUTPUT, LIMIT_MEMORY, XDR_ENDIAN = FALSE, ANGLE_SET of 2-D in 1-D, NRAYS in
    2-D, B_STRENGTH_CHAR without a field, ...) is converted with a comment each;
    NON_ICE = TRUE is converted with the name of the file a TOML run reads (state.h5).
 5. What cannot be converted fails with status 70, a message naming the keyword,
    and nothing on standard output: a .toml file as input, an
    ACTIVE atom with OLD_J and no populations file, a 2-D file with no ANGLE_SET, a
    value the TOML reader rejects, an initial solution that is not named, ZERO_RADIATION on a passive atom.
    The failure of a write to a full disk (/dev/full) is status 70 with a message.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import re
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest import cli
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d", "rhsc3d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
if not a.rhconvert:
    sys.exit("no rh-convert next to rh (give --rhconvert)")
PROGRAM = {"1d": a.rhf1d, "2d": a.rhsc2d, "3d": a.rhsc3d}

try:
    import tomllib
except ImportError:
    tomllib = None


def prog(program, d, *args):
    """rh-convert with the geometry of program (a cli.Prog)"""
    return subprocess.run([a.rhconvert, "--geometry=" + cli.GEOMETRY[program.geom], *args], cwd=d,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=300)


def convert(label, case, d):
    """Convert the keyword file of d; check 1 and 2; returns the document."""
    before = set(os.listdir(d))
    r = prog(PROGRAM[case], d)
    ck.check(r.returncode == 0, f"{label}: rh-convert exits 0", f"(status {r.returncode})\n{r.stderr[-800:]}")
    ck.check(set(os.listdir(d)) == before, f"{label}: rh-convert writes no file")
    ck.check(r.stdout.startswith("# RH configuration for"), f"{label}: standard output is the document")
    with open(os.path.join(d, "converted.toml"), "w") as f:
        f.write(r.stdout)
    if tomllib is not None:
        try:
            tomllib.loads(r.stdout)
            ck.check(True, f"{label}: the document is TOML")
        except tomllib.TOMLDecodeError as e:
            ck.check(False, f"{label}: the document is TOML", str(e))
    new = subprocess.run(cli.argv(PROGRAM[case], "-i", "converted.toml", "--show-config"), cwd=d, stdout=subprocess.PIPE,
                         stderr=subprocess.PIPE, text=True, timeout=300)
    ck.check(new.returncode == 0, f"{label}: --show-config of the document exits 0",
             f"(status {new.returncode})\n{new.stderr[-800:]}")
    return r.stdout


def compare(label, case, variant=None, copy_from=None, copy_names=()):
    """Convert the keyword case and run the converted document (restarting from the files copy_names of the
    directory copy_from: the state.h5 of an earlier run). Returns the directory, the result of the run and the document."""
    variant = variant("legacy") if callable(variant) else variant
    d = tomlcases.setup(work, f"{label}_converted", case, "legacy", variant=variant, copy_from=copy_from,
                        copy_names=copy_names)
    doc = convert(label, case, d)
    r = execute(PROGRAM[case], d, args=("-i", "converted.toml"), timeout=600)
    ck.check(r.returncode in RAN, f"{label}: the converted run completes", f"(status {r.returncode})\n{r.tail(15)}")
    written = sorted(f for f in os.listdir(d) if f in ("result.h5", "state.h5"))
    ck.check(written == ["result.h5", "state.h5"], f"{label}: the converted run writes result.h5 and state.h5", f"({written})")
    xdr = [f for f in os.listdir(d) if f.endswith((".out", "J.dat", "Imu.dat")) and f != "brs.out"]
    ck.check(not xdr, f"{label}: the converted run writes no XDR output file", f"({xdr})")
    bad = [l for l in r.stdout.splitlines()
           if ("WARNING" in l or "ERROR" in l) and
           any(x in l for x in ("readValues", "readConfigToml", "optionsSet", "optionsFinish", "setThreadValue"))]
    ck.check(not bad, f"{label}: the converted run has no warning or error from the options", "\n" + "\n".join(bad))
    return d, r, doc


# --- 1 to 3: the cases that run (the first one is run to make the state.h5 that the restart case reads)
d, r, doc = compare("1d", "1d")
ck.check("[restart]" not in doc and re.search(r"^j = true$", doc, re.M) is not None and "j_file" not in doc,
         "1d: J_FILE is output.j = true, no [restart]")
out = doc[doc.index("[output]"):doc.index("[species]")]
ck.check(all(re.search(rf"^{k} = true$", out, re.M) for k in ("j", "opacity", "metals", "background", "stats")) and
         not re.search(r"^(molecules|brs|result_file|state_file|diagnostics_file|rays_file|atmos_file|opacity_file) =", out, re.M),
         "1d: [output] has the booleans, no molecules or brs, no names of files", out)
first_conv = d
d, r, doc = compare("2d", "2d")
ck.check('set = "gl"' in doc and "n_inclination = 3" in doc and "n_azimuth = 2" in doc,
         "2d: SET_GL_3X2 is set = gl with its two integers")
ck.check("n_rays" not in doc, "2d: no n_rays")
d, r, doc = compare("1d_kurucz", "1d", tomlcases.kurucz)
ck.check("line_lists = [" in doc and all(('"%s"' % n) in doc for n in tomlcases.KURUCZ_LISTS),
         "1d_kurucz: the names of the list file are the line_lists, comments dropped")
ck.check("Kurucz lines from file" in r.stdout, "1d_kurucz: the run reads the Kurucz lines")
d, r, doc = compare("1d_restart", "1d", tomlcases.restart, first_conv, ("state.h5",))
ck.check('[restart]\nstate_file = "state.h5"\nj = true' in doc and "j_file" not in doc,
         "1d_restart: OLD_J is restart.state_file and restart.j = true")
ck.check('{ file = "../../Atoms/CaII.atom", active = true, initial = "old_populations" }' in doc,
         "1d_restart: the active atom starts from its populations (those of restart.state_file)")

# the configuration of the 3-D case (not run)
d3 = tomlcases.setup(work, "3d_legacy", "3d", "legacy")
doc = convert("3d", "3d", d3)
ck.check('geometry = "plane_3d"' in doc, "3d: run.geometry")
ck.check("# INTERPOLATE_2D = BEZIER_2D: not written" in doc and not re.search(r"^interp_2d =", doc, re.M),
         "3d: INTERPOLATE_2D is dropped with a comment")

# the stores (Q-160): memory, and a note, for 2-D and 3-D with the default background.dat; files for 1-D and for
# another name or a reuse; --store=memory|file overrides
MEM_NOTE = "keeps the background, the PRD weights and the angle-dependent intensities in memory"
FILE_NOTE = "--store=memory selects it for this conversion"
STORES = ("background", "prd_weights", "imu")


def stores(label, case, edit=None, args=(), want=None, notes=(), nonotes=()):
    """Convert case (its keyword.input edited by edit) with args; want: "memory" or "file" for the three stores, or
    "error" (status not 0, nothing on standard output)"""
    variant = dict(legacy=edit) if edit else None
    dd = tomlcases.setup(work, f"stores_{label}", case, "legacy", variant=variant)
    r = prog(PROGRAM[case], dd, *args)
    if want == "error":
        ck.check(r.returncode != 0 and r.stdout == "" and "OLD_BACKGROUND" in r.stderr and "--store=memory" in r.stderr,
                 f"stores {label}: an error that names both, no document", f"(status {r.returncode}) {r.stderr[-300:]}")
        return
    t = r.stdout
    ck.check(r.returncode == 0 and all(f'[storage.{s}]\nstore = "{want}"' in t for s in STORES),
             f"stores {label}: the three stores are {want}", f"(status {r.returncode}) {r.stderr[-300:]}")
    ck.check(("file = " in t[t.find("[storage.background]"):t.find("[storage.background]") + 80]) == (want == "file"),
             f"stores {label}: the background file is written for the file store only")
    for n in notes:
        ck.check(t.count(n) == 1, f"stores {label}: the note says '{n}'")
    for n in nonotes:
        ck.check(n not in t, f"stores {label}: no note '{n}'")


for geom_ in ("2d", "3d"):
    stores(f"{geom_}_default", geom_, want="memory", notes=(MEM_NOTE, "brings the file store back"), nonotes=(FILE_NOTE,))
    stores(f"{geom_}_name", geom_, lambda t: t.replace("BACKGROUND_FILE = background.dat", "BACKGROUND_FILE = bg.dat"),
           want="file", notes=("BACKGROUND_FILE is not background.dat", FILE_NOTE), nonotes=(MEM_NOTE,))
    stores(f"{geom_}_dotslash", geom_, lambda t: t.replace("BACKGROUND_FILE = background.dat", "BACKGROUND_FILE = ./background.dat"),
           want="memory", notes=(MEM_NOTE,))
    stores(f"{geom_}_reuse", geom_, lambda t: t + "OLD_BACKGROUND = TRUE\n", want="file",
           notes=("OLD_BACKGROUND = TRUE", FILE_NOTE), nonotes=(MEM_NOTE,))
    stores(f"{geom_}_store_file", geom_, args=("--store=file",), want="file", nonotes=(MEM_NOTE, FILE_NOTE))
    stores(f"{geom_}_memory_reuse", geom_, lambda t: t + "OLD_BACKGROUND = TRUE\n", args=("--store=memory",), want="error")
stores("1d_default", "1d", want="file", nonotes=(MEM_NOTE, FILE_NOTE))
stores("1d_store_memory", "1d", args=("--store=memory",), want="memory", notes=(MEM_NOTE,))
stores("1d_memory_reuse", "1d", lambda t: t.replace("OLD_BACKGROUND = FALSE", "OLD_BACKGROUND = TRUE"), args=("--store=memory",),
       want="error")
r = prog(PROGRAM["1d"], d1 := tomlcases.setup(work, "stores_bad", "1d", "legacy"), "--store=disk")
ck.check(r.returncode == 64 and "memory or file" in r.stderr, "--store=disk is a usage error (64)", f"({r.returncode}) {r.stderr[-200:]}")

# NON_ICE = TRUE converts: the file the legacy front end reads is named (Q-74 b)
d = tomlcases.setup(work, "non_ice_legacy", "1d", "legacy", variant=dict(legacy=lambda t: t + "NON_ICE = TRUE\n"))
# (the document names the state.h5 that a TOML run reads, Q-100)
doc = convert("1d_non_ice", "1d", d)
ck.check("non_ice = true" in doc and 'non_ice_file = "state.h5"' in doc,
         "1d_non_ice: NON_ICE = TRUE is non_ice = true with non_ice_file = state.h5 (the /molecules of a state file, Q-100)")

# --- 4: keywords that are not a rename
EXTRA = """ANGLE_SET = SET_A4
INTERPOLATE_2D = LINEAR_2D
S_INTERPOLATION_LONGCHAR = S_BEZIER3
ATMOS_ITOP = none
NG_ORDER = 0
NG_MOLECULES = TRUE
PRD_ITER_LIMIT = 0
COOLING_OUTPUT = cool.out
LIMIT_MEMORY = FALSE
XDR_ENDIAN = FALSE
"""


def drops(text):
    text = text.replace("N_THREADS = 1", "N_THREADS = 0").replace("RADRATE_OUTPUT = radrate.out",
                                                                  "RADRATE_OUTPUT = foo.out")
    return text + EXTRA


d = tomlcases.setup(work, "drops_legacy", "1d", "legacy", variant=dict(legacy=drops))
doc = convert("1d_drops", "1d", d)
notes = doc.split("[species]")[0].split("[output]")[1]
for needle in ("# N_THREADS = 0: not written", "# RADRATE_OUTPUT = foo.out: the name is not kept",
               "# ANGLE_SET = SET_A4: not written", "# INTERPOLATE_2D = LINEAR_2D: not written",
               "# S_INTERPOLATION_LONGCHAR = S_BEZIER3: not written", "# NG_ORDER = 0: not written",
               "# NG_MOLECULES = TRUE: not written ([solver.ng] is not used with SOLVER = ANDERSON)",
               "# PRD_ITER_LIMIT = 0: not written",
               "# COOLING_OUTPUT = cool.out: dropped", "# LIMIT_MEMORY = FALSE: dropped",
               "# PRINT_CPU = FALSE: dropped"):
    ck.check(needle in notes, f"1d_drops: a comment: {needle}")
ck.check('field_format = "native"' in doc, "1d_drops: XDR_ENDIAN = FALSE is field_format = native")
ck.check("[ray]" not in doc and "ascii_table" not in doc, "1d_drops: no [ray] outside ray mode")
ck.check(not re.search(r"^(threads|interp_2d|source_longchar|itop_file) =", doc, re.M) and "n_rays = 5" in doc,
         "1d_drops: threads, interp_2d, source_longchar are not written, n_rays is")

# 2-D with the keywords of 1-D: NRAYS, ATMOS_ITOP, the Gauss-Lobatto set, B_STRENGTH_CHAR with no field
d = tomlcases.setup(work, "drops2d_legacy", "2d", "legacy", variant=dict(
    legacy=lambda t: t + "NRAYS = 4\nATMOS_ITOP = top.dat\nB_STRENGTH_CHAR = 0.1\nN_THREADS = 2\n"))
doc = convert("2d_drops", "2d", d)
for needle in ("# NRAYS = 4: not written", "# ATMOS_ITOP = top.dat: not written",
               "# B_STRENGTH_CHAR = 0.1: not written"):
    ck.check(needle in doc, f"2d_drops: a comment: {needle}")
ck.check("threads = 2" in doc, "2d_drops: threads = 2")

# LIMIT_MEMORY = TRUE (NG only) warns; BACKGROUND_RAY_FILE is named; a control character in a
# value that goes into a comment is escaped
d = tomlcases.setup(work, "quirks_legacy", "1d", "legacy", variant=dict(
    legacy=lambda t: t + "SOLVER = NG\nLIMIT_MEMORY = TRUE\nBACKGROUND_RAY_FILE = bgr.ray\n"
                        "COOLING_OUTPUT = cool\x01x.out\n"))
r = prog(a.rhf1d, d)
ck.check(r.returncode == 0, "quirks: rh-convert exits 0", f"(status {r.returncode})\n{r.stderr[-600:]}")
ck.check("LIMIT_MEMORY = TRUE is dropped" in r.stderr and "J in memory" in r.stderr,
         "quirks: LIMIT_MEMORY = TRUE gives a warning")
ck.check("# LIMIT_MEMORY = TRUE: dropped" in r.stdout, "quirks: LIMIT_MEMORY comment")
ck.check("# BACKGROUND_RAY_FILE = bgr.ray: not written (ray.background_file is for ray mode only)" in r.stdout
         and "[ray]" not in r.stdout, "quirks: BACKGROUND_RAY_FILE comment")
ck.check("# COOLING_OUTPUT = cool\\x01x.out: dropped" in r.stdout and "\x01" not in r.stdout,
         "quirks: a control character in a comment is escaped")
if tomllib is not None:
    try:
        tomllib.loads(r.stdout)
        ck.check(True, "quirks: the document is TOML")
    except tomllib.TOMLDecodeError as e:
        ck.check(False, "quirks: the document is TOML", str(e))

# a full disk: the document must not be truncated with status 0 (Linux)
if sys.platform.startswith("linux") and os.path.exists("/dev/full"):
    d = tomlcases.setup(work, "full_legacy", "1d", "legacy")
    with open("/dev/full", "wb") as full:
        r = subprocess.run([a.rhconvert, "--geometry=plane_1d"], cwd=d, stdout=full, stderr=subprocess.PIPE, text=True,
                           timeout=300)
    ck.check(r.returncode == EXIT_FATAL and "Cannot write the converted configuration" in r.stderr,
             "/dev/full: status 70 and a message", f"(status {r.returncode})\n{r.stderr[-400:]}")

# --- 5: what cannot be converted
def fails(label, program, d, args, code, *needles):
    r = prog(program, d, *args)
    ck.check(r.returncode == code, f"{label}: status {code}", f"(status {r.returncode})\n{r.stderr[-600:]}")
    ck.check(r.stdout == "", f"{label}: nothing on standard output", r.stdout[:200])
    for n in needles:
        ck.check(n in r.stderr, f"{label}: the message has {n!r}", "\n" + r.stderr[-800:])


d = tomlcases.setup(work, "err_toml", "1d", "toml")
fails("rh-convert of a .toml file", a.rhf1d, d, ("-i", "run.toml"), EXIT_FATAL,
      "rh-convert converts a keyword file", "run.toml")
d = tomlcases.setup(work, "err_old_j", "1d", "legacy", variant=dict(
    legacy=lambda t: t.replace("STARTING_J = NEW_J", "STARTING_J = OLD_J")))
fails("OLD_J, an active atom without populations file", a.rhf1d, d, (), EXIT_FATAL,
      "atoms.input", "CaII.atom", "no populations file", "OLD_J")
d = tomlcases.setup(work, "err_no_angles", "2d", "legacy", variant=dict(
    legacy=lambda t: t.replace("ANGLE_SET = SET_GL_3X2\n", "")))
fails("2-D with no ANGLE_SET", a.rhsc2d, d, (), EXIT_FATAL, "ANGLE_SET is not set")
d = tomlcases.setup(work, "err_reader", "1d", "legacy", variant=dict(
    legacy=lambda t: t.replace("I_SUM = -1", "I_SUM = -3")))
fails("a value the TOML reader rejects (I_SUM = -3)", a.rhf1d, d, (), EXIT_FATAL,
      "cannot be expressed as a TOML configuration", "solver.i_sum = -3")
d = tomlcases.setup(work, "err_initial", "1d", "legacy", variant=dict(atoms=[
    a_ if a_[0] != "CaII" else ("CaII", "ACTIVE", "SOMETHING") for a_ in tomlcases.ATOMS_1D]))
fails("an initial solution that is not named", a.rhf1d, d, (), EXIT_FATAL,
      "atoms.input", "CaII.atom", "names no initial solution")
d = tomlcases.setup(work, "err_zero_passive", "1d", "legacy", variant=dict(atoms=[
    a_ if a_[0] != "C" else ("C", "PASSIVE", "ZERO_RADIATION") for a_ in tomlcases.ATOMS_1D]))
fails("ZERO_RADIATION on a passive atom", a.rhf1d, d, (), EXIT_FATAL,
      "cannot be expressed", "zero_radiation")

ck.finish("convert", work)
