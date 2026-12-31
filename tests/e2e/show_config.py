#!/usr/bin/env python3
"""End-to-end test of --show-config (Q-72 b2).

usage: show_config.py --rh PATH [--src DIR] [--work DIR] [-v]

For the twins of tests/rhtest/tomlcases.py (1-D and 2-D); the keyword twin is converted by rh-convert (Q-122: rh
does not read keyword files), "converted" below:
 1. --show-config of the converted TOML and of the hand-written TOML print the same
    configuration (the lines without their marker: the converter writes a value equal to its
    default as a set line, the hand-written file has it as default), exit with status 0 and write no file.
 2. The output of the TOML run has the lines "key = value" (set), and the
    comments "# key = value  # default" and "# key = value  # derived".
 3. With the leading "# " of the comment lines removed it is a TOML
    document (tomllib, where the interpreter has it, Python 3.11 or later).
 4. Only the lines of set keys, with the [species] table, make a document
    that prints the same configuration again.
 5. formal_solution.source by geometry (N-94): with the key (S_INTERPOLATION) left out, both twins show
    "bezier2_path" marked derived in 2-D and "bezier3" marked default in 1-D; the twins as they are
    (S_INTERPOLATION = S_BEZIER3, source = "bezier3") show "bezier3" as set.
 (The check that --show-config together with --show-keywords prints the configuration, and the keyword table alone, moved with
 --show-keywords to rh-convert, Q-120: tests/e2e/convert_program.py. Dropped in Q-122, with the keyword reader of
 rh: that --show-config of a keyword file marks the store keys "derived", and that it shows no HDF5 file keys.)

Python 3 standard library only. Exit status 0 = pass.
"""
import difflib
import os
import re
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest import cli
from rhtest.cli import parse
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
PROGRAM = {"1d": a.rhf1d, "2d": a.rhsc2d}
MARK = re.compile(r"\s+# (default|derived)$")


def setup(name, case, front, variant=None):
    """The run directory of the converted keyword twin or of the hand-written TOML"""
    if front == "converted":
        return tomlcases.setup_converted(work, name, case, PROGRAM[case], variant=variant)
    return tomlcases.setup(work, name, case, "toml", variant=variant, like_converted=True)


def show(program, d, name, *extra):
    r = subprocess.run(cli.argv(program, "-i", name, "--show-config", *extra), cwd=d,
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=120)
    return r


H5KEY = re.compile(r"^(# )?(result|state|diagnostics|rays)_file = ")


def values(text):
    """The lines of a configuration without the marker, comments as keys; without the HDF5 files
    of [output] (Q-99), which a keyword file run has not."""
    return [MARK.sub("", l).lstrip("# ").rstrip() if l.startswith("#") else l.rstrip()
            for l in text.splitlines() if not H5KEY.match(l)]


try:
    import tomllib
except ImportError:
    tomllib = None

for case in ("1d", "2d"):
    out = {}
    for front in ("converted", "toml"):
        d = setup(f"{case}_{front}", case, front)
        before = set(os.listdir(d))
        r = show(PROGRAM[case], d, "run.toml")
        ck.check(r.returncode == 0, f"{case}: {front} --show-config exits 0",
                 f"(status {r.returncode})\n{r.stderr[-800:]}")
        ck.check(set(os.listdir(d)) == before, f"{case}: {front} --show-config writes no file")
        out[front] = r.stdout
        out[front + "_dir"] = d
    if case == "1d":
        out_store = out    # (a 2-D twin has the memory stores, Q-160)
    ck.check(values(out["converted"]) == values(out["toml"]), f"{case}: the converted and the hand-written twins show "
             "the same configuration",
             "\n" + "\n".join(l for l in difflib.unified_diff(values(out["converted"]), values(out["toml"]), lineterm="", n=0)))
    text = out["toml"]
    lines = text.splitlines()
    ck.check(any(re.match(r"^[a-z_0-9]+ = ", l) for l in lines), f"{case}: set keys are lines")
    ck.check(any(l.endswith("  # default") for l in lines), f"{case}: defaults are marked")
    ck.check(any(l.endswith("  # derived") for l in lines), f"{case}: derived values are marked")
    ck.check("threads = 1" in lines and (case != "1d" or 'file = "background.dat"' in lines),
             f"{case}: the values of the file are there")
    ck.check(text.index("[species]") > text.index("[output]"), f"{case}: [species] is last")

    if tomllib is not None:
        plain = "\n".join(re.sub(r"^# ", "", l) for l in lines)
        try:
            doc = tomllib.loads(plain)
            ck.check("species" in doc and len(doc["species"]["atoms"]) == 12,
                     f"{case}: the de-commented output is TOML with the species")
        except tomllib.TOMLDecodeError as e:
            ck.check(False, f"{case}: the de-commented output is TOML", str(e))
        try:
            tomllib.loads(text)
            ck.check(True, f"{case}: the output itself is TOML")
        except tomllib.TOMLDecodeError as e:
            ck.check(False, f"{case}: the output itself is TOML", str(e))
    else:
        print(f"{case}: tomllib not available, the TOML parse is skipped")

    # 4: the set keys alone give the same configuration
    d = out["toml_dir"]
    set_only = "\n".join(l for l in lines if not l.startswith("#"))
    with open(os.path.join(d, "again.toml"), "w") as f:
        f.write(set_only + "\n")
    r = show(PROGRAM[case], d, "again.toml")
    ck.check(r.returncode == 0 and values(r.stdout) == values(text),
             f"{case}: the set lines print the same configuration again",
             f"(status {r.returncode}) {r.stderr[-600:]}")

# 5: the default of formal_solution.source by geometry (N-94)
NO_SOURCE = dict(legacy=lambda t: t.replace("S_INTERPOLATION = S_BEZIER3\n", "", 1),
                 toml=lambda t: t.replace('source = "bezier3"\n', "", 1))
for case, want in (("1d", '# source = "bezier3"  # default'), ("2d", '# source = "bezier2_path"  # derived')):
    for front in ("converted", "toml"):
        d = setup(f"{case}_{front}_nosource", case, front, variant=NO_SOURCE)
        with open(os.path.join(d, "run.toml")) as f:
            ck.check("\nsource = " not in f.read(), f"source: {case} {front} has no formal_solution.source")
        r = show(PROGRAM[case], d, "run.toml")
        ck.check(r.returncode == 0 and want in r.stdout.splitlines(), f"source: {case} {front} without the key shows {want}",
                 f"(status {r.returncode}) {r.stderr[-600:]}\n" + "\n".join(l for l in r.stdout.splitlines() if "source" in l))
    d = setup(f"{case}_toml_source", case, "toml")
    r = show(PROGRAM[case], d, "run.toml")
    ck.check(r.returncode == 0 and 'source = "bezier3"' in r.stdout.splitlines(), f"source: {case} with source = \"bezier3\" "
             "shows it set", f"(status {r.returncode}) {r.stderr[-600:]}")

# The store of the background (Q-75): a TOML file with store = "file" shows it set (the converter
# writes it, the keyword file has the file store only); a TOML file without it the default, memory,
# without the keys of the file store
ck.check('store = "file"' in values(out_store["toml"]) and 'store = "file"' in values(out_store["converted"]),
         "store: set in the hand-written twin and in the converted one")
d = tomlcases.setup(work, "memory_toml", "1d", "toml", variant=dict(
    toml=lambda t: t.replace('[storage.background]\nstore = "file"\nfile = "background.dat"\n', "", 1)))
r = show(PROGRAM["1d"], d, "run.toml")
ck.check(r.returncode == 0, "store: memory --show-config exits 0", f"(status {r.returncode})\n{r.stderr[-600:]}")
mem = r.stdout.splitlines()
ck.check('# store = "memory"  # default' in mem, "store: the default is memory")
i = mem.index("[storage.background]")
section = mem[i + 1:]
section = section[:section.index("")] if "" in section else section
ck.check(not any(l.lstrip("# ").startswith(("file", "reuse")) for l in section),
         "store: no file and no reuse with the memory store")
if tomllib is not None:
    tomllib.loads("\n".join(re.sub(r"^# ", "", l) for l in mem))
    ck.check(True, "store: the memory output de-commented is TOML")

# The store of the PRD weights (Q-76 b): set in the hand-written twin and the converted one, the
# default (memory) in a TOML file without it
sec = lambda lines: lines[lines.index("[storage.prd_weights]") + 1:][:1]
ck.check(sec(values(out_store["toml"])) == ['store = "file"'] and
         sec(values(out_store["converted"])) == ['store = "file"'],
         "prd_weights.store: set in the hand-written twin and in the converted one")
d = tomlcases.setup(work, "memory_prd_toml", "1d", "toml", variant=dict(
    toml=lambda t: t.replace('[storage.prd_weights]\nstore = "file"\n', "", 1)))
r = show(PROGRAM["1d"], d, "run.toml")
ck.check(r.returncode == 0 and sec(r.stdout.splitlines()) == ['# store = "memory"  # default'],
         "prd_weights.store: the default is memory", f"(status {r.returncode})\n{r.stderr[-600:]}")

# The store of Imu (Q-76 c): the same three cases
sec = lambda lines: lines[lines.index("[storage.imu]") + 1:][:1]
ck.check(sec(values(out_store["toml"])) == ['store = "file"'] and
         sec(values(out_store["converted"])) == ['store = "file"'],
         "imu.store: set in the hand-written twin and in the converted one")
d = tomlcases.setup(work, "memory_imu_toml", "1d", "toml", variant=dict(
    toml=lambda t: t.replace('[storage.imu]\nstore = "file"\n', "", 1)))
r = show(PROGRAM["1d"], d, "run.toml")
ck.check(r.returncode == 0 and sec(r.stdout.splitlines()) == ['# store = "memory"  # default'],
         "imu.store: the default is memory", f"(status {r.returncode})\n{r.stderr[-600:]}")

# a long list of Kurucz line lists (40 names of 45 characters): the lists are
# printed from the options, whatever their number and length
NAMES = ["../../Atoms/Kurucz/line_list_number_%03d.kur" % i for i in range(40)]
ck.check(all(len(n) >= 43 for n in NAMES), "the names are about 45 characters")
variant = {"legacy": lambda t: t.replace("KURUCZ_DATA = none", "KURUCZ_DATA = kurucz.input"),
           "toml": lambda t: t.replace("[data]", "[background.kurucz]\nline_lists = [%s]\n\n[data]"
                                       % ", ".join('"%s"' % n for n in NAMES), 1)}
out = {}
for front in ("converted", "toml"):
    d = setup(f"long_{front}", "1d", front, variant=dict(
        variant, files={"kurucz.input": "\n".join(NAMES) + "\n"} if front == "converted" else {}))
    r = show(PROGRAM["1d"], d, "run.toml")
    ck.check(r.returncode == 0, f"long line_lists: {front} --show-config exits 0",
             f"(status {r.returncode})\n{r.stderr[-600:]}")
    out[front] = r.stdout
    out[front + "_dir"] = d
ck.check(all(('  "%s",' % n) in out["toml"].splitlines() for n in NAMES),
         "long line_lists: all 40 names are printed, one to a line")
ck.check(values(out["converted"]) == values(out["toml"]), "long line_lists: the converted and the hand-written twins agree")
if tomllib is not None:
    doc = tomllib.loads(out["toml"])
    ck.check(doc["background"]["kurucz"]["line_lists"] == NAMES, "long line_lists: parsed back")
set_only = "\n".join(l for l in out["toml"].splitlines() if not l.startswith("#"))
with open(os.path.join(out["toml_dir"], "again.toml"), "w") as f:
    f.write(set_only + "\n")
r = show(PROGRAM["1d"], out["toml_dir"], "again.toml")
ck.check(r.returncode == 0 and values(r.stdout) == values(out["toml"]),
         "long line_lists: the set lines print the same configuration again")

# Q-99: the HDF5 files of [output]: the defaults, "none", and a name; not shown for a keyword file
d = tomlcases.setup(work, "h5_toml", "1d", "toml", variant=dict(
    toml=lambda t: t.replace("[output]\n", '[output]\nresult_file = "none"\nstate_file = "my_state.h5"\n', 1)))
r = show(PROGRAM["1d"], d, "run.toml")
lines = r.stdout.splitlines()
ck.check(r.returncode == 0 and 'result_file = "none"' in lines and 'state_file = "my_state.h5"' in lines and
         '# diagnostics_file = "diagnostics.h5"  # default' in lines and '# rays_file = "rays.h5"  # default' in lines,
         "h5 files: set, \"none\" and default are shown", f"(status {r.returncode})\n{r.stderr[-400:]}\n{r.stdout[-900:]}")
ck.check('j = true' in lines and 'opacity = true' in lines and '# jgas = false  # default' in lines and
         not any(l.lstrip("# ").startswith(("brs = ", "j_file = ", "opacity_file = ")) for l in lines),
         "output switches: j and opacity set, jgas default", "\n".join(l for l in lines if l.startswith(("j", "#j", "opac", "# opac"))))

ck.finish("show_config", work)
