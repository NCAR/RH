#!/usr/bin/env python3
"""End-to-end test of the physics tables (Q-74 a): the program reads them
before the model is built (rhReadData), the core opens none of them.

usage: data_tables.py --rh PATH --build-dir DIR [--src DIR] [--work DIR] [-v]

Rule R: a table that cannot be opened is recorded as absent, and the run
fails where it first needs the table, with the message of the reader of old;
a run that never needs it works.

 1. The H-minus and Gaunt tables are read when the background is computed:
    missing, the run stops with the message of the old reader; with
    storage.background.reuse (the background of a run before is kept) they
    are not read, but the reuse is refused: the file of the run before
    records the files it was made from (Q-98).
 2. The Barklem tables are needed by a named Kurucz list: a missing one stops
    the run; with no list (and no BARKLEM line in the atoms) the run completes.
 3. The partition functions are needed by every run.
 4. A path made from [data] dir (the key is not given) says so when it is
    not there.
 5. The model files (Q-74 a2): the abundance file, the wavelength table, the
    opacity fudge file and the Kurucz line lists; a missing one stops the run
    where it is needed, with the old message; with the background reused the
    fudge file and the lists are not read, and the reuse is refused (Q-98: not
    the files of the run before); one that does not parse stops
    the run at read time, also when it would not be used.
 6. The same run with data.dir = the source's Atoms, ../../Atoms and a
    directory the tables were installed in (cmake --install to a scratch
    prefix, the six files there) gives byte-identical files; without data.dir
    the default of dir is the installed data directory of this build (the
    prefix of CMakeCache.txt, share/rh).

Python 3 standard library only. Exit status 0 = pass.
"""
import filecmp
import os
import re
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5cmp, tomlcases
from rhtest import cli
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN
from rhtest.workdir import WorkDir

argv = sys.argv[1:]
if "--build-dir" not in argv:
    sys.exit("data_tables.py: --build-dir is required")
i = argv.index("--build-dir")
BUILD = os.path.abspath(argv[i + 1])
del argv[i:i + 2]
a = parse(required=("rhf1d",), verbose=True, argv=argv)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

TABLES = ["pf_Kurucz.input", "Hminus_bf.ecsv", "gauntff.dat", "Barklem_spdata.dat",
          "Barklem_pddata.dat", "Barklem_dfdata.dat"]


def rep(old, new):
    def f(text):
        assert old in text, old
        return text.replace(old, new, 1)
    return f


QUICK = rep("n_max_iter = 3", "n_max_iter = 1")
KURUCZ = rep("[data]", '[background.kurucz]\nline_lists = ["../../Atoms/Kurucz/gf06302_1564.kur"]\n\n[data]')


def run(d, toml="run.toml", *extra):
    r = subprocess.run(cli.argv(a.rhf1d, "-i", toml, *extra), cwd=d, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True, timeout=600)
    return r.returncode, " ".join(r.stdout.split())


def data(name, edits, key_edits=()):
    return tomlcases.setup(work, name, "1d", "toml", [QUICK, *edits])


def stops(name, edits, text):
    d = data(name, edits)
    status, out = run(d)
    ck.check(status == EXIT_FATAL and text in out, f"{name}: stops ({text!r})",
             f"(status {status}) {out[-300:]}")
    return out


def completes(name, edits):
    d = data(name, edits)
    status, out = run(d)
    ck.check(status in RAN and "Unable to open" not in out and "TERMINATING" not in out,
             f"{name}: completes", f"(status {status}) {out[-300:]}")
    return d


# --- H-minus and Gaunt: needed when the background is computed
stops("hminus_missing", [rep('dir = "../../Atoms"', 'dir = "../../Atoms"\nhminus_bf = "missing_h.ecsv"')],
      "Unable to open H-minus bound-free table missing_h.ecsv")
stops("gaunt_missing", [rep('dir = "../../Atoms"', 'dir = "../../Atoms"\ngaunt_ff = "missing_g.dat"')],
      "Unable to open free-free Gaunt factor table missing_g.dat")

# the background of a run before is reused: the tables are not needed
d = completes("tables_unneeded", [])
with open(os.path.join(d, "run.toml")) as f:
    text = f.read()
text = text.replace('file = "background.dat"', 'file = "background.dat"\nreuse = true')
text = text.replace('dir = "../../Atoms"', 'dir = "../../Atoms"\nhminus_bf = "missing_h.ecsv"\ngaunt_ff = "missing_g.dat"')
with open(os.path.join(d, "run.toml"), "w") as f:
    f.write(text)
status, out = run(d)
# (Q-98: the headed background file records which files it was made from, so a table that is not there
# now cannot be checked against it: the reuse is refused, naming the files, and does not read the table)
ck.check(status == EXIT_FATAL and "Unable to open" not in out and "cannot read " in out and "which went into the key of the background file" in out,
         "reuse of the background: a missing H-minus and Gaunt table is not the table of the run before (refused)",
         f"(status {status}) {out[-300:]}")

# --- Barklem: needed by a named Kurucz list
stops("barklem_pd_missing_kurucz", [KURUCZ, rep('dir = "../../Atoms"', 'dir = "../../Atoms"\nbarklem_pd = "missing_pd.dat"')],
      "Unable to open input file missing_pd.dat")
completes("barklem_missing_unneeded",
          [rep('dir = "../../Atoms"', 'dir = "../../Atoms"\nbarklem_sp = "missing_sp.dat"\n'
               'barklem_pd = "missing_pd.dat"\nbarklem_df = "missing_df.dat"')])
# a Barklem table that does not parse is an error at read time, with or without a use
d = data("barklem_malformed", [rep('dir = "../../Atoms"', 'dir = "../../Atoms"\nbarklem_sp = "bad_sp.dat"')])
with open(os.path.join(d, "bad_sp.dat"), "w") as f:
    f.write("header 1\nheader 2\nheader 3\n1.0 2.0\n")
status, out = run(d)
ck.check(status == EXIT_FATAL and "Unable to read cross[0][2] from Barklem table bad_sp.dat" in out,
         "a malformed Barklem table stops at read time", f"(status {status}) {out[-300:]}")
ck.check("Read " not in out and not os.path.exists(os.path.join(d, "result.h5")),
         "the malformed table stops the run before the model is built")

# --- the partition functions are needed by every run
stops("pf_missing", [rep('dir = "../../Atoms"', 'dir = "../../Atoms"\nkurucz_pf = "missing_pf.input"')],
      "Unable to open input file missing_pf.input for partition function data")

# --- a path made from dir says so
out = stops("dir_missing", [rep('dir = "../../Atoms"', 'dir = "no_such_dir"')],
            "Unable to open input file no_such_dir/pf_Kurucz.input for partition function data")
ck.check("set dir to the directory with the tables" in out, "dir_missing: the message says to set [data] dir")

# --- the same run from three data directories: byte-identical
prefix = os.path.join(work.join("install"))
subprocess.run(["cmake", "--install", BUILD, "--prefix", prefix], check=True, stdout=subprocess.DEVNULL)
share = os.path.join(prefix, "share", "rh")
ck.check(all(os.path.isfile(os.path.join(share, t)) for t in TABLES),
         "the install has the six table files", f"({sorted(os.listdir(share)) if os.path.isdir(share) else share})")
runs = {}
for name, dirv in (("dir_atoms", os.path.join(a.src, "Atoms")), ("dir_relative", "../../Atoms"),
                   ("dir_installed", share)):
    d = data(name, [rep('dir = "../../Atoms"', 'dir = "%s"' % dirv)])
    status, out = run(d)
    ck.check(status in RAN, f"{name}: runs", f"(status {status}) {out[-300:]}")
    runs[name] = d
names = ["result.h5", "state.h5", "background.dat"]
for name in ("dir_atoms", "dir_installed"):
    for f in names:
        ck.check(h5cmp.same(os.path.join(runs["dir_relative"], f), os.path.join(runs[name], f)) if f.endswith(".h5") else
                 filecmp.cmp(os.path.join(runs["dir_relative"], f), os.path.join(runs[name], f), shallow=False),
                 f"{name}: {f} identical to dir = ../../Atoms")

# --- the default of data.dir: the installed data directory of this build
cache = open(os.path.join(BUILD, "CMakeCache.txt")).read()
pre = re.search(r"^CMAKE_INSTALL_PREFIX:\w+=(.*)$", cache, re.M).group(1)
dd = re.search(r"^CMAKE_INSTALL_DATADIR:\w+=(.*)$", cache, re.M)
want = os.path.join(pre, (dd.group(1) if dd else "") or "share", "rh")
d = data("dir_default", [rep('dir = "../../Atoms"\n', '')])
r = subprocess.run(cli.argv(a.rhf1d, "-i", "run.toml", "--show-config"), cwd=d, stdout=subprocess.PIPE,
                   stderr=subprocess.PIPE, text=True, timeout=120)
ck.check(f'# dir = "{want}"  # default' in r.stdout and f'# kurucz_pf = "{want}/pf_Kurucz.input"  # derived' in r.stdout,
         "--show-config without data.dir: dir is the installed data directory", f"(want {want}) {r.stdout[-900:]}")

# --- the model files (Q-74 a2): the abundance file, the wavelength table,
# the opacity fudge file and the Kurucz line lists are read by the program too
ABUND = 'file = "../../Atoms/abundance.input"'
BG = "[background.scattering]"


def with_text(d, edits):
    with open(os.path.join(d, "run.toml")) as f:
        text = f.read()
    for e in edits:
        text = e(text)
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text)


REUSE = rep('file = "background.dat"', 'file = "background.dat"\nreuse = true')
FUDGE_MISSING = rep(BG, '[background]\nopacity_fudge_file = "missing_fudge.input"\n\n' + BG)
FUDGE_BAD = rep(BG, '[background]\nopacity_fudge_file = "bad_fudge.input"\n\n' + BG)

stops("abundance_missing", [rep(ABUND, 'file = "missing_ab.input"')],
      "Unable to open input file missing_ab.input")
stops("wavetable_missing", [rep("[wavelengths]", '[wavelengths]\ntable_file = "missing.wave"')],
      "Unable to open input file missing.wave")
stops("fudge_missing", [FUDGE_MISSING], "Unable to open input file missing_fudge.input")
stops("kurucz_list_missing",
      [rep("[data]", '[background.kurucz]\nline_lists = ["missing.kur"]\n\n[data]')],
      "Unable to open input file missing.kur")

# a file that opens and does not parse stops at read time, before the model is built
d = data("abundance_malformed", [rep(ABUND, 'file = "bad_ab.input"')])
with open(os.path.join(d, "bad_ab.input"), "w") as f:
    f.write("H 12.00\nHE\n")
status, out = run(d)
ck.check(status == EXIT_FATAL and "Unable to read input file bad_ab.input" in out and "Read " not in out,
         "abundance file with a one-item line: stops at read time", f"(status {status}) {out[-300:]}")
d = data("wavetable_negative", [rep("[wavelengths]", '[wavelengths]\ntable_file = "neg.wave"')])
with open(os.path.join(d, "neg.wave"), "wb") as f:
    f.write(b"\xff\xff\xff\xff")
status, out = run(d)
ck.check(status == EXIT_FATAL and "negative number of wavelengths (-1)" in out and "Read " not in out,
         "wavelength table with a negative count: stops at read time", f"(status {status}) {out[-300:]}")
d = data("kurucz_record_short", [rep("[data]", '[background.kurucz]\nline_lists = ["bad.kur"]\n\n[data]')])
with open(os.path.join(d, "bad.kur"), "w") as f:
    f.write("not a Kurucz record\n")
status, out = run(d)
ck.check(status == EXIT_FATAL and "Unable to read input file" in out and "At checkpoint 1" in out
         and "Read " not in out, "Kurucz record that is too short: stops at read time",
         f"(status {status}) {out[-300:]}")

# the background of a run before is reused: the fudge file and the line lists are not needed
d = completes("modelfiles_first", [])
with_text(d, [REUSE, FUDGE_MISSING,
              rep("[data]", '[background.kurucz]\nline_lists = ["missing.kur"]\n\n[data]')])
status, out = run(d)
ck.check(status == EXIT_FATAL and "Unable to open" not in out and "Fudging" not in out
         and "cannot read " in out and "which went into the key of the background file" in out,
         "reuse of the background: a missing fudge file and Kurucz list are not those of the run before (refused)",
         f"(status {status}) {out[-300:]}")
# ... but a fudge file that does not parse is an error at read time even then (F10)
with open(os.path.join(d, "bad_fudge.input"), "w") as f:
    f.write("1\n500.0 0.0 0.0 0.0\n")
with_text(d, [rep("missing_fudge.input", "bad_fudge.input")])
status, out = run(d)
ck.check(status == EXIT_FATAL and "the number of wavelengths, at least 2" in out,
         "reuse of the background: a malformed fudge file still stops at read time",
         f"(status {status}) {out[-300:]}")

ck.finish("data_tables", work)
