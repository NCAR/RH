#!/usr/bin/env python3
"""End-to-end test of the run statistics of the program (Q-79 a, B-119).

usage: run_stats.py --rh PATH [--src DIR] [--work DIR] [-v]

The core keeps the stage times in memory and touches no file (the file
time.out is gone); the program writes stats.toml when a run ends:

 - a TOML run writes stats.toml when [output] stats = true (default false), in
   [output] dir; so does a keyword file converted by rh-convert (the converter sets
   stats = true; the working directory is the output directory); neither writes
   time.out;
 - the file parses (tomllib) and has [total] (wall, cpu, user, system,
   threads), [work] (the counters of the summary) and at least one [[stage]]
   with a label, a level and the wall and CPU time;
 - the log has the Time line after the work lines;
 - PRINT_CPU of a keyword file is dropped by rh-convert with a comment in run.toml
   (the statistics go to stats.toml), no warning; absent says nothing;
 - B-119: a working directory that cannot be written to stops the run at
   the start with status 70 and the text output directory "." is not
   writable, for a TOML run and the TOML converted from a keyword file, and writes no file (it was a
   segmentation fault: time.out was opened without a test). Skipped as root,
   which can write anywhere.

Python 3 standard library only (tomllib: Python 3.11). Exit status 0 = pass.
"""
import os
import re
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest import run
from rhtest.cli import parse
from rhtest.workdir import WorkDir

try:
    import tomllib
except ImportError:
    tomllib = None

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

TIME_LINE = re.compile(r"^    Time: wall \d+\.\d{3} s, CPU \d+\.\d{3} s \(user \d+\.\d%, system \d+\.\d%\)$", re.M)


def rep(old, new):
    def f(text):
        assert text.count(old) == 1, old
        return text.replace(old, new, 1)
    return f


def toml_run(name, edits=(), mkdir=()):
    d = tomlcases.setup(work, name, "1d_nofield", "toml", edits=list(edits))
    for sub in mkdir:
        os.makedirs(os.path.join(d, sub))
    return d, run.execute(a.rhf1d, d, ["-i", "run.toml"])


def legacy_run(name, variant=None):
    d = tomlcases.setup(work, name, "1d_nofield", "legacy", variant=variant)
    return d, run.execute(a.rhf1d, d, [])


def listing(d):
    return {f for f in os.listdir(d) if os.path.isfile(os.path.join(d, f))}


def convert_log(d):
    """The warnings of rh-convert for the keyword file of d, in one line"""
    with open(os.path.join(d, "convert.log")) as f:
        return " ".join(f.read().split())


def check_stats(name, path, threads):
    """stats.toml at path: parses, has the tables and keys of the format."""
    if tomllib is None:
        print(f"  ({name}: no tomllib in this interpreter: the contents are not checked)")
        return
    with open(path, "rb") as f:
        doc = tomllib.load(f)
    total = doc.get("total", {})
    ck.check(all(isinstance(total.get(k), float) and total[k] >= 0.0 for k in ("wall", "cpu", "user", "system"))
             and total.get("threads") == threads,
             f"{name}: [total] has wall, cpu, user, system (seconds) and threads = {threads}", f"{total}")
    w = doc.get("work", {})
    ck.check(all(k in w for k in ("sweeps", "lambda", "calls", "seconds", "Nrates", "Nrates_lu", "bg_lambda"))
             and len(w.get("sweeps", [])) == 3 and all(len(r) == 3 for r in w.get("sweeps", []))
             and len(w.get("calls", [])) == 3 and len(w.get("seconds", [])) == 3,
             f"{name}: [work] has the counters, sweeps as [phase][kind]", f"{w}")
    ck.check(w.get("calls", [0])[0] >= 1, f"{name}: [work] counts the Background call", f"{w}")
    stages = doc.get("stage", [])
    ck.check(len(stages) >= 1 and all(isinstance(s.get("label"), str) and isinstance(s.get("level"), int)
                                      and 0 <= s["level"] <= 4 and s.get("count", 0) >= 1 and s.get("wall", -1) >= 0
                                      and s.get("cpu", -1) >= 0 for s in stages),
             f"{name}: [[stage]] entries have label, level, count, wall and cpu", f"{stages[:3]}")
    pairs = [(s["level"], s["label"]) for s in stages]
    ck.check(len(pairs) == len(set(pairs)),
             f"{name}: one [[stage]] entry per (level, label)", f"{[p for p in pairs if pairs.count(p) > 1][:3]}")
    ck.check(not any(re.search(r"Iteration\s+\d", s["label"]) for s in stages),
             f"{name}: no iteration number in a label", f"{[s['label'] for s in stages][:12]}")
    labels = [s["label"] for s in stages]
    ck.check("Read Atmosphere" in labels and "Total initialize" in labels and "Write output" in labels,
             f"{name}: the main stages are there, in call order",
             f"{labels[:12]}")
    ck.check(labels.index("Total initialize") < labels.index("Write output"), f"{name}: in call order")
    ck.check(all(s["wall"] <= total["wall"] + 0.5 * s["count"] for s in stages),
             f"{name}: no stage is longer than the run",
             f"{[s for s in stages if s['wall'] > total['wall'] + 0.5 * s['count']][:3]}")


# --- a TOML run: no stats.toml unless asked for, never time.out
d, r = toml_run("s_default", [rep("stats = true\n", "")])
ck.check(r.ran, "TOML run ran", f"(status {r.returncode})\n{r.stdout[-600:]}")
ck.check("stats.toml" not in listing(d) and "time.out" not in listing(d),
         "TOML run: no stats.toml by default, no time.out", f"{sorted(listing(d))}")
ck.check(TIME_LINE.search(r.stdout) is not None, "TOML run: the log has the Time line", r.stdout[-500:])
i, j = r.stdout.find(" -- Work (wavelength solves"), r.stdout.find("    Time: wall")
ck.check(0 <= i < j, "the Time line follows the work lines")

d, r = toml_run("s_on")
ck.check(r.ran and "stats.toml" in listing(d) and "time.out" not in listing(d), "TOML run, output.stats = true: stats.toml",
         f"(status {r.returncode}) {sorted(listing(d))}")
if "stats.toml" in listing(d):
    check_stats("toml", os.path.join(d, "stats.toml"), 1)

d, r = toml_run("s_dir", [rep("[output]\n", '[output]\ndir = "out"\n')], mkdir=["out"])
ck.check(r.ran and "stats.toml" in listing(os.path.join(d, "out")) and "stats.toml" not in listing(d),
         "TOML run with dir = out: stats.toml is in out/, not in the working directory",
         f"(status {r.returncode}) {sorted(listing(d))}")

d, r = toml_run("s_off", [rep("stats = true\n", "stats = false\n")])
ck.check(r.ran and "stats.toml" not in listing(d), "TOML run, output.stats = false: no stats.toml")

# --- a keyword file, converted by rh-convert: stats on
d, r = legacy_run("s_legacy")
ck.check(r.ran and "stats.toml" in listing(d) and "time.out" not in listing(d),
         "converted keyword file run: stats.toml in the working directory, no time.out", f"(status {r.returncode}) {sorted(listing(d))}")
ck.check("PRINT_CPU" not in convert_log(d) and "PRINT_CPU" not in r.stdout, "PRINT_CPU = FALSE: no warning", r.stdout[-400:])
if "stats.toml" in listing(d):
    check_stats("legacy", os.path.join(d, "stats.toml"), 1)

# --- the record is per label: the number of entries does not grow with the iterations
if tomllib is not None:
    sizes = {}
    for n in (2, 5):
        d, r = legacy_run(f"s_iter{n}", dict(legacy=lambda t, n=n: t.replace("N_MAX_ITER = 3", f"N_MAX_ITER = {n}")
                                             .replace("ITER_LIMIT = 1.0E-2", "ITER_LIMIT = 1.0E-30")))
        if r.ran and "stats.toml" in listing(d):
            with open(os.path.join(d, "stats.toml"), "rb") as f:
                st = tomllib.load(f).get("stage", [])
            it = [e for e in st if e["label"] == "Total Iteration"]
            sizes[n] = (len(st), it[0]["count"] if it else None)
    ck.check(set(sizes) == {2, 5} and sizes[2][0] == sizes[5][0] and sizes[2][1] == 2 and sizes[5][1] == 5,
             "2 and 5 iterations: the same number of [[stage]] entries, 'Total Iteration' counts 2 and 5",
             f"{sizes}")

d, r = legacy_run("s_print_cpu", dict(legacy=lambda t: t.replace("PRINT_CPU = FALSE", "PRINT_CPU = TRUE")))
with open(os.path.join(d, "run.toml")) as f:
    toml = f.read()
ck.check(r.ran and toml.count("# PRINT_CPU = TRUE: dropped (run statistics go to stats.toml)") == 1
         and "PRINT_CPU" not in convert_log(d) and "PRINT_CPU" not in r.stdout,
         "PRINT_CPU = TRUE: rh-convert drops it with a comment in run.toml (stats.toml), no warning anywhere",
         f"(status {r.returncode})")
ck.check("time.out" not in listing(d) and "stats.toml" in listing(d), "PRINT_CPU = TRUE: still no time.out")
d, r = legacy_run("s_no_print_cpu", dict(legacy=lambda t: t.replace("PRINT_CPU = FALSE\n", "")))
with open(os.path.join(d, "run.toml")) as f:
    toml = f.read()
ck.check(r.ran and "PRINT_CPU" not in toml and "PRINT_CPU" not in convert_log(d) and "PRINT_CPU" not in r.stdout,
         "no PRINT_CPU keyword: no mention in run.toml, convert.log or the log", r.stdout[-400:])

# --- B-119: the working directory cannot be written to
for front in ("legacy", "toml"):     # legacy: the TOML that rh-convert makes of the keyword file
    d = tomlcases.setup(work, f"b119_{front}", "1d_nofield", front)
    if front == "legacy":
        run.convert_keywords(a.rhf1d, d)     # writes run.toml and convert.log: before the directory is made read-only
    before = listing(d)
    os.chmod(d, 0o555)
    try:
        if os.access(d, os.W_OK):
            print(f"  (a read-only directory stays writable for this user (root?): the B-119 case {front} is skipped)")
            continue
        r = run.execute(a.rhf1d, d, ["-i", "run.toml"], log=None)
        flat = " ".join(r.stdout.split())
        ck.check(r.returncode == 70 and 'output directory "." is not writable' in flat and "TERMINATING_ERROR" in flat,
                 f"B-119 {front}: a read-only working directory stops the run at the start (status 70, with the text)",
                 f"(status {r.returncode})\n{r.stdout[-400:]}")
        ck.check(listing(d) == before, f"B-119 {front}: no file written", f"{sorted(listing(d) ^ before)}")
    finally:
        os.chmod(d, 0o755)

ck.finish("run_stats", work)
