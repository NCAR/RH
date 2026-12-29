#!/usr/bin/env python3
"""Compare what two builds of RH make of the same configurations (F-24, Q-161).

usage: compare_options.py --base BUILD --cand BUILD --out DIR [--src SRC] [--intended FILE]
                          [--only SUBSTR] [--jobs N] [--list]

  --base, --cand  a CMake build directory (or any directory) with `rh` and `rh-convert`.
                  The candidate is the build under test, the base the build of the commit it is
                  compared with (for a stacked layer: the layer below).
  --out DIR       scratch: the corpus (DIR/corpus/runs/<name>: a copy of the example directory of
                  each case, with ../../Atoms, Atmos and Molecules linked to SRC) and the
                  results (DIR/base/<name>.*, DIR/cand/<name>.*, DIR/summary.txt). Not removed.
  --src SRC       the source tree of the candidate (examples/, Atoms/, tests/rhtest); default: the
                  tree this script is in.
  --intended FILE the differences that are intended (see below); default:
                  tests/compare_options_intended.txt next to this script (empty: every
                  difference fails). A rule that matches nothing is reported (stale).
  --only SUBSTR   only the corpus items whose name contains SUBSTR; --list: print the corpus.
  --jobs N        parallel runs (default 8).

The corpus (one item = one directory and one configuration):
  case_<geom>_<name>     the regression cases of tests/run_tests.py (Suite.cases(): the example
                         keyword file with the case's keyword edits), as keyword.input, converted
                         by each build's own rh-convert;
  example_<geom>         examples/<dir>/keyword.input, converted, and example_<geom>_toml: the
                         shipped run.toml, read as it is;
  toml_<case>[_<variant>] the hand-written TOML twins of tests/rhtest/tomlcases.py that the e2e tests
                         edit (1d, 1d_nofield, 2d, 3d, 3d_run, and 1d with two Kurucz line lists,
                         1d restarting from state.h5), read as they are, and
  kw_<case>[_<variant>]  their keyword twins, converted.
Left out: the other cases of run_tests.py (restart, ray, non-ICE, tail, memory: they set up their
own files at run time), the TOML edits that individual e2e tests make (tests/e2e/*.py build
them inline), the error cases (they do not read), columns geometry, ray mode.

For each item and each build: the keyword files are converted (<name>.toml, stdout of
rh-convert -o, its warnings in <name>.convert.err), then `rh --geometry=G -i FILE.toml` is run with
--show-config (<name>.show) and with --dump-options (<name>.dump; a build without the option
gives a usage error: it is then not compared, and the candidate's dump is checked against itself,
a second run, for determinism). The runs are in the item's directory, so that relative paths
come out the same for both builds. Compared, byte for byte: the converted TOML ("convert"), the
output and the exit status of --show-config ("show", "show-status"), its standard error
("show-err") and the dump ("dump", "dump-status"); and "dump-twice": the candidate's dump
against its second run.

Intended differences, FILE: one rule per line, 4 fields separated by TAB
    KIND  ITEM-GLOB  REGEX  REASON
KIND one of convert, show, show-err, dump, show-status, dump-status or * ; ITEM-GLOB (fnmatch) of the
item name; REGEX (re.search) must match the text of a differing line (without the +/- of the
diff); REASON is required. Lines that start with # and empty lines are ignored. Every
differing line (a "-" line of the base, a "+" line of the candidate) must be matched by a rule.

Output: summary.txt (and standard output): per kind the counts of items equal, different and
not compared, the differing lines that no rule covers (first 20 of each item), rule use counts.
Exit status 0: no unlisted difference, no item that failed to run on one side only, and no
non-determinism; 1 otherwise; 2: usage or setup error.
"""
import argparse
import concurrent.futures
import difflib
import fnmatch
import os
import re
import shutil
import subprocess
import sys
import time
from types import SimpleNamespace

HERE = os.path.dirname(os.path.abspath(__file__))
TIMEOUT = 300


def die(msg):
    print("compare_options.py: " + msg, file=sys.stderr)
    sys.exit(2)


# ---------------------------------------------------------------- the corpus

def corpus(src, out):
    """[Item]: name, dir, geometry ("plane_1d", ...), kind "keyword" (converted by each build) or
    "toml" (read as it is: file)."""
    sys.path.insert(0, os.path.join(src, "tests"))
    import run_tests                                  # noqa: E402  (the cases of the regression suite)
    from rhtest import cli, keywords, run, tomlcases, workdir   # noqa: E402

    work = workdir.WorkDir(src, os.path.join(out, "corpus"), announce=False)
    items = []

    def item(name, d, geometry, kind, file):
        items.append(SimpleNamespace(name=name, dir=d, geometry=geometry, kind=kind, file=file))

    # --- the cases of run_tests.py: the template of the geometry, the keyword edits, as Suite.prepare
    suite = SimpleNamespace(work=work.path)
    geomdir = run_tests.GEOMDIR
    for geom, name, mods in run_tests.Suite.cases(suite):
        d = run.fresh_dir(work, "case_%s_%s" % (geom, name))
        t = run.template(src, geomdir[geom])
        for f in sorted(os.listdir(t)):
            if not f.startswith(".") and os.path.isfile(os.path.join(t, f)):
                shutil.copy(os.path.join(t, f), d)
        pairs = [("N_THREADS", "1"), ("N_MAX_ITER", "4")]
        for m in mods:
            if m == "@H6_ACTIVE":
                run_tests.Suite.h6_active(os.path.join(d, "atoms.input"))
            elif m == "@CAII_XRD":
                run_tests.Suite.caii_xrd(os.path.join(d, "atoms.input"))
            elif m == "@KURUCZ_CAII_K":
                run_tests.Suite.kurucz_caii_k(d)
            elif "=" in m[1:]:
                pairs.append(tuple(m.split("=", 1)))
        keywords.edit_file(os.path.join(d, "keyword.input"), pairs)
        item("case_%s_%s" % (geom, name), d, cli.GEOMETRY[geom], "keyword", "keyword.input")

    # --- the shipped examples: the keyword file converted and the run.toml as it is
    for geom in ("1d", "2d", "3d"):
        t = run.template(src, geomdir[geom])
        for kind, suffix in (("keyword", ""), ("toml", "_toml")):
            d = run.fresh_dir(work, "example_%s%s" % (geom, suffix))
            for f in sorted(os.listdir(t)):
                if not f.startswith(".") and os.path.isfile(os.path.join(t, f)):
                    shutil.copy(os.path.join(t, f), d)
            item("example_%s%s" % (geom, suffix), d, cli.GEOMETRY[geom], kind,
                 "keyword.input" if kind == "keyword" else "run.toml")

    # --- the twins of tomlcases.py that the e2e tests use
    variants = [(c, None, "") for c in tomlcases.CASES] + [("1d", "kurucz", "_kurucz"), ("1d", "restart", "_restart")]
    for case, variant, suffix in variants:
        v = None if variant is None else getattr(tomlcases, variant)
        for front, prefix in (("toml", "toml_"), ("legacy", "kw_")):
            name = prefix + case + suffix
            d = tomlcases.setup(work, name, case, front, variant=(v(front) if v else None))
            item(name, d, tomlcases.geometry(case), "toml" if front == "toml" else "keyword",
                 tomlcases.input_name(front))
    return items


# --------------------------------------------------------------------- running

def run_cmd(cmd, cwd):
    t0 = time.time()
    try:
        r = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=TIMEOUT)
        return SimpleNamespace(rc=r.returncode, out=r.stdout.decode(errors="surrogateescape"),
                               err=r.stderr.decode(errors="surrogateescape"), seconds=time.time() - t0)
    except subprocess.TimeoutExpired:
        return SimpleNamespace(rc=-9, out="", err="timeout", seconds=time.time() - t0)


def save(path, text):
    with open(path, "w", errors="surrogateescape") as f:
        f.write(text)


def process(it, side, build, outdir, dump_twice):
    """The results of one item for one build: {kind: text}; the files are written to outdir."""
    res = {}
    base = os.path.join(outdir, it.name)
    if it.kind == "keyword":
        toml = base + ".toml"
        r = run_cmd([os.path.join(build, "rh-convert"), "--geometry=" + it.geometry, "-i", it.file, "-o", toml],
                    it.dir)
        save(base + ".convert.err", r.err + r.out)
        res["convert-status"] = "%d\n" % r.rc
        if r.rc != 0:
            return res
        with open(toml, errors="surrogateescape") as f:
            res["convert"] = f.read()
        res["convert-err"] = (r.err + r.out).replace(outdir, "<OUT>/side")
    else:
        toml = os.path.join(it.dir, it.file)
    rh = [os.path.join(build, "rh"), "--geometry=" + it.geometry, "-i", toml]
    r = run_cmd(rh + ["--show-config"], it.dir)
    res["show"], res["show-err"], res["show-status"] = r.out, r.err.replace(outdir, "<OUT>/side"), "%d\n" % r.rc
    save(base + ".show", r.out)
    save(base + ".show.err", r.err)
    r = run_cmd(rh + ["--dump-options"], it.dir)
    res["dump-status"] = "%d\n" % r.rc
    if r.rc == 0 and r.out:
        res["dump"] = r.out
        save(base + ".dump", r.out)
        if dump_twice:
            r2 = run_cmd(rh + ["--dump-options"], it.dir)
            res["dump2"] = r2.out
    else:
        save(base + ".dump.err", r.err)
        res["dump-unavailable"] = r.err
    return res


# ------------------------------------------------------------------- comparing

def read_rules(path):
    rules = []
    if not path:
        return rules
    with open(path) as f:
        for n, line in enumerate(f, 1):
            line = line.rstrip("\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            p = line.split("\t")
            if len(p) != 4 or not p[3].strip():
                die("%s:%d: a rule is KIND TAB ITEM-GLOB TAB REGEX TAB REASON (the reason is required)" % (path, n))
            rules.append(SimpleNamespace(kind=p[0], glob=p[1], rx=re.compile(p[2]), reason=p[3], used=0, line=n))
    return rules


def differing_lines(a, b):
    """The lines of the unified diff of a and b that differ: ("-", text) and ("+", text)."""
    d = difflib.unified_diff(a.splitlines(), b.splitlines(), lineterm="", n=0)
    return [(l[0], l[1:]) for l in d if l[0] in "+-" and not l.startswith(("---", "+++"))]


def covered(kind, name, text, rules):
    for r in rules:
        if r.kind in ("*", kind) and fnmatch.fnmatch(name, r.glob) and r.rx.search(text):
            r.used += 1
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--base", required=True)
    ap.add_argument("--cand", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--src", default=os.path.dirname(HERE))
    ap.add_argument("--intended", default=os.path.join(HERE, "compare_options_intended.txt"))
    ap.add_argument("--only")
    ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    for b in (a.base, a.cand):
        for p in ("rh", "rh-convert"):
            if not os.access(os.path.join(b, p), os.X_OK):
                die("no %s in %s" % (p, b))
    out = os.path.abspath(a.out)
    src = os.path.abspath(a.src)
    os.makedirs(out, exist_ok=True)
    rules = read_rules(a.intended)
    items = corpus(src, out)
    if a.only:
        items = [i for i in items if a.only in i.name]
    if a.list:
        for i in items:
            print(i.name, i.kind, i.geometry, i.dir)
        return 0
    for side in ("base", "cand"):
        os.makedirs(os.path.join(out, side), exist_ok=True)
    t0 = time.time()
    results = {}
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as ex:
        futs = {}
        for it in items:
            for side, build in (("base", a.base), ("cand", a.cand)):
                futs[ex.submit(process, it, side, os.path.abspath(build), os.path.join(out, side), side == "cand")] = (it.name, side)
        for f in concurrent.futures.as_completed(futs):
            results[futs[f]] = f.result()
    seconds = time.time() - t0

    lines = []
    problems = 0
    stats = {}                                   # kind: [equal, different, not compared]

    def count(kind, i):
        stats.setdefault(kind, [0, 0, 0])[i] += 1

    for it in items:
        B, C = results[(it.name, "base")], results[(it.name, "cand")]
        for kind in ("convert-status", "convert", "convert-err", "show-status", "show", "show-err"):
            if kind not in B and kind not in C:
                count(kind, 2)
                continue
            if (kind in B) != (kind in C):
                lines.append("%s: %s exists for one side only (base %s, candidate %s)" % (
                    it.name, kind, kind in B, kind in C))
                problems += 1
                count(kind, 1)
                continue
            if B[kind] == C[kind]:
                count(kind, 0)
                continue
            count(kind, 1)
            bad = [(s, t) for s, t in differing_lines(B[kind], C[kind]) if not covered(kind, it.name, t, rules)]
            if bad:
                problems += 1
                lines.append("%s: %s differs, %d unlisted lines:" % (it.name, kind, len(bad)))
                lines += ["    %s%s" % (s, t) for s, t in bad[:20]]
        # the dump: against the base when it has the option, else the candidate against its second run
        if "dump" in C:
            if "dump" in B:
                kind = "dump"
                if B["dump"] == C["dump"]:
                    count(kind, 0)
                else:
                    count(kind, 1)
                    bad = [(s, t) for s, t in differing_lines(B["dump"], C["dump"])
                           if not covered(kind, it.name, t, rules)]
                    if bad:
                        problems += 1
                        lines.append("%s: dump differs, %d unlisted lines:" % (it.name, len(bad)))
                        lines += ["    %s%s" % (s, t) for s, t in bad[:20]]
            else:
                count("dump", 2)
            if C.get("dump2") == C["dump"]:
                count("dump-twice", 0)
            else:
                count("dump-twice", 1)
                problems += 1
                lines.append("%s: the dump of the candidate differs from its second run" % it.name)
        else:
            if "dump" in B:
                lines.append("%s: the base dumps and the candidate does not" % it.name)
                problems += 1
            count("dump-twice", 2)
            count("dump", 2)
            if "dump-unavailable" in C and C.get("show-status") == "0\n":
                lines.append("%s: no dump of the candidate (status %s): %s" % (
                    it.name, C["dump-status"].strip(), C["dump-unavailable"].strip()[:200]))
                problems += 1
        if B.get("show-status") != "0\n" or C.get("show-status") != "0\n":
            lines.append("note: %s: --show-config exit status base %s candidate %s" % (
                it.name, B.get("show-status", "-").strip(), C.get("show-status", "-").strip()))

    summary = ["compare_options.py: %d items, base %s, candidate %s, %.0f s" % (
        len(items), os.path.abspath(a.base), os.path.abspath(a.cand), seconds)]
    summary.append("%-16s %6s %9s %13s" % ("kind", "equal", "different", "not compared"))
    for kind in sorted(stats):
        e, d, n = stats[kind]
        summary.append("%-16s %6d %9d %13d" % (kind, e, d, n))
    summary += lines
    for r in rules:
        summary.append("rule %s:%d (%s %s /%s/): %d lines%s -- %s" % (
            os.path.basename(a.intended), r.line, r.kind, r.glob, r.rx.pattern, r.used,
            "" if r.used else " STALE", r.reason))
    summary.append("RESULT: %s" % ("ok" if problems == 0 else "%d problems" % problems))
    text = "\n".join(summary) + "\n"
    save(os.path.join(out, "summary.txt"), text)
    sys.stdout.write(text)
    return 0 if problems == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
