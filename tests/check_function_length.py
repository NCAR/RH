#!/usr/bin/env python3
"""Guard against long and complex functions in src/ (Q-6, ctest function_length_no_growth).

Runs `python -m lizard -l c --csv -x '*/third_party/*'` over the .c files of src/ (headers are not
counted) and compares the result with tests/function_length_allowlist.txt (format and rules in its header).

  python3 check_function_length.py [--root DIR] [--src DIR] [--allowlist FILE] [--min-functions N] [--update]

Fails when
  - a function has NLOC > 150 or CCN > 50 and is not on the list;
  - a listed function grew: a metric above floor(listed * 1.10) (kind `pending`: above the listed value;
    kind `data`: only CCN is checked, the NLOC of a data table may grow);
  - a listed function is now under both limits ("remove the line");
  - a listed function is not found (renamed, moved or deleted: move or remove the line);
  - the list has a duplicate key (path + name), a malformed line or an unknown kind;
  - fewer than --min-functions (1500) functions were parsed (the measurement itself broke).
A function that shrank but is still over the limit passes; lower the listed numbers with --update.
--update prints the current numbers of every function over the limit as list lines without reason.

Exit status 0 ok, 1 failure, 77 skipped (lizard not importable; with RH_REQUIRE_LIZARD=1 that is a failure).
"""
import argparse
import csv
import importlib.util
import io
import os
import subprocess
import sys

MAX_NLOC = 150
MAX_CCN = 50
GROWTH = 1.10
KINDS = ("data", "kernel", "dispatch", "driver", "check", "pending")


def grown(listed):
    """Largest value allowed for a metric listed at `listed` (floor(listed * 1.10), exact in integers)."""
    return listed * 11 // 10


def read_allowlist(path):
    entries, problems = {}, []
    with open(path) as f:
        for n, line in enumerate(f, 1):
            body, _, reason = line.partition("#")
            fields = body.split()
            if not fields:
                continue
            where = "%s:%d" % (path, n)
            if len(fields) != 5 or not fields[2].isdigit() or not fields[3].isdigit():
                problems.append("%s: expected '<path> <name> <nloc> <ccn> <kind> # <reason>'" % where)
                continue
            if fields[4] not in KINDS:
                problems.append("%s: unknown kind '%s' (one of %s)" % (where, fields[4], ", ".join(KINDS)))
                continue
            if not reason.strip():
                problems.append("%s: %s %s has no reason after '#'" % (where, fields[0], fields[1]))
                continue
            key = (fields[0], fields[1])
            if key in entries:
                problems.append("%s: duplicate entry for %s %s (also line %d): rename one of the functions"
                                % (where, key[0], key[1], entries[key]["line"]))
                continue
            entries[key] = dict(nloc=int(fields[2]), ccn=int(fields[3]), kind=fields[4], line=n)
    return entries, problems


def measure(root, src):
    cmd = [sys.executable, "-m", "lizard", "-l", "c", "--csv", "-x", "*/third_party/*", src]
    p = subprocess.run(cmd, cwd=root, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if p.returncode != 0:
        sys.exit("lizard failed (status %d): %s" % (p.returncode, p.stderr.strip()))
    funcs = {}
    count = 0
    for r in csv.reader(io.StringIO(p.stdout)):
        if len(r) < 11 or not r[6].endswith(".c"):
            continue
        count += 1
        key = (os.path.relpath(os.path.join(root, r[6]), root), r[7])
        nloc, ccn = int(r[0]), int(r[1])
        if key in funcs:  # the same name twice in a file (#ifdef variants): the larger numbers count
            nloc, ccn = max(nloc, funcs[key][0]), max(ccn, funcs[key][1])
        funcs[key] = (nloc, ccn, int(r[9]))
    return funcs, count


def over(nloc, ccn):
    return nloc > MAX_NLOC or ccn > MAX_CCN


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--root", default=os.path.dirname(here), help="source tree (paths in the list are relative to it)")
    ap.add_argument("--src", default="src", help="directory to scan, relative to --root or absolute")
    ap.add_argument("--allowlist", default=os.path.join(here, "function_length_allowlist.txt"))
    ap.add_argument("--min-functions", type=int, default=1500, help="positive control: functions that must be parsed")
    ap.add_argument("--update", action="store_true", help="print the current numbers of the functions over the limit")
    a = ap.parse_args()
    a.allowlist = os.path.abspath(a.allowlist)
    a.root = os.path.abspath(a.root)

    if importlib.util.find_spec("lizard") is None:
        msg = "lizard is not importable (pip install lizard==1.26.2) for %s" % sys.executable
        if os.environ.get("RH_REQUIRE_LIZARD") == "1":
            print("FAIL: %s (RH_REQUIRE_LIZARD=1)" % msg)
            return 1
        print("SKIP: " + msg)
        return 77

    funcs, count = measure(a.root, a.src)
    if a.update:
        try:
            old, _ = read_allowlist(a.allowlist)
        except OSError:
            old = {}
        for key in sorted(k for k, v in funcs.items() if over(v[0], v[1])):
            print("%s %s %d %d %s" % (key[0], key[1], funcs[key][0], funcs[key][1],
                                      old[key]["kind"] if key in old else "KIND"))
        return 0

    entries, errors = read_allowlist(a.allowlist)
    if count < a.min_functions:
        errors.append("only %d functions parsed under %s (expected at least %d): is lizard scanning the right "
                      "directory?" % (count, a.src, a.min_functions))
    hint = "list it in %s with a kind and a reason" % os.path.relpath(a.allowlist, a.root)
    for key in sorted(funcs):
        nloc, ccn, line = funcs[key]
        if not over(nloc, ccn):
            continue
        ent = entries.get(key)
        if ent is None:
            errors.append("%s:%d %s: NLOC %d, CCN %d (limits: NLOC %d, CCN %d) and not on the allow-list: split it "
                          "along a natural seam or, with a reason, %s" % (key[0], line, key[1], nloc, ccn,
                                                                          MAX_NLOC, MAX_CCN, hint))
            continue
        kind = ent["kind"]
        pct = 0 if kind == "pending" else 10
        grew = []
        for name, new, listed in (("NLOC", nloc, ent["nloc"]), ("CCN", ccn, ent["ccn"])):
            if kind == "data" and name == "NLOC":
                continue
            lim = listed if kind == "pending" else grown(listed)
            if new > lim:
                grew.append("%s %d > %d (listed %d, %d%% growth allowed)" % (name, new, lim, listed, pct))
        if grew:
            errors.append("%s:%d %s (%s) grew: %s: split it, or if the growth is justified raise the listed numbers "
                          "(tests/check_function_length.py --update)" % (key[0], line, key[1], kind, "; ".join(grew)))
    for key in sorted(entries):
        ent = entries[key]
        where = "%s:%d" % (os.path.relpath(a.allowlist, a.root), ent["line"])
        if key not in funcs:
            errors.append("%s: %s %s is listed but not found (renamed, moved or deleted): move or remove the line"
                          % (where, key[0], key[1]))
        elif not over(funcs[key][0], funcs[key][1]):
            errors.append("%s: %s %s is now under the limits (NLOC %d, CCN %d): remove the line"
                          % (where, key[0], key[1], funcs[key][0], funcs[key][1]))
    if errors:
        print("function_length_no_growth: %d problem(s)" % len(errors))
        for e in errors:
            print("  " + e)
        return 1
    print("function_length_no_growth: %d functions parsed, %d over the limits, all listed" %
          (count, sum(1 for v in funcs.values() if over(v[0], v[1]))))
    return 0


if __name__ == "__main__":
    sys.exit(main())
