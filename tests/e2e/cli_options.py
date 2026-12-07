"""End-to-end test of the GNU command line of the RH programs (Q-61).

usage: cli_options.py --rhf1d PATH --gcheck1d PATH --solveray1d PATH
                      [--src DIR] [--work DIR] [-v]

rhf1d and the 1-D gcheck program, run in a directory with the 1-D example's
input, with the options of getopt_long: --help and -h (usage on stdout, exit
0), --version and -V (exit 0), the usage errors (unknown option, missing
argument, an argument the programs do not take: getopt's message and
"Try '... --help'" on stderr, exit 64), a log file that cannot be opened and
a keyword file that does not exist (TERMINATING_ERROR, exit 70; B-88: no
crash before the log file is open), the old single-hyphen form -input (the
keyword file "nput", exit 70), --show-keywords and -s (the keyword table,
exit 0), and the gcheck options (--help lists them; --lag 0 exits 70 with
its message; --steps without its argument exits 64). Also: the help of a
program that returns the flags of a run lists 1 to 63, that of solveray
does not; the version is "rhf1d (RH) <version>" with "(git ...)" in a git
checkout; --help and --version with stdout on /dev/full (where it exists)
report the write error and exit 70; an --input longer than its field is a
usage error that names -i/--input.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, EXIT_USAGE, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "gcheck1d", "solveray1d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

d = prepare(work, "cli", "rhf1d", [("KURUCZ_DATA", "none"), ("PRINT_CPU", "FALSE")],
            [("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS")])


def run(program, *args):
    r = subprocess.run([os.path.abspath(program), *args], cwd=d, stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, text=True, timeout=120)
    return r.returncode, r.stdout, r.stderr


def check(what, got, want_status, out=(), err=(), out_empty=False, err_empty=False):
    status, stdout, stderr = got
    ok = (status == want_status and all(s in stdout for s in out)
          and all(s in stderr for s in err)
          and (not out_empty or stdout == "") and (not err_empty or stderr == ""))
    ck.check(ok, what, "" if ok else f"(status {status}; stdout {stdout[:300]!r}; "
                                     f"stderr {stderr[:300]!r})")


for opt in ("--help", "-h"):
    check(f"rhf1d {opt}: usage on stdout, exit 0", run(a.rhf1d, opt), 0,
          out=("Usage:", "--input=FILE", "--show-keywords", "--show-config", "--convert", ".toml", "Exit status",
               "1 to 63 completed with problems"), err_empty=True)
r = run(a.solveray1d, "--help")
check("solveray --help: exit 0, no 1 to 63", r, 0, out=("Usage:", "Exit status: 0 success"),
      err_empty=True)
ck.check("1 to 63" not in r[1], "solveray --help does not list 1 to 63")
for opt in ("--version", "-V"):
    r = run(a.rhf1d, opt)
    check(f"rhf1d {opt}: version on stdout, exit 0", r, 0, out=("rhf1d (RH) ",), err_empty=True)
    words = r[1].split()
    ck.check(len(words) >= 3 and words[2][0].isdigit() and "unknown" not in r[1]
             and (len(words) == 3 or r[1].rstrip().endswith(")")),
             f"rhf1d {opt}: '<program> (RH) <version> [(git ...)]'", repr(r[1]))
if os.path.exists("/dev/full"):
    for opt in ("--help", "--version"):
        with open("/dev/full", "w") as full:
            p = subprocess.run([os.path.abspath(a.rhf1d), opt], cwd=d, stdout=full,
                               stderr=subprocess.PIPE, text=True, timeout=60)
        ck.check(p.returncode == EXIT_FATAL and "write error" in p.stderr,
                 f"rhf1d {opt} > /dev/full: write error, exit 70",
                 f"(status {p.returncode}; stderr {p.stderr[:200]!r})")
check("rhf1d -i <too long>: usage error naming -i/--input", run(a.rhf1d, "-i", "x" * 400),
      EXIT_USAGE, err=("-i/--input", "too long", "Try '"), out_empty=True)
check("rhf1d --bogus: usage error, exit 64", run(a.rhf1d, "--bogus"), EXIT_USAGE,
      err=("--bogus", "Try '", "--help' for more information."), out_empty=True)
check("rhf1d -x: usage error, exit 64", run(a.rhf1d, "-x"), EXIT_USAGE,
      err=("Try '",), out_empty=True)
check("rhf1d -i without its argument: usage error, exit 64", run(a.rhf1d, "-i"), EXIT_USAGE,
      err=("Try '",), out_empty=True)
check("rhf1d extra: an argument the programs do not take, exit 64", run(a.rhf1d, "extra"),
      EXIT_USAGE, err=("unexpected argument 'extra'", "Try '"), out_empty=True)
check("rhf1d -l <unwritable>: TERMINATING_ERROR on stderr, exit 70",
      run(a.rhf1d, "-l", "/nonexistent-dir/rh.log"), EXIT_FATAL,
      err=("TERMINATING_ERROR", "Unable to open log file /nonexistent-dir/rh.log"))
check("rhf1d --input=missing.input: TERMINATING_ERROR, exit 70",
      run(a.rhf1d, "--input=missing.input"), EXIT_FATAL,
      err=("TERMINATING_ERROR", "missing.input"))
check("rhf1d -input: the keyword file 'nput', exit 70", run(a.rhf1d, "-input"), EXIT_FATAL,
      err=("TERMINATING_ERROR", "nput"))
for opt in ("--show-keywords", "-s"):
    check(f"rhf1d {opt}: the keyword table, exit 0", run(a.rhf1d, opt), 0,
          err=("ATMOS_FILE", "KEYWORD"))
check("gcheck --help lists the gcheck options", run(a.gcheck1d, "--help"), 0,
      out=("--steps=N", "--lag=N", "--perturb=NAME"), err_empty=True)
check("gcheck --lag 0: its message, exit 70", run(a.gcheck1d, "--lag", "0"), EXIT_FATAL,
      err=("gcheck: need 1 <= --lag <= --steps",))
check("gcheck --steps without its argument: usage error, exit 64", run(a.gcheck1d, "--steps"),
      EXIT_USAGE, err=("Try '",))
check("rhf1d --steps 10: a gcheck option for another program, exit 64",
      run(a.rhf1d, "--steps", "10"), EXIT_USAGE, err=("Try '",))

ck.finish("cli_options", work)
