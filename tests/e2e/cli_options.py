"""End-to-end test of the GNU command line of rh (Q-61, Q-73).

usage: cli_options.py --rh PATH [--src DIR] [--work DIR] [-v]

rh in plane_1d (also in gcheck and ray mode), run in a directory with the
1-D example's input, with the options of getopt_long: --help and -h (usage on stdout, exit
0), --version and -V (exit 0), the usage errors (unknown option, missing
argument, a second input file: getopt's message and
"Try '... --help'" on stderr, exit 64), a log file that cannot be opened and
an input file that does not exist (TERMINATING_ERROR, exit 70; B-88: no
crash before the log file is open), the old single-hyphen form -input (the
file "nput", exit 70), --show-keywords, -s, --convert, --to-state, --force and --store (options of
rh-convert since Q-120 and Q-123: a usage error, exit 64), and the gcheck options (--help lists them; --lag 0 exits 70 with
its message; --steps without its argument exits 64; a gcheck option outside
gcheck mode exits 64). Also: the help lists the exit statuses and says that
ray mode returns 0, 64 or 70; the version is "rh (RH) <version>" with "(git ...)" in a git
checkout; --help, --version and --list-keys with stdout on /dev/full (where it exists)
report the write error and exit 70; an --input longer than its field is a
usage error that names -i/--input.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import cli, tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, EXIT_USAGE
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "gcheck1d", "solveray1d"), verbose=True)  # rh with a geometry and a mode
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

d = tomlcases.setup(work, "cli", "1d", "toml")   # run.toml, the default input of rh (Q-123)


def run(program, *args):
    r = subprocess.run(cli.argv(program, *args), cwd=d, stdout=subprocess.PIPE,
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
    check(f"rh {opt}: usage on stdout, exit 0", run(a.rhf1d, opt), 0,
          out=("Usage:", "--input=FILE", "--show-config", "--list-keys", "run.toml", "rh-convert", "Exit status",
               "1 to 63 completed with problems"), err_empty=True)
r = run(a.solveray1d, "--help")
check("rh --mode=ray --help: exit 0, the status of ray mode", r, 0,
      out=("Usage:", "Ray mode exits with 0 (success), 64 or 70."), err_empty=True)
for opt in ("--version", "-V"):
    r = run(a.rhf1d, opt)
    check(f"rh {opt}: version on stdout, exit 0", r, 0, out=("rh (RH) ",), err_empty=True)
    words = r[1].split()
    ck.check(len(words) >= 3 and words[2][0].isdigit() and "unknown" not in r[1]
             and (len(words) == 3 or r[1].rstrip().endswith(")")),
             f"rh {opt}: '<program> (RH) <version> [(git ...)]'", repr(r[1]))
if os.path.exists("/dev/full"):
    for opt in ("--help", "--version", "--list-keys"):
        with open("/dev/full", "w") as full:
            p = subprocess.run(cli.argv(a.rhf1d, opt), cwd=d, stdout=full,
                               stderr=subprocess.PIPE, text=True, timeout=60)
        ck.check(p.returncode == EXIT_FATAL and "write error" in p.stderr,
                 f"rh {opt} > /dev/full: write error, exit 70",
                 f"(status {p.returncode}; stderr {p.stderr[:200]!r})")
check("rh --list-keys: the keys as JSON on stdout, exit 0 (tests/e2e/list_keys.py checks them)", run(a.rhf1d, "--list-keys"), 0,
      out=('"format": 1', '"key": "solver.method"'), err_empty=True)
check("rh -i <too long>: usage error naming -i/--input", run(a.rhf1d, "-i", "x" * 400),
      EXIT_USAGE, err=("-i/--input", "too long", "Try '"), out_empty=True)
check("rh --bogus: usage error, exit 64", run(a.rhf1d, "--bogus"), EXIT_USAGE,
      err=("--bogus", "Try '", "--help' for more information."), out_empty=True)
check("rh -x: usage error, exit 64", run(a.rhf1d, "-x"), EXIT_USAGE,
      err=("Try '",), out_empty=True)
check("rh -i without its argument: usage error, exit 64", run(a.rhf1d, "-i"), EXIT_USAGE,
      err=("Try '",), out_empty=True)
check("rh extra1 extra2: a second input file, exit 64", run(a.rhf1d, "extra1", "extra2"),
      EXIT_USAGE, err=("unexpected argument 'extra2'", "Try '"), out_empty=True)
check("rh -l <unwritable>: TERMINATING_ERROR on stderr, exit 70",
      run(a.rhf1d, "-l", "/nonexistent-dir/rh.log"), EXIT_FATAL,
      err=("TERMINATING_ERROR", "Unable to open log file /nonexistent-dir/rh.log"))
check("rh --input=missing.input: TERMINATING_ERROR, exit 70",
      run(a.rhf1d, "--input=missing.input"), EXIT_FATAL,
      err=("TERMINATING_ERROR", "missing.input"))
check("rh -input: the keyword file 'nput', exit 70", run(a.rhf1d, "-input"), EXIT_FATAL,
      err=("TERMINATING_ERROR", "nput"))
for opt in ("--show-keywords", "-s", "--convert", "--to-state", "--to-state=x.h5", "--force", "--store=memory"):
    # (moved to rh-convert, Q-120, Q-123: tests/e2e/convert_program.py prints the table)
    check(f"rh {opt}: no longer an option of rh, usage error 64", run(a.rhf1d, opt), EXIT_USAGE,
          err=("Try '",))
check("gcheck --help lists the gcheck options", run(a.gcheck1d, "--help"), 0,
      out=("--steps=N", "--lag=N", "--perturb=NAME"), err_empty=True)
check("gcheck --lag 0: its message, exit 70", run(a.gcheck1d, "--lag", "0"), EXIT_FATAL,
      err=("gcheck: need 1 <= --lag <= --steps",))
check("gcheck --steps without its argument: usage error, exit 64", run(a.gcheck1d, "--steps"),
      EXIT_USAGE, err=("Try '",))
check("rh --steps 10: a gcheck option outside gcheck mode, exit 64",
      run(a.rhf1d, "--steps", "10"), EXIT_USAGE, err=("is for gcheck mode only", "Try '"))

ck.finish("cli_options", work)
