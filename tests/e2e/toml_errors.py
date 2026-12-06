#!/usr/bin/env python3
"""End-to-end test of the errors of the TOML reader (Q-72 b2).

usage: toml_errors.py --rhf1d P --rhsc2d P [--src DIR] [--work DIR] [-v]

Each case edits the TOML twin of tests/rhtest/tomlcases.py once and runs the
program: it must stop at readInput with status 70, name the problem (and,
for a problem in a value, the line of the file), and write no output file (but time.out).
Cases: unknown key and table, a key of a later step of the library track,
a wrong type, an integer that does not fit, an unknown enumeration value,
the solver sub-table of another method, n_rays with "vertical", n_rays
missing, a geometry that is not the program's, an angle set of the other
dimension, the keys required until their step (Q-75, Q-78), restart.j_file
not equal to output.j_file, non_ice, a string of 160 characters, TOML
syntax errors (line reported by the parser), and several problems at once
(all reported). An integer for a float is accepted.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "rhsc2d"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
PROGRAM = {"1d": a.rhf1d, "2d": a.rhsc2d}


def rep(old, new):
    def f(text):
        assert old in text, old
        return text.replace(old, new, 1)
    return f


# name: (case, edits, text of the offending line (None: not a line problem),
#        strings the message must contain)
CASES = {
    "unknown_key": ("1d", [rep("threads = 1", "threads = 1\nbogus = 1")], "bogus = 1",
                    ['unknown key "run.bogus"', "the keys of [run] are geometry, threads"]),
    "unknown_table": ("1d", [rep("[prd]", "[prdx]\na = 1\n[prd]")], "[prdx]",
                      ['unknown table "prdx"', "the tables are run, atmosphere"]),
    "later_step_key": ("1d", [rep("kurucz_pf =", 'dir = "x"\nkurucz_pf =')], 'dir = "x"',
                       ['unknown key "data.dir"', "Q-74", "the keys of [data] are kurucz_pf"]),
    "wrong_type": ("1d", [rep("threads = 1", 'threads = "four"')], 'threads = "four"',
                   ["run.threads must be an integer, not a string"]),
    "integer_too_big": ("1d", [rep("threads = 1", "threads = 99999999999")],
                        "threads = 99999999999", ["does not fit an integer"]),
    "unknown_enum": ("1d", [rep('source = "bezier3"', 'source = "cubic"')], 'source = "cubic"',
                     ['formal_solution.source = "cubic" is not one of "linear" and "bezier3"']),
    "other_method_table": ("1d", [rep("[output]", "[solver.newton]\nnoise = 0.001\n[output]")],
                           None, ["[solver.newton] is only for solver.method = \"newton_krylov\"",
                                  'solver.method is "anderson"']),
    "n_rays_with_vertical": ("1d", [rep("n_rays = 5", 'set = "vertical"\nn_rays = 5')],
                             "n_rays = 5", ["angles.n_rays is not used with angles.set = \"vertical\""]),
    "n_rays_missing": ("1d", [rep("n_rays = 5", 'set = "gauss_lobatto"')], 'set = "gauss_lobatto"',
                       ["angles.n_rays is required with"]),
    "geometry_mismatch": ("1d", [rep("plane_1d", "plane_2d")], 'geometry = "plane_2d"',
                          ['run.geometry = "plane_2d", but this program is for plane_1d']),
    "geometry_mismatch_2d": ("2d", [rep("plane_2d", "plane_3d")], 'geometry = "plane_3d"',
                             ['run.geometry = "plane_3d", but this program is for plane_2d']),
    "angle_set_of_1d_in_2d": ("2d", [rep('set = "gl"', 'set = "gauss_lobatto"')],
                              'set = "gauss_lobatto"', ["angles.set = \"gauss_lobatto\""]),
    "missing_background_file": ("1d", [rep('[storage.background]\nfile = "background.dat"\n', "")],
                                None, ["storage.background.file is required until step Q-75"]),
    "missing_j_file": ("1d", [rep('j_file = "J.dat"\n', "")], None,
                       ["output.j_file is required until step Q-78"]),
    "restart_j_file_differs": ("1d", [rep("[output]", '[restart]\nj_file = "other.dat"\n[output]')],
                               'j_file = "other.dat"',
                               ['restart.j_file = "other.dat" must equal output.j_file = "J.dat"']),
    "non_ice": ("1d", [rep("[wavelengths]", "[chemistry]\nnon_ice = true\n[wavelengths]")],
                "non_ice = true", ["chemistry.non_ice = true needs chemistry.non_ice_file"]),
    "long_string": ("1d", [rep('file = "background.dat"', 'file = "%s"' % ("x" * 200))], "xxxxxxxx",
                    ["storage.background.file is longer than 159 characters"]),
    "syntax_error": ("1d", [rep("threads = 1", "threads = = 1")], None,
                     ["not valid TOML", "(line 4)"]),
    "duplicate_key": ("1d", [rep("threads = 1", "threads = 1\nthreads = 2")], None,
                      ["not valid TOML", "duplicate key", "(line 5)"]),
    "two_problems": ("1d", [rep("threads = 1", 'threads = "four"\nbogus = 1')], None,
                     ["invalid configuration (2 problems)", "run.threads must be an integer",
                      'unknown key "run.bogus"']),
    "missing_file": ("1d", [], None, ["Unable to open"]),
}

for name, (case, edits, offending, needles) in CASES.items():
    d = tomlcases.setup(work, name, case, "toml", edits)
    before = set(os.listdir(d))
    toml_name = "run.toml"
    if name == "missing_file":
        toml_name = "absent.toml"
    r = subprocess.run([PROGRAM[case], "-i", toml_name], cwd=d, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True, timeout=120)
    flat = " ".join(r.stdout.split())
    ck.check(r.returncode == EXIT_FATAL and ("readConfigToml" in flat or name == "missing_file"),
             f"{name}: stops at input with status 70", f"(status {r.returncode})\n{r.stdout[-600:]}")
    for n in needles:
        ck.check(n in flat, f"{name}: message has {n!r}", f"\n{r.stdout[-800:]}")
    if offending is not None:
        with open(os.path.join(d, "run.toml")) as f:
            lines = f.read().splitlines()
        n = next(i + 1 for i, l in enumerate(lines) if offending in l)
        ck.check(f"run.toml:{n}:" in flat, f"{name}: the line is {n}", f"\n{r.stdout[-800:]}")
    new = set(os.listdir(d)) - before - {"time.out"}   # time.out: the timer of the program
    ck.check(not new, f"{name}: no output file written", f"({sorted(new)})")

# an integer is accepted for a float
d = tomlcases.setup(work, "int_for_float", "1d", "toml",
                    [rep("vmicro_kms = 3.0", "vmicro_kms = 3"), rep("n_max_iter = 3", "n_max_iter = 1")])
r = subprocess.run([a.rhf1d, "-i", "run.toml", "--show-config"], cwd=d, stdout=subprocess.PIPE,
                   stderr=subprocess.PIPE, text=True, timeout=120)
ck.check(r.returncode == 0 and "vmicro_kms = 3.0" in r.stdout,
         "an integer is accepted for a float", f"(status {r.returncode}) {r.stderr[-400:]}")

ck.finish("toml_errors", work)
