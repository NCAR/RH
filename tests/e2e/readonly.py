#!/usr/bin/env python3
"""End-to-end test that nothing writes the options or the model during a solve (Q-85 part 3).

usage: readonly.py --rh PATH --raystate PATH --twosolves PATH [--src DIR] [--work DIR] [-v]

With RH_READONLY_CHECK set, rh (src/program/run.c, ray.c) prints, to stderr, the checksum of the
options and of the model (src/model/readonlysum.c) after the model is built ("readonly: built:")
and after the run's output ("readonly: solved:"); the first is before the first Background(), the
second after the last output file, so everything a solve does is in between. Each case below goes
through a place that wrote the options or the model during a solve before part 3, and the two
sums must be equal (the case's own evidence that the place was reached is a line of its log):

 1. stokes      full Stokes with polarizable lines of an ACTIVE atom (the Zeeman multiplets made
                with the model), the polarized molecular lines of the passive molecules
 2. fieldfree   FIELD_FREE with the field: adjustStokesMode and restoreStokesMode make the profiles
                of the polarizable lines in full Stokes (they made their multiplets again)
 3. kurucz      Kurucz lines, one of them polarizable (read with the model, rlk_tab per Background)
 4. collwarn    an ACTIVE hydrogen whose collision tables do not cover the atmosphere (the warnings,
                once per record: the solver's rateReports)
 5. hydrogen    an ACTIVE hydrogen (distribute_nH: NLTEpops)
 6. nonice      NON_ICE = TRUE with the molecules.out of the first run (applyNonIce wrote Nv, NJ,
                Ediss, Tmin and Tmax of the molecules, now it compares them); and a file whose
                Ediss differs is refused, naming file, molecule and field
 7. oldpops     OLD_POPULATIONS for the ACTIVE atom (the restart populations: the solver's)
 8. ray         ray mode from the run of 2 (ray mode raises the Stokes mode of FIELD_FREE and sets
                the background file: the solver's)
 9. raystate    the same main run with ray states (rhRayStateFrom, rhRunRayFrom): the main and each
                of the ray states, in the order of the output (built, solved, built, solved ...)
10. twosolves   the restart case of 7 and the Stokes case of 1, each solved twice on the same model
                (the driver, RH_TWO_SOLVES=solve: rhRereadPopsRestart before the second solve), and
                (Q-85 a4) by a second state made on the model of the first (RH_TWO_SOLVES=shared:
                rhStateCreateOn; the model, the options and the tables are shared): the sums after the
                build and after each of the two solves are all the same

Negative controls: the tests are run on builds with one write put back, see docs/changes/Q-85-3.md.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import re
import shutil
import struct
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import keywords
from rhtest.check import Checker
from rhtest.cli import argv, parse, prog
from rhtest.run import RAN, copy_dir, execute, fresh_dir, setup_dir
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "solveray1d", "raystate", "twosolves"), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
os.environ["RH_READONLY_CHECK"] = "1"

BASE = [("N_MAX_ITER", "2"), ("N_THREADS", "1"), ("PRINT_CPU", "FALSE"), ("STARTING_J", "NEW_J")]
H_PASSIVE = ("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS")
CA_ACTIVE = ("../../Atoms/CaII.atom", "ACTIVE", "ZERO_RADIATION", "pops.CA.out")
SUMS = re.compile(r"readonly: (built|solved): options ([0-9a-f]{16}) model ([0-9a-f]{16})")


def case(name, pairs, atoms, prepare=None, copy=("molecules.input", "ray.input", "FALC_82_500G_45.B", "kurucz.input")):
    d = fresh_dir(work, name)
    setup_dir(d, a.src, "rhf1d", BASE + pairs, atoms, copy=copy)
    if prepare:
        prepare(d)
    return d


def sums(r):
    return SUMS.findall(r.stdout)


def compare(r, label, N=1):
    """N states, each with the sums after the build and after the solve; equal."""
    s = sums(r)
    ck.check(r.ran, f"{label}: runs", f"(status {r.returncode})\n{r.tail(8)}" if not r.ran else "")
    ck.check(len(s) == 2 * N and [x[0] for x in s] == ["built", "solved"] * N,
             f"{label}: {N} state(s) report the sums, after the build and after the solve", f"({s})")
    for n in range(0, len(s) - 1, 2):
        ck.check(s[n][1] == s[n + 1][1], f"{label}: the options are the same after the solve ({n // 2 + 1})",
                 f"({s[n][1]} then {s[n + 1][1]})")
        ck.check(s[n][2] == s[n + 1][2], f"{label}: the model is the same after the solve ({n // 2 + 1})",
                 f"({s[n][2]} then {s[n + 1][2]})")


def run(d, name, program=None):
    return execute(program or a.rhf1d, d, timeout=900)


# --- 1, 2: Stokes --------------------------------------------------------

d1 = case("stokes", [("STOKES_MODE", "FULL_STOKES")], [H_PASSIVE, CA_ACTIVE])
r = run(d1, "stokes")
compare(r, "1 stokes")
ck.check("Zeeman components" in r.stdout, "1 stokes: the polarizable lines have Zeeman components (the path)")

d2 = case("fieldfree", [("STOKES_MODE", "FIELD_FREE")], [H_PASSIVE, CA_ACTIVE])
r = run(d2, "fieldfree")
compare(r, "2 fieldfree")
ck.check("Zeeman components" in r.stdout, "2 fieldfree: adjustStokesMode makes the profiles with Zeeman components")

# --- 3: Kurucz lines -----------------------------------------------------

LAMBDA0 = 1e7 / (45595.083 - 29732.734)
LINE = ("  630.2494 -1.131 26.00   45595.083 %4.1f s6D)5s e5D   29732.734 %4.1f "
        "5Dsp3P z5P  7.93 -5.43 -7.59K94  0 0  0 0.000  0 0.000    0    0"
        "              0 2487\n")


def kurucz_files(d):
    with open(os.path.join(d, "line.kur"), "w") as f:
        f.write((LINE % (1.0, 2.0)) + (LINE % (2.0, 1.0)).replace("630.2494", "630.3000"))
    with open(os.path.join(d, "kurucz.input"), "w") as f:
        f.write("line.kur\n")
    with open(os.path.join(d, "wave.tab"), "wb") as f:
        f.write(struct.pack(">i5d", 5, *[LAMBDA0 + 0.02 * (i - 2) for i in range(5)]))


d3 = case("kurucz", [("STOKES_MODE", "FULL_STOKES"), ("KURUCZ_DATA", "kurucz.input"), ("WAVETABLE", "wave.tab"),
                     ("VACUUM_TO_AIR", "FALSE")], [H_PASSIVE, CA_ACTIVE], prepare=kurucz_files)
r = run(d3, "kurucz")
compare(r, "3 kurucz")
ck.check("Read 2 Kurucz lines" in r.stdout, "3 kurucz: the lines are read", r.tail(3))

# --- 3b: the multiplets of the passive molecules ---------------------------
# No molecular line list of the shipped data reaches the molecular Zeeman build: the shipped
# molecules.input lists none that is not commented out, and the lists CH_X-A.asc and the like have
# no Hund's case columns (what follows the isotope in them is not that; CH_X-A_12.asc has no more
# than 71 characters a line). So this case writes its own: a CH molecule file (the shipped
# CH.molecule with a line list of its own) and a list of two lines in the KURUCZ_NEW format of
# CH_X-A.asc (the first 71 characters of its lines 5 and 6) with the Zeeman columns "Hund Lambda S"
# of the lower and the upper level (case b, Pi and Delta, S = 1/2) after them. J = 3.5 -> 4.5: a
# KURUCZ_NEW line gets no sub-branch number, so a case b line with J - S - 1 = 0 divides by zero in
# MolLande_b (a latent fault of the reader, not of this change). The wavelength table (vacuum,
# 302.64 to 302.70 nm) is on the lines, which are at 302.670 and 302.677 nm in vacuum (302.574 and
# 302.581 in air), so the profile is evaluated there and a multiplet made lazily would be seen. The
# multiplets are made by the model build (molecularZeeman, in buildBackgroundLines).

CH_LINES = ("  302.5739 -7.645  3.5   266.800  4.5 -33306.951 106X00E2   A04E2   12 B P 0.5 B D 0.5\n"
            "  302.5808 -7.645  3.5   267.550  4.5 -33306.951 106X00F2   A04F2   12 B P 0.5 B D 0.5\n")


def molzeeman_files(d):
    with open(os.path.join(a.src, "Molecules", "CH.molecule")) as f:
        text = f.read()
    old = "## ../../Molecules/CH/CH_X-A_12.asc"
    assert text.count(old) == 1
    with open(os.path.join(d, "CH_zee.molecule"), "w") as f:
        f.write(text.replace(old, "  CH_zee.asc"))
    with open(os.path.join(d, "CH_zee.asc"), "w") as f:
        f.write(" 2 MOLECULAR_ELECTRONIC   KURUCZ_NEW\n  21    3.25\n" + CH_LINES)
    with open(os.path.join(d, "molecules.input"), "w") as f:
        f.write("2\n  ../../Molecules/H2.molecule  PASSIVE  LTE_POPULATIONS\n"
                "  CH_zee.molecule  PASSIVE  LTE_POPULATIONS\n")
    with open(os.path.join(d, "wave.tab"), "wb") as f:
        f.write(struct.pack(">i7d", 7, *[302.64 + 0.01 * i for i in range(7)]))


d3b = case("molzeeman", [("STOKES_MODE", "FULL_STOKES"), ("WAVETABLE", "wave.tab"), ("VACUUM_TO_AIR", "FALSE")],
           [H_PASSIVE, CA_ACTIVE], prepare=molzeeman_files)
r = run(d3b, "molzeeman")
compare(r, "3b molzeeman")
ck.check(re.search(r" -- CH line at +[0-9.]+ nm has +\d+ Zeeman components", r.stdout) is not None,
         "3b molzeeman: the passive molecule has lines with Zeeman components (the path)", r.tail(5))

# --- 4, 5: collisions that warn, hydrogen --------------------------------


def narrow_tables(d):
    """H_6.atom with its collision temperature grid doubled: the atmosphere is below it."""
    with open(os.path.join(a.src, "Atoms", "H_6.atom")) as f:
        text = f.read()
    out, n = [], 0
    for line in text.splitlines():
        m = re.match(r"^(\s*TEMP\s+\d+\s+)(.*)$", line)
        if m and n == 0:
            line = m.group(1) + "  ".join(f"{2 * float(x):.1f}" for x in m.group(2).split())
            n += 1
        out.append(line)
    assert n == 1
    with open(os.path.join(d, "H_warn.atom"), "w") as f:
        f.write("\n".join(out) + "\n")


H_ACTIVE = ("../../Atoms/H_6.atom", "ACTIVE", "ZERO_RADIATION", "pops.H.out")
CA_PASSIVE = ("../../Atoms/CaII.atom", "PASSIVE", "LTE_POPULATIONS")
d4 = case("collwarn", [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none")],
          [("H_warn.atom", "ACTIVE", "ZERO_RADIATION", "pops.H.out"), CA_PASSIVE], prepare=narrow_tables)
r = run(d4, "collwarn")
compare(r, "4 collwarn")
ck.check("are used outside their temperature range" in r.stdout and r.stdout.count("CE tables") == 1,
         "4 collwarn: the collision tables are outside the atmosphere, reported once (the path)", r.tail(5))

d5 = case("hydrogen", [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none")], [H_ACTIVE, CA_PASSIVE])
r = run(d5, "hydrogen")
compare(r, "5 hydrogen")

# --- 6: NON_ICE ----------------------------------------------------------

d6a = case("nonice_gen", [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none")], [H_PASSIVE, CA_ACTIVE])
r = run(d6a, "nonice_gen")
compare(r, "6 nonice: the generating run")
ck.check(os.path.exists(os.path.join(d6a, "molecules.out")), "6 nonice: the generating run wrote molecules.out")

d6 = copy_dir(work, "nonice", d6a)
with open(os.path.join(d6, "keyword.input"), "a") as f:
    f.write("\n  NON_ICE = TRUE\n")
r = run(d6, "nonice")
compare(r, "6 nonice")


def edit_ediss(path, delta):
    """Change Ediss of the first molecule of molecules.out (xdr: int Nmolecule; per molecule a counted
    string (a short, then xdr_string: its length and the text padded to 4 bytes), Nv, NJ, Ediss, Tmin,
    Tmax, n[Nspace], E[Nv][NJ] if both are positive) by the factor 1 + delta."""
    with open(path, "rb") as f:
        b = bytearray(f.read())
    (N,) = struct.unpack(">i", b[:4])
    (n,) = struct.unpack(">i", b[8:12])
    pos = 12 + (n + 3) // 4 * 4 + 8
    (E,) = struct.unpack(">d", b[pos:pos + 8])
    b[pos:pos + 8] = struct.pack(">d", E * (1.0 + delta))
    with open(path, "wb") as f:
        f.write(b)
    return N, E


d6b = copy_dir(work, "nonice_bad", d6)
Nmol, E0 = edit_ediss(os.path.join(d6b, "molecules.out"), 0.01)
r = run(d6b, "nonice_bad")
ck.check(r.returncode == 70 and "molecule" in r.stdout and "has Ediss = " in r.stdout and "molecules.out" in r.stdout
         and "is not the molecular data of this model" in r.stdout,
         "6 nonice: a molecules.out whose Ediss differs is refused, naming the file, the molecule and the field",
         f"(status {r.returncode})\n{r.tail(6)}")

# --- 7: restart populations ----------------------------------------------

d7 = copy_dir(work, "oldpops", d6a)
with open(os.path.join(d7, "atoms.input"), "w") as f:
    f.write(keywords.atoms_input([H_PASSIVE, ("../../Atoms/CaII.atom", "ACTIVE", "OLD_POPULATIONS", "pops.CA.out")]))
r = run(d7, "oldpops")
compare(r, "7 oldpops")
d7b = copy_dir(work, "oldpops_missing", d7)
os.remove(os.path.join(d7b, "pops.CA.out"))
r = run(d7b, "oldpops_missing")
ck.check(r.returncode == 70 and "Unable to open input file pops.CA.out" in r.stdout,
         "7 oldpops: the file of the earlier run is read, before the model is built (the path)", r.tail(4))

# --- 8, 9: ray mode ------------------------------------------------------

d8 = copy_dir(work, "ray", d2)
with open(os.path.join(d8, "ray.input"), "w") as f:
    f.write("0.6\n0\n")
r = execute(a.solveray1d, d8, timeout=900)
compare(r, "8 ray")

# A static, unpolarized atmosphere with the file store: ray mode reads the background of the main
# run and computes none, so it needs no Kurucz lines (it never read them): a KURUCZ_DATA that names
# a list that names a line list that is not there must not stop it. The main run does read them, and stops.

d8b = copy_dir(work, "ray_static", d5)
with open(os.path.join(d8b, "ray.input"), "w") as f:
    f.write("0.6\n0\n")
with open(os.path.join(d8b, "kurucz.input"), "w") as f:
    f.write("no_such_line_list.kur\n")
r = execute(a.solveray1d, d8b, timeout=900)
compare(r, "8b ray, static")
ck.check("Kurucz" not in r.stdout and os.path.exists(os.path.join(d8b, "spectrum_0.60")),
         "8b ray, static: the missing Kurucz file is not read, the ray is written", r.tail(4))
r = run(d8b, "ray_static_main")
ck.check(r.returncode == 70 and "Unable to open input file no_such_line_list.kur" in r.stdout,
         "8b ray, static: the main run with that list stops (the control: it reads the lines)", r.tail(4))

d9 = copy_dir(work, "raystate", d2)
env = dict(os.environ, RH_RAYSTATE_DIRS="0.5,0.8", RH_RAYSTATE_OUTDIR=d9, RH_RAYSTATE_ORDER="seq")
p = subprocess.run(argv(prog(a.raystate, "1d")), cwd=d9, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                   text=True, timeout=1200)


class R:
    ran = p.returncode in RAN
    returncode, stdout = p.returncode, p.stdout

    @staticmethod
    def tail(n=8):
        return "\n".join(p.stdout.splitlines()[-n:])


compare(R, "9 raystate", N=3)

# --- 10: two solves on one model -------------------------------------------

for mode in ("solve", "shared"):
    for name, src_dir in (("oldpops", d7), ("stokes", d1)):
        label = f"10 twosolves {name}" + ("" if mode == "solve" else " (shared model)")
        d10 = copy_dir(work, f"twosolves_{name}" + ("" if mode == "solve" else "_shared"), src_dir)
        p = subprocess.run([a.twosolves], cwd=d10, env=dict(os.environ, RH_TWO_SOLVES=mode), stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True, timeout=1200)
        s = SUMS.findall(p.stdout)
        ck.check(p.returncode in RAN, f"{label}: runs", f"(status {p.returncode})\n{p.stdout[-600:]}")
        ck.check([x[0] for x in s] == ["built", "solved", "solved"], f"{label}: the sums after the build and"
                 " after each solve", f"({s})")
        if len(s) == 3:
            ck.check(len({x[1] for x in s}) == 1, f"{label}: the options are the same after both solves")
            ck.check(len({x[2] for x in s}) == 1, f"{label}: the model is the same after both solves")

ck.finish("readonly", work)
