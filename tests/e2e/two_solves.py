#!/usr/bin/env python3
"""End-to-end test of two solves in one process (Q-62; phase 4 of the
library track, docs/LIBRARY.md 6.3).

usage: two_solves.py --twosolves PATH --rh PATH [--modes M[,M...]|all]
                     [--src DIR] [--work DIR]
       two_solves.py --check-groups "M,M,...|M,...|..."

--check-groups (Q-137) runs nothing: it exits nonzero, naming the modes, unless
the groups (separated by | or ;) partition the default set of modes (all but
background) exactly; CMakeLists.txt registers the script once per group and
this check as the ctest e2e_two_solves_groups.

twosolves (src/geometry/plane1d/twosolves.c) runs the rh (plane_1d) sequence twice
in one process; RH_TWO_SOLVES chooses what the second run reuses:

  fresh  a second RHState instance, the whole sequence again
  solve  the same instance and atmosphere: the solve again (initSolution,
         initScatter, Iterate, the final formal solution, the output)
  atmos  the same instance, the atmosphere read again and all that depends
         on it (MULTIatmos .. getProfiles), then the solve
  other  as atmos with another atmosphere (an inversion's next column)
  shared  two states on one model (Q-85 a4): run 1 as for the other modes; for
         run 2 a second state is made on the model of the first (rhStateCreateOn:
         it shares the model, the options and the tables), reads the same
         atmosphere, makes its solver's records (solverSetup) and the arrays of
         its atmosphere and solves it: no readInput, no rhReadTables, no model
         build. Both runs must be those of rh (plane_1d) (files byte for byte,
         the solve part of the log, the exit status: a model that the second
         state shares and that the first one solved on is the same model), the
         checksums of the model and of the options before and after both solves
         are equal (readonly.py), and the heap after the free is that before run
         1 (the first state is freed before the second: the model, options and
         tables are freed by the last reference, LeakSanitizer)
  sharedmol  mode shared with an ACTIVE CO (its small line list, one iteration):
         the molecule has lines and per-thread slots, which the second state's own
         solver records must have (a model build that left them in the first
         state's records gave the second a NULL line array). Compared with rh
         as shared is. Negative control: the records made by the model build
         again, solverSetup without them: the mode crashes
  sharedrev  sharedmol with the other order of the free: the second state is
         freed first and the state that built the model holds the last references
         (RH_TWO_SOLVES_FREE=reverse); heap and LeakSanitizer as for shared
  lines  one run of the sequence without buildBackgroundLines (Q-85 a4, the test
         that part 3 left out): Background() must stop with RH_E_STATE and a message that
         names buildBackgroundLines (not fail in a worker thread, as the
         first Background() of a client that skipped the lines would
         without the check at the top of backgroundOpacities); after
         buildBackgroundLines, Background() succeeds; the driver ends with status 0.
         No files are compared. Negative control: without the check the first
         Background() fails an assertion of Metal_bf in a worker thread (status
         not 70, no message) and the mode fails
  background  the same instance and atmosphere: Background() once more and
         nothing else; its files are compared with rh (plane_1d)'s (Q-64: no
         longer a use after free). molecules.out differs at rounding
         level (1e-15): Background() is not idempotent, because the
         chemical equilibrium scales hydrogen's populations in place,
         also between the Background() calls of SOLVE_NE = ITERATION,
         where restoring them would change results at rounding level;
         not in ctest (Q-67)
  freshmem  as fresh, with the memory stores of the background and of the PRD
         weights in each state (RH_TWO_SOLVES_STORE=memory, Q-75 a2, Q-76 b:
         a second solve, a fresh state, the free; no leak, the heap as after
         run 1): every file of rh's but background.dat, brs.out and PRD_*.dat
         identical (none is written), the log says "kept in memory" once per
         state (the background, and each PRD line), the log
         is not compared (it has the size line), no file descriptor
  grow   as other, but from FALA_80 (80 depth points) to FAL-C (82): a
         larger second atmosphere, for the buffers sized by the first
         (Q-67 review: the opacity pool and the per-thread buffers)
  iterate  as atmos with SOLVE_NE = ITERATION (n_e and the background
         iterated; the log compared, chemLastChange included)
  approx  as atmos with PRD_ANGLE_APPROX (Jgas; the driver removes the
         Jgas.dat of run 1, which rh (plane_1d) would read)
  threads  as atmos with N_THREADS = 2 (Q-68 review): the per-thread
         buffers freed; checked for leaks and the heap only, since the
         files at 2 threads differ from the 1-thread reference in the
         last bits (summation order) and background.dat in record order
  refuse  as other with an atmosphere the model was not built for (Q-65,
         LIBRARY.md 3.2), twice: FAL-C with a velocity at one depth, for a
         model built for the static FAL-C ("has velocities, but the model
         was built for a static atmosphere"), and FAL-C without a field
         (STOKES_INPUT none), for a model built with the example's field
         ("has no magnetic field, but the model was built with one"). Run
         1 as for the other modes; run 2 must stop with the refusal
         (RH_E_DATA, exit status 70)
  refusethenother  (Q-86) as other, after an atmosphere the model was not built for
         (FAL-C with a velocity) was refused by rhSetAtmos: the refusal comes before anything is
         cleared, so the state keeps the atmosphere and the solve of run 1 (Q-87 a review; before
         it the state had none and rhInit said so), and the good atmosphere is then set and solved: run 2
         must be what mode other's run 2 is (files, log from the solve on), the refused
         and the good set leave nothing (LeakSanitizer)
  itop  (Q-86) mode atmos with ATMOS_ITOP (the 1-D irradiation of the top, which no
         other test uses; a file longer than needed, as the parser accepts), compared with rh
         with the same file, and a run with the boundary of the descriptor one ray too narrow,
         which rhSetAtmos refuses (RH_E_INPUT with both sizes)
  warmrules  (Q-86) the rules of the departure coefficients b: a warm start with nothing kept
         is refused (RH_E_STATE); b survives a refused rhSetAtmos with keepForWarm and the retry,
         and the warm start then makes the populations b nstar(new) (checked against b derived by
         the driver from the populations of the solve before); a set without keepForWarm after
         a completed solve releases b (a warm start is refused); keepForWarm on an atmosphere of
         another number of depth points is moved onto the new column mass at rhInit (Q-173) and solved. A refused call
         leaves a solved state as it was (an unknown init mode, a descriptor the model was not
         built for): the solve is not redone, the synthesis works and may be repeated. The modes warm*
         check the populations of the warm start too
  warmsame  (Q-86) the same instance and atmosphere, run 2 started warm (rhInit(WARM): the
         populations of run 1's solve as departure coefficients, J kept): it converges
         in at most 2 iterations, to the populations and the spectrum of run 1 within the
         convergence limit
  warmt  FAL-C with T scaled by 1.01 as the second atmosphere, solved cold (mode other)
         and warm: the warm start converges in fewer iterations, to the same spectrum and
         populations within the convergence limit
  warmcold  warmt's warm run 2, then a run 3 that sets the atmosphere of run 1 again and
         starts cold: its files and its log from the solve on are those of rh (a cold start
         after a warm one is a fresh solve, exactly)
  (The mode restart, which restarted from the pops.CA.out of the keyword run in the directory and read it again
  before the second solve, is dropped, Q-122: a TOML run restarts from state.h5, which the other restart tests cover.)

It copies the files each run writes to run1/ and run2/, and marks the
log: "run N: solve" before the solve, "run N: end, status S" after the
run's output and work statistics, then the heap in use. The case is the
1-D example (examples/rhf1d: FAL-C; Ca II active with PRD lines and eleven
passive atoms; the molecules; a 500 G field with FIELD_FREE and the final
formal solution in full Stokes) with a Kurucz line list of its own (the
example's kurucz.input lists none: Atoms/Kurucz/gf06302_1564.kur, the four
lines around 630 nm, so that the line list Background reads is exercised),
one thread, so that every file is deterministic, and PRINT_CPU = FALSE. The
reference is rh (plane_1d) in a directory of its own with the same input (runs/ref;
for other runs/ref_other: FALA_80, the other 1-D FAL model of the same
composition, with the example's constant field on its 80 depth points;
ATMOS_FILE and STOKES_INPUT replaced, everything else the same). The other
atmosphere has the grid flags of the first (static, with a field); a column
that differs in them belongs to Q-65's test, where setting an atmosphere
the model was not built for must be refused.

A mode passes when, for each run:
- the run ended ("run N: end") and nothing in the log reports a problem
  (rhtest.run.log_problem: TERMINATING_ERROR, a sanitizer report, a NaN);
  the sanitizers exit with 99 and UBSan stops at its first error, so that
  neither passes for a status 1 ("not converged"); LeakSanitizer is on
  (Q-68): the driver frees everything at the end and clears its states,
  so that whatever the free path misses is reported;
- the files it wrote are those of the reference and identical to them byte
  for byte (all but out.log and stats.toml, which the driver does not write), both ways:
  a file the reference writes and the run does not, or the other way
  round, fails. In the mode solve the files Background writes and the PRD
  weight files (PRD_*.dat) belong to the atmosphere, which is kept, and
  are not written again; they are compared when the run writes them;
- its log matches the reference's, timings masked and the driver's own
  lines left out: run 1 from the start, run 2 of fresh as a whole, and for
  every mode the part from the solve on, against the reference's log from
  the line where the solve of run 1 begins;
- its exit status equals rh (plane_1d)'s;
- in a build with AddressSanitizer, the heap (Q-68): in use after run 2
  exactly as after run 1 in the modes that solve the same atmosphere
  again (fresh, solve, atmos, iterate, approx, threads; other and grow, with
  another atmosphere, report it; in fresh and freshmem less the blocks of the
  first state's options, tables and model, which its last references freed
  when the driver freed it, a number the driver prints: Q-85 a4), and after the free at most HEAP_RESIDUE
  bytes above the heap before run 1 (56 bytes stay at 1 thread, one
  object of the dynamic loader; 760 at 2 threads, the rest libc's own for
  the thread it keeps, which LeakSanitizer finds reachable). Its allocator counts the bytes the program holds,
  exactly. Elsewhere the heap is reported, not checked: glibc's mallinfo
  counts chunks, not the bytes asked for, and with glibc 2.28 differs
  from run 1 to run 2 by -7776 to +80 bytes where ASan counts none. Its
  per-thread cache, whose chunks mallinfo counts as in use, is switched
  off (GLIBC_TUNABLES glibc.malloc.tcache_count=0): with it the numbers
  move by several kB more, and 72 kB instead of 1744 bytes stay after
  the free.
Before run 2 the driver removes the J files, which
writeSpectrum opens without truncating (B-97, #700): a short or partial J
of run 2 would otherwise keep run 1's tail and compare equal.

On chrysalis 887f3bf only fresh passes. solve differs: two states are kept
from the first solve, rho_prd and the switch of adjustStokesMode to
FULL_STOKES (StokesMode and the polarized profiles), and the work and exit
counters are not reset. atmos and other stopped in the second Background,
which found the passive atoms the first one freed (Q-64 keeps them), then
in chemicalEquilibrium, because the atmosphere reader read the abundances
into a new element table (Q-65: the abundances are model data, read once).
Since Q-65 atmos runs to the end and differs as solve does; other stops in
PRDScatter on the PRD weights of the first atmosphere. Since Q-67 a solve
starts from scratch (freshSolve) and an atmosphere read again drops the
line state of the previous one: solve, atmos and other pass. The review of
Q-67 added grow, iterate and approx; ctest runs every mode but
background, which runs with --modes.
"""

import os
import re
import shutil
import struct
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5cmp, h5out
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import RAN, execute, log_problem, prepare
from rhtest.workdir import WorkDir

MODES = ("fresh", "freshmem", "shared", "sharedmol", "sharedrev", "lines", "solve", "atmos", "other", "grow", "iterate", "approx",
         "threads", "background", "refuse", "refusethenother", "warmsame", "warmt", "warmcold", "warmrules", "itop", "solveinfo")
# Variants: the driver's mode, the keywords of the run directory and of its
# references, and the references of run 1 and run 2
VARIANTS = {
    "freshmem": ("fresh", "ref", "ref"),
    "sharedmol": ("shared", "mol", "mol"),
    "sharedrev": ("shared", "mol", "mol"),
    "grow": ("other", "low", "ref"),
    "iterate": ("atmos", "iterate", "iterate"),
    "approx": ("atmos", "approx", "approx"),
    "threads": ("atmos", "threads", "ref"),
    "refusethenother": ("refusethenother", "ref", "other"),
    "itop": ("atmos", "itop", "itop"),
}
SOLVEINFO = [("NG", [], "CONVERGED"), ("NG", [("N_MAX_ITER", "3")], "LIMIT"), ("FIXED_POINT", [("N_MAX_ITER", "3")], "LIMIT"),
             ("NEWTON_KRYLOV", [], "CONVERGED"), ("NEWTON_KRYLOV", [("N_MAX_ITER", "3")], "LIMIT"),
             ("ANDERSON", [("N_MAX_ITER", "3")], "LIMIT")]
WARM_MODES = ("warmsame", "warmt", "warmcold", "warmrules")
TIGHT = [("ITER_LIMIT", "1.0E-05"), ("N_MAX_ITER", "100")]   # warmt compares two converged solutions: a tight limit
THREADS = [("N_THREADS", "2")]
MOLECULE = [("N_MAX_ITER", "1")]   # with an ACTIVE CO (below): the first iteration is enough
CO_LINES = "../../Molecules/CO/vmax=3_Jmax=49_dv=1_26"
ITERATE = [("SOLVE_NE", "ITERATION")]
ITOP = [("ATMOS_ITOP", "itop.dat")]
ITOP_VALUE, ITOP_DOUBLES = 5.0e-9, 100000   # a constant irradiation, in a file longer than any run needs
APPROX = [("PRD_ANGLE_DEP", "PRD_ANGLE_APPROX")]
REFUSALS = (("moving", "has velocities, but the model was built for a static atmosphere"),
            ("nofield", "has no magnetic field, but the model was built with one"))
# What Background writes (BACKGROUND_FILE and its record file, the analysis
# output of the metals and the molecules), not written again by a solve on
# the same atmosphere, nor are the PRD weight files (PRD_*.dat)
BACKGROUND_FILES = ("background.dat", "brs.out")
MEMORY_ABSENT = ("background.dat", "brs.out")
NOT_OUTPUT = ("out.log", "stats.toml", "run.toml", "convert.log", ".keyword.sha1")   # rh writes the statistics, the driver none (Q-79); the TOML that rh-convert made of the keyword file
OTHER_ATMOS, OTHER_NDEP = "FALA_80", 80
MOVING_ATMOS = "FALC_82_moving.atmos"
FIELD = "FALC_82_500G_45.B"
OTHER_FIELD = "FALA_80_500G_45.B"
KURUCZ = "../../Atoms/Kurucz/gf06302_1564.kur"

# Sanitizer builds: exit with 99 when they report (their default, 1, is
# "not converged" for RH), UBSan stops at its first error. Leaks are
# checked (Q-68): the driver frees everything and clears its states
# before it returns, so LeakSanitizer reports what the free path missed.
os.environ["ASAN_OPTIONS"] = "detect_leaks=1:exitcode=99:halt_on_error=1"
os.environ["UBSAN_OPTIONS"] = "exitcode=99:halt_on_error=1:print_stacktrace=1"
# The heap: glibc's per-thread cache off, so that mallinfo counts only
# what the program holds (see the docstring)
os.environ["GLIBC_TUNABLES"] = ":".join(
    x for x in (os.environ.get("GLIBC_TUNABLES"), "glibc.malloc.tcache_count=0") if x)
SAME_HEAP = ("fresh", "freshmem", "solve", "atmos", "iterate", "approx", "threads")
HEAP_RESIDUE = 4096

argv = sys.argv[1:]
modes = [m for m in MODES if m != "background"]
if "--check-groups" in argv:
    i = argv.index("--check-groups")
    spec = argv[i + 1] if i + 1 < len(argv) else ""
    groups = re.split(r"[|;]", spec)
    listed = [m for g in groups for m in g.split(",") if m]
    missing = [m for m in modes if m not in listed]
    duplicated = sorted({m for m in listed if listed.count(m) > 1})
    unknown = [m for m in dict.fromkeys(listed) if m not in modes]
    if missing or duplicated or unknown:
        sys.exit("--check-groups: the groups are not a partition of the default modes:"
                 + (f" missing {', '.join(missing)};" if missing else "")
                 + (f" duplicated {', '.join(duplicated)};" if duplicated else "")
                 + (f" unknown {', '.join(unknown)};" if unknown else ""))
    print("two_solves groups: ok, " + str(len(listed)) + " modes in " + str(len(groups)) + " groups")
    sys.exit(0)
if "--modes" in argv:
    i = argv.index("--modes")
    value = argv[i + 1] if i + 1 < len(argv) else ""
    modes = list(MODES) if value == "all" else value.split(",")
    del argv[i:i + 2]
    if not modes or any(m not in MODES for m in modes):
        sys.exit(f"--modes: a comma-separated list of {', '.join(MODES)}, or all")
a = parse(required=("twosolves", "rhf1d"), argv=argv)
work = WorkDir(a.src, a.work)
ck = Checker()

KEYWORDS = [("N_THREADS", "1"), ("PRINT_CPU", "FALSE"), ("KURUCZ_DATA", "kurucz.input")]
COPY = ("atoms.input", "molecules.input", "ray.input", FIELD)
TIMING = re.compile(r"\d+\.\d+ s\b")
SOLVE = re.compile(r"^twosolves: run (\d): solve$")
WRITTEN = re.compile(r"^twosolves: run (\d): \d+ files written")
END = re.compile(r"^twosolves: run (\d): end, status (-?\d+)$")
HEAP = re.compile(r"^twosolves: run (\d): heap in use (\d+) bytes$")
DESC = re.compile(r"^twosolves: run (\d): descriptor 0 (open|closed), background file on descriptor (-?\d+)$")
DESC0 = re.compile(r"^twosolves: descriptor 0 (open|closed) at the start$")
HEAP_ANY = re.compile(r"^twosolves: run (\d): heap in use ")
FREED = re.compile(r"^twosolves: freed with the first state: (\d+) bytes ")
HEAP_AT = re.compile(r"^twosolves: heap (before run 1|after free): (\d+) bytes \((\w+)\)$")
TROUBLE = re.compile(r"FATAL|TERMINATING_ERROR|Sanitizer|runtime error")


def active_co(d):
    """CO ACTIVE in molecules.input of the run directory d: its small line
    list (v <= 3, J <= 49, as active_molecules.py), so that the molecule has
    lines (records of its lines, per-thread slots) in the solver's state."""
    with open(os.path.join(a.src, "Molecules", "CO_NLTE.molecule")) as f:
        co = [l for l in f.read().splitlines() if "Molecules/CO/" not in l]
    co.append("  " + CO_LINES)
    with open(os.path.join(d, "co_small.molecule"), "w") as f:
        f.write("\n".join(co) + "\n")
    path = os.path.join(d, "molecules.input")
    with open(path) as f:
        lines = f.read().splitlines()
    out = ["  co_small.molecule   ACTIVE   LTE_POPULATIONS" if "/CO.molecule" in l and not l.lstrip().startswith("#")
           else l for l in lines]
    if out == lines:
        sys.exit(f"{path}: no CO.molecule line to make active")
    with open(path, "w") as f:
        f.write("\n".join(out) + "\n")


def run_dir(name, extra=(), molecule=False):
    keys = {k for k, _ in extra}
    d = prepare(work, name, "rhf1d", [p for p in KEYWORDS if p[0] not in keys] + list(extra),
                copy=COPY)
    if molecule:
        active_co(d)
    with open(os.path.join(d, "kurucz.input"), "w") as f:
        f.write(f"  {KURUCZ}\n")
    if "ATMOS_ITOP" in keys:
        with open(os.path.join(d, "itop.dat"), "wb") as f:   # XDR doubles; the parser reads Nspect x Nrays of them
            f.write(struct.pack(f">{ITOP_DOUBLES}d", *([ITOP_VALUE] * ITOP_DOUBLES)))
    return d


def other_field(d):
    """The example's field (constant B, inclination and azimuth on the 82
    depth points of FAL-C, XDR doubles) on the 80 points of FALA_80."""
    with open(os.path.join(d, FIELD), "rb") as f:
        data = f.read()
    n = len(data) // 24
    blocks = [struct.unpack(f">{n}d", data[8 * n * k:8 * n * (k + 1)]) for k in range(3)]
    if any(len(set(b)) != 1 for b in blocks):
        sys.exit(f"{FIELD} is not constant: cannot carry it to {OTHER_ATMOS}")
    with open(os.path.join(d, OTHER_FIELD), "wb") as f:
        for b in blocks:
            f.write(struct.pack(f">{OTHER_NDEP}d", *([b[0]] * OTHER_NDEP)))


def moving_atmos(d):
    """FAL-C with 1 km/s at its deepest point: an atmosphere with
    velocities, for the refusal case."""
    src = os.path.join(a.src, "Atmos", "FALC_82.atmos")
    with open(src) as f:
        lines = f.read().split("\n")
    rows = [i for i, l in enumerate(lines)
            if not l.startswith("*") and len(l.split()) == 5]
    if len(rows) != 82:
        sys.exit(f"{src}: expected 82 depth rows, found {len(rows)}")
    c = lines[rows[-1]].split()
    c[3] = "1.000000E+00"
    lines[rows[-1]] = "  " + "   ".join(c)
    with open(os.path.join(d, MOVING_ATMOS), "w") as f:
        f.write("\n".join(lines))


def masked(lines):
    return [TIMING.sub("# s", line) for line in lines]


def excerpt(lines, n=8):
    """From the first line that reports trouble, else the last n lines."""
    for i, line in enumerate(lines):
        if TROUBLE.search(line):
            return lines[i:i + n]
    return lines[-n:]


class Reference:
    """rh in a directory of its own: its status, log and output files."""

    def __init__(self, name, extra=(), field=False, molecule=False):
        self.dir = run_dir(name, extra, molecule)
        if field:
            other_field(self.dir)
        before = set(os.listdir(self.dir))
        r = execute(a.rhf1d, self.dir).require(ok=RAN)
        problem = log_problem(os.path.join(self.dir, "out.log"))
        if problem:
            sys.exit(f"rh in {self.dir}: {problem}")
        self.status = r.returncode
        self.log = [l for l in r.stdout.split("\n") if not l.startswith("    Time: wall ")]   # the driver has no timers
        if self.log and self.log[-1] == "":
            self.log.pop()
        self.files = sorted(f for f in os.listdir(self.dir)
                            if os.path.isfile(os.path.join(self.dir, f)) and f not in before
                            and f not in NOT_OUTPUT)


def same_file(d1, d2, f, ignore=("provenance",)):
    """File f of the directories d1 and d2 holds the same: the HDF5 files by value (h5cmp: /provenance is not compared), the
    scratch files (background.dat, brs.out, PRD_*.dat) byte for byte."""
    if f.endswith(".h5"):
        return not h5cmp.diff(os.path.join(d1, f), os.path.join(d2, f), ignore)
    with open(os.path.join(d1, f), "rb") as x, open(os.path.join(d2, f), "rb") as y:
        return x.read() == y.read()


# The memory store of the driver (RH_TWO_SOLVES_STORE) has no index and no scratch file: diagnostics.h5 has no /background
# and no /to_obs (they come from the file store's records, output.background), the rest of it is rh's
MEMORY_IGNORE = ("provenance", "background", "to_obs")


def compare_files(ref, d, sub, optional=(), ignore=("provenance",)):
    """The files of ref against d/sub, both ways; optional files of the
    reference are compared only when d/sub has them. Problems as text."""
    there = set(os.listdir(os.path.join(d, sub))) - set(NOT_OUTPUT)
    if sub != "run1":
        optional = list(optional) + ["brs.out"]   # the file store writes its index copy when it computes the background; a later run of the same directory may find it as it is
    want = [f for f in ref.files if f not in optional or f in there]
    missing = [f for f in want if f not in there]
    extra = sorted(there - set(ref.files))
    differ = [f for f in want
              if f not in missing and not same_file(ref.dir, os.path.join(d, sub), f, ignore)]
    out = []
    if missing:
        out.append(f"missing {', '.join(missing)}")
    if extra:
        out.append(f"not written by rh: {', '.join(extra)}")
    if differ:
        out.append(f"DIFFER {', '.join(differ)}")
    return out


def segments(lines):
    """The log of each run (from the end of the previous run, or the start
    of the log after the mode line, to the files-written line) and its solve
    part (after the solve marker), by run number; the driver's own lines
    left out."""
    whole, solve, mark, start = {}, {}, {}, 1
    own = re.compile(r"^twosolves: ")
    for i, line in enumerate(lines):
        m = SOLVE.match(line)
        if m:
            mark[int(m.group(1))] = i
        m = WRITTEN.match(line)
        if m:
            n = int(m.group(1))
            whole[n] = [x for x in lines[start:i] if not own.match(x)]
            if n in mark:
                solve[n] = [x for x in lines[mark[n] + 1:i] if not own.match(x)]
        if HEAP_ANY.match(line):
            start = i + 1
    return whole, solve


def solve_anchor(ref, first):
    """The first line of run 1's solve that the reference's log has (a
    warning can come before it, at another place in the reference's log),
    so that both are compared from the same line; None if there is none."""
    for line in first or []:
        if line in ref.log and ref.log.count(line) == 1:
            return line
    return None


def compare_log(ref, part, anchor=None):
    """part of a run's log against the reference's log: all of it, or (with
    anchor, the first line of run 1's solve) from the first line equal to
    anchor on. The first difference as text, or ""."""
    if part is None:
        return "not found"
    want = ref.log
    if anchor is not None:
        if anchor not in ref.log:
            return f"rh's log has no line {anchor.strip()!r}"
        want = ref.log[ref.log.index(anchor):]
        if anchor not in part:
            return f"no line {anchor.strip()!r} in this run's solve"
        part = part[part.index(anchor):]
    for k, (x, y) in enumerate(zip(masked(part), masked(want))):
        if x != y:
            return f"line {k + 1} of {len(part)}: {x.strip()!r} where rh has {y.strip()!r}"
    if len(part) != len(want):
        return f"{len(part)} lines, rh's {len(want)}"
    return ""


UNCHANGED = re.compile(r"^twosolves: descriptor unchanged by rhSetAtmos")
CONVERGED = re.compile(r"Converged in (\d+) iterations")
LIMIT = re.compile(r"< ITER_LIMIT = ([0-9.E+-]+)")


def descriptor_notes(lines, n):
    """rhSetAtmos never writes the descriptor of its caller: the driver checksums it
    before and after each call (a change exits at once); n calls are expected."""
    got = sum(bool(UNCHANGED.match(l)) for l in lines)
    notes = []
    if any("rhSetAtmos changed the descriptor" in l for l in lines):
        notes.append("rhSetAtmos changed the descriptor of its caller")
    if got != n:
        notes.append(f"{got} checks of the descriptor, {n} expected")
    return notes


SOLVE_INFO = re.compile(r"^twosolves: run (\d+): solve info: outcome=(\w+) converged=(\d) niter=(\d+) change=(\S+) seconds=(\S+)")
NOT_CONVERGED = re.compile(r"NOT CONVERGED after (\d+) iterations")
NOT_CONVERGED_G = re.compile(r"NOT CONVERGED after \d+ G evaluations")
CONVERGED_BASE = re.compile(r"Converged at base point (\d+)")


MAX_CHANGE = re.compile(r"max change (\S+?),? ")


def solve_info_notes(lines):
    """The solve info that rhSolve leaves (Q-87 a: converged, niter, lastChange, outcome, seconds) against the log of
    the same solve: one info line per 'Converged in N iterations' or 'NOT CONVERGED after N iterations', in
    order, with the same N and the same 'max change' (both printed %.4E), the outcome CONVERGED or LIMIT, and a
    positive wall time. A solve with N_MAX_ITER = 0 logs nothing: its info line is LIMIT, 0, 0, no wall time."""
    infos = [m.groups() for m in map(SOLVE_INFO.match, lines) if m]
    logged = []
    for l in lines:
        m = CONVERGED.search(l) or CONVERGED_BASE.search(l)
        if m:
            logged.append(("CONVERGED", "1", int(m.group(1)), MAX_CHANGE.search(l)))
        m = NOT_CONVERGED.search(l)
        if m:
            logged.append(("LIMIT", "0", int(m.group(1)), MAX_CHANGE.search(l)))
        if NOT_CONVERGED_G.search(l):
            logged.append(("LIMIT", "0", None, MAX_CHANGE.search(l)))   # NEWTON_KRYLOV counts G evaluations, not iterations
    notes = []
    if len(infos) != len(logged):
        return [f"{len(infos)} solve info lines, {len(logged)} solves in the log"]
    for (run, outcome, conv, niter, change, seconds), (want, wantconv, wantn, wantc) in zip(infos, logged):
        if (outcome, conv) != (want, wantconv) or (wantn is not None and int(niter) != wantn):
            notes.append(f"run {run}: solve info {outcome} converged={conv} niter={niter}, the log says {want} after {wantn}")
        if wantc is None:
            notes.append(f"run {run}: the log has no 'max change' to compare the solve info change {change} with")
        elif wantc.group(1) != change:
            notes.append(f"run {run}: solve info change {change}, the log says {wantc.group(1)}")
        if not float(seconds) > 0.0:
            notes.append(f"run {run}: solve info seconds {seconds}: not positive")
    return notes


def iterations(part):
    """The number of iterations in 'Converged in N iterations' of the log lines, None if there is no such line."""
    found = [int(m.group(1)) for m in map(CONVERGED.search, part or []) if m]
    return found[-1] if found else None


def scaled_atmos(d, name, factor):
    """FAL-C with the temperature scaled by factor (the second column of the 82 depth rows)."""
    with open(os.path.join(a.src, "Atmos", "FALC_82.atmos")) as f:
        lines = f.read().split("\n")
    rows = [i for i, l in enumerate(lines) if not l.startswith("*") and len(l.split()) == 5]
    if len(rows) != 82:
        sys.exit(f"FALC_82.atmos: expected 82 depth rows, found {len(rows)}")
    for i in rows:
        c = lines[i].split()
        c[1] = f"{float(c[1]) * factor:.6E}"
        lines[i] = "  " + "   ".join(c)
    with open(os.path.join(d, name), "w") as f:
        f.write("\n".join(lines))


def pops_ids(d):
    """The IDs of the atoms with populations in the state.h5 of the run directory d."""
    return sorted({k.split("/")[2] for k in h5out.keys(d) if k.startswith("state/atoms/") and k.endswith("/n")})


def warm_differences(first, second):
    """The largest relative differences between the output of two runs (directories): the
    spectrum (relative to the peak) and the NLTE populations of every atom
    (relative to the larger of the two, per point). (spectrum, populations) as numbers, or an
    error text."""
    x, y = h5out.array(first, "result/spectrum/I"), h5out.array(second, "result/spectrum/I")
    if x.shape != y.shape:
        return f"the spectra have shapes {x.shape} and {y.shape}"
    spec = float(abs(x - y).max() / abs(x).max())
    worst = 0.0
    for ident in pops_ids(first):
        if ident not in pops_ids(second):
            return f"the populations of {ident} are missing"
        for u, v in zip(h5out.pops(first, ident), h5out.pops(second, ident)):
            m = max(abs(u), abs(v))
            if m > 0:
                worst = max(worst, abs(u - v) / m)
    return spec, worst


POPS_LINE = re.compile(r"^twosolves: warm start populations: deviation from b nstar\(new\) renormalised (\S+), "
                       r"from nstar\(new\) renormalised \(b = 1\) (\S+), max \|b - 1\| (\S+)$")


def warm_pops_notes(name, lines, count=1):
    """The populations that rhInit(WARM) made are b nstar(new), renormalised at each depth to the total
    (the driver derives b from the populations of the solve before, not from the library's capture):
    they agree to rounding, and differ from nstar(new) renormalised (b = 1), so that a lost b is seen."""
    found = [m.groups() for m in map(POPS_LINE.match, lines) if m]
    if len(found) != count:
        return [f"{name}: {len(found)} checks of the warm populations, {count} expected"]
    notes = []
    for dev_b, dev_lte, max_b in found:
        if float(dev_b) > 1e-10:
            notes.append(f"{name}: the warm populations differ from b nstar(new) by {dev_b} (limit 1e-10)")
        if float(dev_lte) < 1e-3 or float(max_b) < 1e-3:
            notes.append(f"{name}: the check cannot tell b from 1: deviation from the LTE start {dev_lte}, max |b - 1| {max_b}")
    return notes


def warm_rules(mode, d):
    """What rhSetAtmos and rhInit do with the departure coefficients (driver mode warmrules): see warmRules in
    twosolves.c. Each step is a line 'warmrule: <step>: <status>: <message>'."""
    scaled_atmos(d, "FALC_82_T101.atmos", 1.01)
    other_field(d)
    moving_atmos(d)
    env = {"RH_TWO_SOLVES": "warmrules", "RH_TWO_SOLVES_ATMOS": "FALC_82_T101.atmos", "RH_TWO_SOLVES_STOKES": FIELD,
           "RH_TWO_SOLVES_REFUSED": MOVING_ATMOS, "RH_TWO_SOLVES_REFUSED_STOKES": FIELD,
           "RH_TWO_SOLVES_OTHER": f"../../Atmos/{OTHER_ATMOS}.atmos", "RH_TWO_SOLVES_OTHER_STOKES": OTHER_FIELD}
    for k in ("RH_TWO_SOLVES_STORE", "RH_TWO_SOLVES_FREE"):
        os.environ.pop(k, None)
    os.environ.update(env)
    r = execute(a.twosolves, d)
    for k in env:
        os.environ.pop(k, None)
    lines = r.stdout.split("\n")
    expected = [("nothing captured", "RH_E_STATE"), ("solve without init", "RH_E_STATE"),
                ("synthesize without init", "RH_E_STATE"), ("second solve", "RH_E_STATE"), ("refused set with keepForWarm", "RH_E_DATA"),
                ("warm after a refused set and a retry", "RH_OK"), ("unknown init mode", "RH_E_INPUT"),
                ("refused set keeps the solved state", "RH_E_DATA"), ("solve after the refusals", "RH_E_STATE"),
                ("synthesize after the refusals", "RH_OK"), ("synthesize repeated", "RH_OK"),
                ("after a set without keepForWarm", "RH_E_STATE"),
                ("other number of depth points", "RH_OK"), ("solve on another number of depth points", "RH_OK")]
    notes = []
    for step, status in expected:
        got = [l for l in lines if l.startswith(f"twosolves: warmrule: {step}: ")]
        if len(got) != 1 or not got[0].startswith(f"twosolves: warmrule: {step}: {status}:"):
            notes.append(f"{step}: expected {status}, got {got or 'nothing'}")
    if r.returncode != 0:
        notes.append(f"twosolves ended with status {r.returncode}:\n      " + "\n      ".join(excerpt(lines)))
    notes += warm_pops_notes(mode, lines)
    notes += descriptor_notes(lines, 8)
    problem = log_problem(os.path.join(d, "out.log"))
    if problem:
        notes.append(f"log: {problem}")
    ck.report(not notes, f"{mode}: warm start refused with nothing kept and after a set without keepForWarm (RH_E_STATE), resampled and solved for another "
              "number of depth points (RH_OK); b survives a refused set; the populations are b nstar(new)" if not notes
              else "\n    " + "\n    ".join(notes), mode)


def warm_mode(mode, d0):
    """The modes with a warm start (Q-86): run 2 starts from the departure coefficients of run 1."""
    if mode == "warmrules":
        return warm_rules(mode, d0)
    notes, info = [], []
    perturbed = "FALC_82_T101.atmos"
    perturbed_env = {"RH_TWO_SOLVES_ATMOS": perturbed, "RH_TWO_SOLVES_STOKES": FIELD}

    def go(name, driver, env, extra=(), need=(1, 2)):
        """twosolves in a directory of its own: (directory, log lines, log of each solve), problems into notes."""
        d = d0 if name == mode else run_dir(name, extra)
        scaled_atmos(d, perturbed, 1.01)
        for k in ("RH_TWO_SOLVES_ATMOS", "RH_TWO_SOLVES_STOKES", "RH_TWO_SOLVES_STORE", "RH_TWO_SOLVES_FREE"):
            os.environ.pop(k, None)
        os.environ["RH_TWO_SOLVES"] = driver
        os.environ.update(env)
        r = execute(a.twosolves, d)
        lines = r.stdout.split("\n")
        ended = {int(m.group(1)): int(m.group(2)) for m in map(END.match, lines) if m}
        if any(n not in ended for n in need) or r.returncode != ended[need[-1]]:
            notes.append(f"{name}: twosolves did not end the runs {need} (status {r.returncode}):\n      " + "\n      ".join(excerpt(lines)))
        problem = log_problem(os.path.join(d, "out.log"))
        if problem:
            notes.append(f"{name}: log: {problem}")
        notes.extend(descriptor_notes(lines, len(need)))
        notes.extend(solve_info_notes(lines))
        if driver == "warm" or driver == "warmcold":
            notes.extend(warm_pops_notes(name, lines))
        if not any(re.match(r"^twosolves: run 2: warm start$", l) for l in lines) and driver != "other":
            notes.append(f"{name}: run 2 did not start warm")
        return d, lines, segments(lines)[1]

    def pair(tag, extra):
        """The perturbed atmosphere solved cold (mode other) and warm, with the keywords extra: the
        iterations of both, and the differences of the two solutions against the convergence limit."""
        warm_dir = d0 if tag == "" else None
        dw, lw, sw = go(mode if tag == "" else mode + tag, "warm", perturbed_env, extra)
        dc, lc, sc = go(mode + tag + "_cold", "other", perturbed_env, extra)
        limits = [float(m.group(1)) for m in map(LIMIT.search, lc) if m]
        limit = limits[-1] if limits else 1e-2
        cold, warm, first = iterations(sc.get(2)), iterations(sw.get(2)), iterations(sw.get(1))
        info.append(f"{'ITER_LIMIT ' + format(limit, '.0e')}: iterations on T x 1.01: cold {cold}, warm {warm} (the first atmosphere: {first})")
        if cold is None or warm is None or not warm < cold:
            notes.append(f"ITER_LIMIT {limit:.0e}: the warm start took {warm} iterations, the cold {cold}: not fewer")
        diff = warm_differences(os.path.join(dc, "run2"), os.path.join(dw, "run2"))
        if isinstance(diff, str):
            notes.append(f"comparison of the solutions: {diff}")
        else:
            info.append(f"differences from the cold solution: spectrum {diff[0]:.1e}, populations {diff[1]:.1e}")
            # (both stop at a change below the limit, so they can differ by a few times it)
            if max(diff) > 5 * limit:
                notes.append(f"the warm and cold solutions differ by more than 5 x ITER_LIMIT = {5 * limit:.0e}: "
                             f"spectrum {diff[0]:.1e}, populations {diff[1]:.1e}")

    if mode == "warmsame":
        d, lines, solve = go(mode, "warm", {})
        first, warm = iterations(solve.get(1)), iterations(solve.get(2))
        limits = [float(m.group(1)) for m in map(LIMIT.search, lines) if m]
        limit = limits[-1] if limits else 1e-2
        info.append(f"iterations: cold {first}, warm {warm}")
        if warm is None or warm > 2:
            notes.append(f"the warm start on the same atmosphere took {warm} iterations, not at most 2 (cold: {first})")
        diff = warm_differences(os.path.join(d, "run1"), os.path.join(d, "run2"))
        if isinstance(diff, str):
            notes.append(f"comparison of the solutions: {diff}")
        else:
            info.append(f"differences from run 1: spectrum {diff[0]:.1e}, populations {diff[1]:.1e}")
            if max(diff) > limit:
                notes.append(f"run 2 differs from run 1 by more than the convergence limit {limit:.0e}: "
                             f"spectrum {diff[0]:.1e}, populations {diff[1]:.1e}")
    elif mode == "warmt":
        pair("", [])
        pair("_tight", TIGHT)
    else:
        d, lines, solve = go(mode, "warmcold", perturbed_env, need=(1, 2, 3))
        info.append(f"iterations: run 1 cold {iterations(solve.get(1))}, run 2 warm on T x 1.01 {iterations(solve.get(2))},"
                    f" run 3 cold {iterations(solve.get(3))}")
        files = compare_files(refs["ref"], d, "run3")
        if files:
            notes.append("run 3 files: " + "; ".join(files))
        anchor = solve_anchor(refs["ref"], solve.get(1))
        diff3 = compare_log(refs["ref"], solve.get(3), anchor) if anchor is not None else "no anchor"
        if diff3:
            notes.append(f"run 3 log from the solve on: {diff3}")
    ok = not notes
    ck.report(ok, f"{mode}: " + ("; ".join(info) if ok else "\n    " + "\n    ".join(notes + info)), mode)


OTHER_KEYWORDS = [("ATMOS_FILE", f"../../Atmos/{OTHER_ATMOS}.atmos"), ("STOKES_INPUT", OTHER_FIELD)]
refs = {"ref": Reference("ref")}
if "other" in modes or "grow" in modes or "refusethenother" in modes:
    refs["other"] = Reference("ref_other", OTHER_KEYWORDS, field=True)
refs["low"] = refs.get("other")
refs["threads"] = refs["ref"]  # not compared: leaks and heap only
if "iterate" in modes:
    refs["iterate"] = Reference("ref_iterate", ITERATE)
if "approx" in modes:
    refs["approx"] = Reference("ref_approx", APPROX)
if "itop" in modes:
    refs["itop"] = Reference("ref_itop", ITOP)

if "sharedmol" in modes or "sharedrev" in modes:
    refs["mol"] = Reference("ref_mol", MOLECULE, molecule=True)

for mode in modes:
    driver, first, second = VARIANTS.get(mode, (mode, "ref", "other" if mode == "other" else "ref"))
    extra = {"mol": MOLECULE, "low": OTHER_KEYWORDS, "iterate": ITERATE, "approx": APPROX,
             "threads": THREADS, "itop": ITOP}.get(first, [])
    d = run_dir(mode, extra, molecule=first == "mol")
    if mode == "lines":
        os.environ["RH_TWO_SOLVES"] = "lines"
        r = execute(a.twosolves, d)
        lines = r.stdout.split("\n")
        before = [l for l in lines if l.startswith("twosolves: lines: Background() before buildBackgroundLines")]
        after = [l for l in lines if l.startswith("twosolves: lines: Background() after buildBackgroundLines")]
        notes = []
        if len(before) != 1 or ": RH_E_STATE: " not in before[0] or "buildBackgroundLines" not in before[0].split(": RH_E_STATE: ", 1)[-1]:
            notes.append("the first Background() did not return RH_E_STATE naming buildBackgroundLines:\n      "
                         + "\n      ".join(before or excerpt(lines)))
        if len(after) != 1 or not after[0].endswith(": RH_OK"):
            notes.append("Background() after buildBackgroundLines did not succeed:\n      "
                         + "\n      ".join(after or excerpt(lines)))
        if r.returncode != 0:
            notes.append(f"twosolves ended with status {r.returncode}")
        problem = log_problem(os.path.join(d, "out.log"))
        if problem:
            notes.append(f"log: {problem}")
        ok = not notes
        ck.report(ok, "lines: " + ("Background() without the lines of the background: RH_E_STATE naming"
                                   " buildBackgroundLines; with them: RH_OK" if ok else "\n    " + "\n    ".join(notes)), mode)
        continue
    if mode in WARM_MODES:
        warm_mode(mode, d)
        continue
    if mode == "solveinfo":
        # the solve info (Q-87 a) of each of the four outer solvers, converged and at the iteration limit,
        # against the log of the same solve (niter and the max change); two runs each
        notes, seen = [], []
        for n, (solver, extra_keys, want) in enumerate(SOLVEINFO):
            dd = run_dir(f"solveinfo{n}", [("SOLVER", solver)] + extra_keys)
            os.environ["RH_TWO_SOLVES"] = "fresh"
            r = execute(a.twosolves, dd)
            lines = r.stdout.split("\n")
            infos = [m.groups() for m in map(SOLVE_INFO.match, lines) if m]
            if len(infos) != 2 or any(i[1] != want for i in infos):
                notes.append(f"SOLVER = {solver} {extra_keys}: expected two solves ending {want}, info lines {[i[1] for i in infos]}")
            notes += [f"SOLVER = {solver} {extra_keys}: {x}" for x in solve_info_notes(lines)]
            seen.append(f"{solver}{' N_MAX_ITER=3' if extra_keys else ''}: " + "/".join(f"{i[3]}" for i in infos))
        # N_MAX_ITER = 0: no iteration, no log line about convergence: LIMIT after 0, change 0
        for n, solver in enumerate(("NG", "ANDERSON")):
            dd = run_dir(f"solveinfo_zero{n}", [("SOLVER", solver), ("N_MAX_ITER", "0")])
            os.environ["RH_TWO_SOLVES"] = "fresh"
            r = execute(a.twosolves, dd)
            infos = [m.groups() for m in map(SOLVE_INFO.match, r.stdout.split("\n")) if m]
            if len(infos) != 2 or any(i[1:5] != ("LIMIT", "0", "0", "0.0000E+00") for i in infos):
                notes.append(f"SOLVER = {solver} N_MAX_ITER = 0: expected LIMIT, 0, change 0 twice, got {[i[1:5] for i in infos]}")
        seen.append("N_MAX_ITER=0: LIMIT/0")
        ck.report(not notes, "solveinfo: " + ("niter " + "; ".join(seen) if not notes else "\n    " + "\n    ".join(notes)), mode)
        continue
    if mode == "refuse":
        # run 2 reads an atmosphere the model was not built for: refused,
        # exit 70; once for each direction of the check
        moving_atmos(d)
        os.environ["RH_TWO_SOLVES"] = "other"
        notes = []
        for case, message in REFUSALS:
            if case == "moving":
                os.environ["RH_TWO_SOLVES_ATMOS"] = MOVING_ATMOS
                os.environ["RH_TWO_SOLVES_STOKES"] = FIELD
            else:
                os.environ["RH_TWO_SOLVES_ATMOS"] = "../../Atmos/FALC_82.atmos"
                os.environ["RH_TWO_SOLVES_STOKES"] = "none"
            r = execute(a.twosolves, d)
            lines = r.stdout.split("\n")
            ended = {int(m.group(1)): int(m.group(2)) for m in map(END.match, lines) if m}
            if 1 not in ended:
                notes.append(f"{case}: run 1 did not end:\n      " + "\n      ".join(excerpt(lines)))
            else:
                files = compare_files(refs["ref"], d, "run1")
                if files:
                    notes.append(f"{case}: run 1 files: " + "; ".join(files))
            if 2 in ended:
                notes.append(f"{case}: run 2 ended: the atmosphere was not refused")
            if r.returncode != 70:
                notes.append(f"{case}: twosolves ended with status {r.returncode}, not 70")
            if not any(message in line for line in lines):
                notes.append(f"{case}: no refusal message:\n      " + "\n      ".join(excerpt(lines)))
        ok = not notes
        ck.report(ok, "refuse: " + ("run 1 identical to rh, run 2 refused (exit 70) for"
                                    " velocities and for a missing field"
                                    if ok else "\n    " + "\n    ".join(notes)), mode)
        continue
    os.environ["RH_TWO_SOLVES"] = driver
    # nothing a mode sets may reach the next one (Q-137: the modes run in groups, in any order)
    for k in ("RH_TWO_SOLVES_STORE", "RH_TWO_SOLVES_FREE", "RH_TWO_SOLVES_ATMOS", "RH_TWO_SOLVES_STOKES",
              "RH_TWO_SOLVES_REFUSED", "RH_TWO_SOLVES_REFUSED_STOKES"):
        os.environ.pop(k, None)
    if mode == "sharedrev":
        os.environ["RH_TWO_SOLVES_FREE"] = "reverse"
    if mode == "freshmem":
        os.environ["RH_TWO_SOLVES_STORE"] = "memory"
    if mode in ("other", "refusethenother"):
        other_field(d)
        os.environ["RH_TWO_SOLVES_ATMOS"] = f"../../Atmos/{OTHER_ATMOS}.atmos"
        os.environ["RH_TWO_SOLVES_STOKES"] = OTHER_FIELD
        if mode == "refusethenother":
            moving_atmos(d)
            os.environ["RH_TWO_SOLVES_REFUSED"] = MOVING_ATMOS
            os.environ["RH_TWO_SOLVES_REFUSED_STOKES"] = FIELD
    elif mode == "grow":
        other_field(d)
        os.environ["RH_TWO_SOLVES_ATMOS"] = "../../Atmos/FALC_82.atmos"
        os.environ["RH_TWO_SOLVES_STOKES"] = FIELD
    r = execute(a.twosolves, d)
    lines = r.stdout.split("\n")
    ended = {int(m.group(1)): int(m.group(2)) for m in map(END.match, lines) if m}
    heap = {int(m.group(1)): int(m.group(2)) for m in map(HEAP.match, lines) if m}
    heap_at = {m.group(1): int(m.group(2)) for m in map(HEAP_AT.match, lines) if m}
    desc = {int(m.group(1)): (m.group(2), int(m.group(3))) for m in map(DESC.match, lines) if m}
    start0 = [m.group(1) for m in map(DESC0.match, lines) if m]
    exact = any(m.group(3) == "asan" for m in map(HEAP_AT.match, lines) if m)
    whole, solve = segments(lines)
    notes = []
    for run in (1, 2):
        ref = refs[second] if run == 2 else refs[first]
        if run not in ended:
            status = (f"signal {-r.returncode}" if r.returncode is not None and r.returncode < 0
                      else f"status {r.returncode}")
            notes.append(f"run {run} did not end (twosolves {status}):\n      "
                         + "\n      ".join(excerpt(lines)))
            break
        if mode == "threads":
            # Leaks and heap only: at 2 threads the files are not those
            # of the 1-thread reference byte for byte (summation order)
            continue
        if mode == "background" and run == 2:
            # Only Background() ran: its files, which must all be there
            there = set(os.listdir(os.path.join(d, "run2")))
            files = [f"missing {f}" for f in BACKGROUND_FILES if f in ref.files and f not in there and f != "brs.out"]
            files += [f"not a file of Background: {f}" for f in sorted(there - set(BACKGROUND_FILES))]
            files += [f"DIFFER {f}" for f in BACKGROUND_FILES
                      if f in there and not same_file(ref.dir, os.path.join(d, "run2"), f)]
            if files:
                notes.append("run 2 files: " + "; ".join(files))
            if ended[run] != ref.status:
                notes.append(f"run {run} exit status {ended[run]}, rh {ref.status}")
            continue
        optional = [f for f in ref.files if f in BACKGROUND_FILES or f.startswith("PRD_")] \
            if mode == "solve" and run == 2 else ()
        if mode == "freshmem":
            # the memory stores write neither background.dat, brs.out nor the PRD weight files:
            # absent, not just optional
            optional = [f for f in ref.files if f in MEMORY_ABSENT or f.startswith("PRD_")]
            written = [f for f in os.listdir(os.path.join(d, f"run{run}"))
                       if f in MEMORY_ABSENT or f.startswith("PRD_")]
            if written:
                notes.append(f"run {run} wrote {', '.join(written)} with the memory store")
        files = compare_files(ref, d, f"run{run}", optional, MEMORY_IGNORE if mode == "freshmem" else ("provenance",))
        if files:
            notes.append(f"run {run} files: " + "; ".join(files))
        if mode == "freshmem":
            continue  # no log comparison: the memory store's size line
        if run == 1 or mode == "fresh":
            diff = compare_log(ref, whole.get(run))
            if diff:
                notes.append(f"run {run} log: {diff}")
        anchor = solve_anchor(ref, solve.get(1))
        diff = compare_log(ref, solve.get(run), anchor) if anchor is not None \
            else "no line of run 1's solve found in rhf1d's log"
        if diff:
            notes.append(f"run {run} log from the solve on: {diff}")
        if ended[run] != ref.status:
            notes.append(f"run {run} exit status {ended[run]}, rh {ref.status}")
    # B-110 (Q-75): a state's background file is its own: it is on a descriptor
    # above 2, and standard input, open at the start, is still open after each run
    for run, (fd0, fdb) in sorted(desc.items()):
        if start0 == ["open"] and fd0 != "open":
            notes.append(f"run {run}: descriptor 0 (standard input) was closed")
        if mode == "freshmem":
            if fdb != -1:
                notes.append(f"run {run}: the memory store has a file on descriptor {fdb}")
        elif fdb <= 2 and start0 == ["open"]:  # with standard input closed, 0 is a free number
            notes.append(f"run {run}: the background file is on descriptor {fdb}")
    if len(desc) != len(ended):
        notes.append(f"descriptor lines for runs {sorted(desc)}, runs ended {sorted(ended)}")
    if len(ended) == 2 and r.returncode != ended[2]:
        # The driver returns the second run's status after freeing the
        # kept model data: an abort there must not pass (Q-64 review)
        notes.append(f"twosolves ended with status {r.returncode} after run 2 reported {ended[2]}")
    if mode == "freshmem":
        kept = sum("Background opacities kept in memory" in line for line in lines)
        if kept != 2:
            notes.append(f"'kept in memory' in the log {kept} times, not once per state")
        prd = sum(bool(re.search(r"PRD weights of \S+ \d+-\d+ kept in memory", line)) for line in lines)
        if prd != 4:
            notes.append(f"'PRD weights of ... kept in memory' in the log {prd} times, not once per line and state")
    problem = log_problem(os.path.join(d, "out.log"))
    if problem and len(ended) == 2:
        notes.append(f"log: {problem}")
    if mode == "itop":
        # the irradiation of the top is part of the descriptor: one ray too narrow is refused with both sizes
        # (the file of a run is longer than it needs, which the parser has always accepted)
        os.environ["RH_TWO_SOLVES_ITOP_PAD"] = "1"
        r2 = execute(a.twosolves, d)
        os.environ.pop("RH_TWO_SOLVES_ITOP_PAD")
        l2 = r2.stdout.split("\n")
        if r2.returncode != 70 or not any(re.search(r"boundary radiation has \d+ wavelengths and \d+ rays, the model has \d+ and \d+", l) for l in l2):
            notes.append(f"a boundary of the wrong size was not refused with both sizes (status {r2.returncode}):\n      "
                         + "\n      ".join(excerpt(l2)))
    notes += descriptor_notes(lines, 3 if mode == "refusethenother" else 1 if mode in ("background", "solve") else 2)
    notes += solve_info_notes(lines)
    if mode == "refusethenother":
        if not any(l.startswith("twosolves: refused: RH_E_DATA: ") and "has velocities" in l for l in lines):
            notes.append("the atmosphere with a velocity was not refused with RH_E_DATA")
        if not any(l.startswith("twosolves: after the refusal: atmosphere kept, initDone 1, solveDone 1") for l in lines):
            notes.append("the refusal did not leave the atmosphere and the solved state of run 1")
    if len(heap) == 2 and len(heap_at) == 2:
        growth = (f"heap in use before run 1 {heap_at['before run 1']} bytes, after run 1"
                  f" {heap[1]}, after run 2 {heap[2]} ({heap[2] - heap[1]:+d}), after the free"
                  f" {heap_at['after free']}"
                  f" ({heap_at['after free'] - heap_at['before run 1']:+d})"
                  + ("" if exact else "; not checked: glibc's count"))
        # a first state freed before the second runs (fresh) gave up the blocks of its options, its
        # tables and its model with its last references (Q-85 a4): the driver says how many bytes
        freed = sum(int(m.group(1)) for m in map(FREED.match, lines) if m)
        if exact and mode in SAME_HEAP and heap[2] != heap[1] - freed:
            notes.append(f"heap grew by {heap[2] - heap[1] + freed} bytes from run 1 to run 2"
                         + (f" (less the {freed} bytes of the blocks the first state freed)" if freed else ""))
        if exact and heap_at["after free"] - heap_at["before run 1"] > HEAP_RESIDUE:
            notes.append(f"heap after the free {heap_at['after free'] - heap_at['before run 1']}"
                         f" bytes above that before run 1 (at most {HEAP_RESIDUE})")
    else:
        growth = "heap in use not reported (no glibc, no ASan)"
    ok = not notes
    same = ("run 1 identical to rh, run 2's Background files identical to rh's"
            if mode == "background" else
            "both runs ended at 2 threads (leaks and heap only)" if mode == "threads" else
            "both runs identical to rh (files, log, exit status)")
    ck.report(ok, f"{mode}: " + (same
                                 if ok else "\n    " + "\n    ".join(notes))
              + f"\n    {growth}", mode)

ck.finish("two_solves", work)
