#!/usr/bin/env python3
"""End-to-end test of the allocation failure of the large arrays (Q-103).

usage: alloc_nomem.py --rh PATH --apitest PATH [--src DIR] [--work DIR] [--all] [--jobs N] [--variants LIST] [-v]

Needs a build with RH_ALLOC_FAULTS (cmake -DRH_ALLOC_FAULTS=ON; the default is OFF, and the test is not registered without it).

The library counts its problem-sized allocations (the helpers of src/runtime/alloc.c and allocMatrix*) and can
fail one: RH_ALLOC_FAIL_AT=N makes the N-th of the process fail, once; RH_ALLOC_COUNT=2 prints the count and
one line per allocation. The API test client (mode nomem, tests/api/api_test.c, one thread, FAL-C, Ca II active
with PRD) runs the whole chain; a step that fails is reported ("NOMEM stage=...") and made again, from
rh_solver_set_atmos for a failure of the solver steps.

  count run   K allocations, no failure; the spectrum and populations go to a file
  for N       the client reports exactly one failure, RH_E_NOMEM, with the routine in `where` and the size in the
              message, and its retry in the same process gives the spectrum and populations of the count run
              bit for bit
  program     the rh program with one failure: status 70 (a fatal error after its message), the message names
              the routine and the bytes, no abort or signal

The client has variants (the options of the run): default (Anderson, PRD angle-averaged), newton (Newton-Krylov),
fixed (fixed point), approx (PRD_ANGLE_APPROX: Jgas, the hybrid tables), warm (a second atmosphere that keeps b of
the first and starts from it: the warm capture), moving (an atmosphere with velocities: backgrrecno), kurucz (a
short Kurucz line list: rlk_lines), mol (CO with two line lists: the molecule's lines), errlim (solver.error_limit:
the error estimate of the stop test) and, only on request (--variants full, about a minute a run), PRD_ANGLE_DEP
with the Imu in memory.

The N: every one with --all (K runs, a few minutes); by default the first and the last of each allocation site
(routine and variable) and a spread of the sites with many (the background blocks), about 60 runs.

Python 3 standard library only. Exit status 0 = pass.
"""
import argparse
import concurrent.futures
import os
import re
import shutil
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest import run
from rhtest.run import EXIT_FATAL, execute, prepare
from rhtest.workdir import WorkDir



extra = argparse.ArgumentParser(add_help=False)
extra.add_argument("--all", action="store_true")
extra.add_argument("--routines", default="", help="only the failures in these allocation routines (comma list), for a slow variant")
extra.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1))
extra.add_argument("--variants", default="default,newton,fixed,approx,warm,moving,kurucz,mol,errlim")
ea, rest = extra.parse_known_args()
a = parse(required=("rhf1d", "apitest"), verbose=True, argv=rest)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)


VARIANTS = tuple(ea.variants.split(","))

# The sites that a variant exists for: the count run must have them, and the failure of each must recover
EXPECT = {
    "full": ("memOpen",),
    "moving": ("rh->solver->background.backgrrecno",),
    "kurucz": ("rh->model->rlk_lines", "file->record"),
    "mol": ("molecule->mrt", "lines"),
    "errlim": ("y", "gy"),
}


# The routines converted from the aborting allocators to RH_E_NOMEM (Q-141, src/physics; Q-142, src/transfer and src/nlte; Q-143, model, io, numerics, plane1d): every one of them that a
# variant's count run reaches gets at least one injected failure (checked below, whatever the sampling picks), and the
# ones no variant reached are listed at the end.
CONVERTED = {
    "backgroundLayout", "backgroundOpacities", "chemicalEquilibrium", "buildCollisionData", "CollisionRate",
    "addJgasRay", "rlk_prepare", "LTEpops", "LTEpops_elem", "passive_bb", "dFMetals", "Profile", "MolecularProfile",
    "prdIntegrateRange", "PRDScatter", "prdAngleIntegrateRange", "PRDAngleScatter",
    # Q-142: src/transfer and src/nlte
    "gcheckRun", "warmCapture", "initSolutionMode", "Redistribute", "prdSubIterations", "iterateFixedPoint",
    "setupVariables", "errorEstimate", "andersonAlloc", "newtonAlloc", "statEquil", "statEquilMolecule",
    "bgScatterIterate", "bgScatterBefore", "Formal", "alloc_as",
    # Q-143: src/model, src/io (the readers), src/numerics, src/geometry/plane1d
    "SortLambda", "getLambda", "solverSetup", "rhRestartRates", "Accelerate", "SolveLinearEq", "pchipTableInit",
    "parseCollisionData", "parseAtomFile", "parseMoleculeFile", "parseNonIceBytes", "readNonIceFile", "rhReadSpecies",
    "apply", "readPartitionTable", "buildAtom", "atomAtmosArrays", "readAtomicModels", "buildMolecule",
    "readMolecularModels", "readAbundance", "readAbundTable", "readWaveTable", "readFudgeTable", "readKuruczFile",
    "rhReadModelFiles", "solveHydrostatic", "buildAtmos_1D", "convertScales",
}


def client(variant, n, outfile, count=0):
    """Run the client with the injection at n (0: none) and RH_ALLOC_COUNT=count; (returncode, stderr)."""
    env = dict(os.environ)
    env.pop("RH_ALLOC_FAIL_AT", None)
    env.pop("RH_ALLOC_COUNT", None)
    if n:
        env["RH_ALLOC_FAIL_AT"] = str(n)
    if count:
        env["RH_ALLOC_COUNT"] = str(count)
    d = os.path.dirname(outfile)
    r = subprocess.run([a.apitest, "nomem", a.src, outfile, variant], cwd=d, env=env, stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, text=True, timeout=900)
    return r.returncode, r.stderr


def variant_run(variant):
    root = work.join("nomem", variant)
    os.makedirs(root, exist_ok=True)

    # --- the count run -----------------------------------------------------------------------------

    clean = os.path.join(root, "clean.bin")
    rc, err = client(variant, 0, clean, count=2)
    trace = []
    for line in err.splitlines():
        m = re.match(r"RH_ALLOC (\d+) (\S+) (.+) (\d+)$", line)
        if m:
            trace.append((int(m.group(1)), m.group(2), m.group(3), int(m.group(4))))
    m = re.search(r"RH_ALLOC_COUNT: (\d+)", err)
    K = int(m.group(1)) if m else 0
    ck.check(rc == 0 and K > 100 and K == len(trace) and "NOMEM failures=0" in err,
             f"{variant}: the count run has no failure and K problem-sized allocations", f"(status {rc}, K {K}, trace {len(trace)})")
    clean_bytes = open(clean, "rb").read() if os.path.exists(clean) else b""
    ck.check(len(clean_bytes) > 0, f"{variant}: the count run wrote its spectrum")

    # --- which N -----------------------------------------------------------------------------------

    sites = {}
    for n, routine, what, nbytes in trace:
        sites.setdefault((routine, what), []).append(n)
    if ea.all:
        Ns = list(range(1, K + 1))
    else:
        chosen = set() if ea.routines else {K}
        for ns in sites.values():
            chosen.add(ns[0])
            if ea.routines:   # a slow variant: the first of each site only
                continue
            chosen.add(ns[-1])
            if len(ns) > 6:
                chosen.update(ns[len(ns) * i // 5] for i in range(1, 5))
        Ns = sorted(chosen)
    if ea.routines:
        only = set(ea.routines.split(","))
        rof = {tn: tr for tn, tr, tw, tb in trace}
        Ns  = [n for n in Ns if rof.get(n) in only]
    hit = {r for n, r, w, b in trace if n in Ns}
    for routine in sorted(CONVERTED & {r for r, w in sites} & (set(ea.routines.split(",")) if ea.routines else CONVERTED)):
        ck.check(routine in hit, f"{variant}: an injected failure in the converted routine {routine}")
    for what in EXPECT.get(variant, ()):
        ck.check(any(w == what or r == what for r, w in sites), f"{variant}: the count run has the allocation {what}")
    print(f"alloc_nomem: {variant}: K = {K}, {len(sites)} allocation sites, {len(Ns)} runs with a failure")
    routine_of = {n: r for n, r, w, b in trace}

    def one(n):
        out = os.path.join(root, f"n{n}", "r.bin")
        os.makedirs(os.path.dirname(out), exist_ok=True)
        rc, err = client(variant, n, out)
        fails = re.findall(r"NOMEM stage=(\S+) code=(\S+) where=(\S*) message=(.*)", err)
        problems = []
        if rc != 0:
            problems.append(f"client status {rc}")
        if len(fails) != 1:
            problems.append(f"{len(fails)} failures reported")
        else:
            stage, code, where, message = fails[0]
            if code != "RH_E_NOMEM":
                problems.append(f"code {code} at stage {stage} ({where}: {message})")
            if not where:
                problems.append("no routine in the error record")
            if not re.search(r"\d+ bytes|size overflow", message):
                problems.append(f"no size in the message: {message}")
        got = open(out, "rb").read() if os.path.exists(out) else None
        if got != clean_bytes:
            problems.append("the retry's spectrum differs from the clean run's (or was not written)")
        shutil.rmtree(os.path.dirname(out), ignore_errors=True)
        return n, fails[0] if fails else None, problems

    stages = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=ea.jobs) as pool:
        for n, fail, problems in pool.map(one, Ns):
            if fail:
                stages[fail[0]] = stages.get(fail[0], 0) + 1
            ck.check(not problems, f"{variant}: N = {n} ({routine_of.get(n, '?')}): RH_E_NOMEM with routine and size, "
                                   "the retry is bit-identical", "; ".join(problems))
    print("alloc_nomem: " + variant + " failures by stage: " + ", ".join(f"{k} {v}" for k, v in sorted(stages.items())))
    return {r for r, w in sites}


routines = set()
for v in VARIANTS:
    routines |= variant_run(v)
print(f"alloc_nomem: {len(routines)} allocation routines failed and recovered: " + ", ".join(sorted(routines)))
print("alloc_nomem: converted routines (Q-141, Q-142, Q-143) reached by these variants: " + ", ".join(sorted(CONVERTED & routines)))
print("alloc_nomem: converted routines (Q-141, Q-142, Q-143) not reached by these variants: " + (", ".join(sorted(CONVERTED - routines)) or "none"))

# --- the program ---------------------------------------------------------------------------------------

KWS = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("PRINT_CPU", "FALSE"), ("KURUCZ_DATA", "none"),
       ("N_MAX_ITER", "2"), ("N_MAX_SCATTER", "0"), ("N_THREADS", "1"), ("SOLVER", "NG")]
ATOMS = [("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS"), ("../../Atoms/CaII.atom", "ACTIVE", "ZERO_RADIATION")]
COPY = ("molecules.input", "ray.input")


def program(name, env):
    d = prepare(work, name, "rhf1d", KWS, ATOMS, copy=COPY)
    run.convert_keywords(a.rhf1d, d)   # before the fault injection is set: it is for rh, not for rh-convert
    old = {k: os.environ.get(k) for k in env}
    os.environ.update(env)
    try:
        return execute(a.rhf1d, d, timeout=600)
    finally:
        for k, v in old.items():
            if v is None:
                os.environ.pop(k, None)
            else:
                os.environ[k] = v


r0 = program("count", {"RH_ALLOC_COUNT": "2", "RH_ALLOC_FAIL_AT": "0"})
ptrace = [(int(m.group(1)), m.group(2)) for m in re.finditer(r"^RH_ALLOC (\d+) (\S+) ", r0.stdout, re.M)]
ck.check(r0.returncode in (0, 1) and len(ptrace) > 10, "the program's count run runs to its end (status 1: two iterations do not converge)", f"(status {r0.returncode}, {len(ptrace)} allocations)")
# the first mean-intensity matrix of initSolution: a large array of a run
target = next((n for n, routine in ptrace if routine == "allocMatrixDouble"), None)
ck.check(target is not None, "the program's count run has an allocMatrixDouble")
if target is not None:
    r1 = program("fail", {"RH_ALLOC_FAIL_AT": str(target)})
    flat = " ".join(r1.stdout.split())
    ck.check(r1.returncode == EXIT_FATAL, "the program ends with status 70 (a fatal error, no abort)", f"(status {r1.returncode})")
    ck.check("allocMatrixDouble" in flat and re.search(r"\d+ bytes", flat) is not None and "Could not allocate" in flat,
             "its message names the routine and the bytes", flat[-300:])
    ck.check("Aborting" not in flat and "OUT_OF_MEMORY" not in flat, "the abort path of the small allocations is not taken")

ck.finish("alloc_nomem", work)
