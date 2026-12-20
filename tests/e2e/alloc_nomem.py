#!/usr/bin/env python3
"""End-to-end test of the allocation failure of the large arrays (Q-103).

usage: alloc_nomem.py --rh PATH --apitest PATH [--src DIR] [--work DIR] [--all] [--jobs N] [--variants LIST] [-v]

Needs a build with RH_ALLOC_FAULTS (cmake -DRH_ALLOC_FAULTS=ON; the default is OFF, and the test is not registered without it).

The library counts its problem-sized allocations (the helpers of src/runtime/alloc.c and allocMatrix*, which name their caller, what = matrix) and can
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
the error estimate of the stop test) and, from Q-144, ng (Ng acceleration, damped PRD), synthmu (a synthesis at the client's mu), stokes (a Zeeman atom in a
field, full Stokes, and mu), actmol (CO active), bgscat (the iteration of the background scattering), tables (an
opacity fudge and a table of wavelengths), hydro (hydrostatic equilibrium, H active), full and fullng (PRD_ANGLE_DEP with
the Imu in memory, a minute a run: restrict them with --routines).

Variants that the API cannot make run the `rh` program (the names with a p: p2d, p3d, pgcheck, pnonice, prays, pstokes1d,
see PROGRAMS): the count run, then the failures at the N chosen as below, each of which must end with status 70 (the
message of a fatal error that names the routine and the bytes), no abort, no signal; there is no retry (the program
exits). --first-only takes only the first N of each allocation site (a slow variant, p3d).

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
from rhtest.run import EXIT_FATAL, RAN, execute, prepare
from rhtest import tomlcases
from rhtest.workdir import WorkDir



extra = argparse.ArgumentParser(add_help=False)
extra.add_argument("--all", action="store_true")
extra.add_argument("--routines", default="", help="only the failures in these allocation routines (comma list), for a slow variant")
extra.add_argument("--first-only", action="store_true", help="only the first failure of each allocation site, in every routine")
extra.add_argument("--jobs", type=int, default=min(8, os.cpu_count() or 1))
extra.add_argument("--variants", default="default,newton,fixed,approx,warm,moving,kurucz,mol,errlim")
extra.add_argument("--no-program", action="store_true", help="leave out the check of the program with one failure (the part after the variants)")
ea, rest = extra.parse_known_args()
a = parse(required=("rhf1d", "apitest"), verbose=True, argv=rest)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)


# The variants of the API client (the names of tests/api/api_test.c, nomem mode) and of the rh program (PROGRAMS, below)
VARIANTS = tuple(ea.variants.split(","))

# The sites that a variant exists for: the count run must have them, and the failure of each must recover
EXPECT = {
    "full": ("memOpen", "PRDAngleScatter"),
    "fullng": ("Redistribute", "PRDAngleScatter"),
    "moving": ("rh->solver->background.backgrrecno",),
    "kurucz": ("rh->model->rlk_lines", "file->record"),
    "mol": ("molecule->mrt", "lines"),
    "errlim": ("y", "gy"),
    "ng": ("Accelerate", "SolveLinearEq", "Redistribute"),
    "synthmu": ("rhRestartRates",),
    "stokes": ("rhRestartRates",),
    "actmol": ("statEquilMolecule", "MolecularProfile"),
    "bgscat": ("bgScatterBefore", "bgScatterIterate"),
    "tables": ("readFudgeTable", "readWaveTable"),
    "hydro": ("solveHydrostatic", "dFMetals"),
    "p2d": ("Formal",),
    "p3d": ("Formal",),
    "pgcheck": ("gcheckRun",),
    "pnonice": ("parseNonIceBytes",),
    "prays": ("rhRestartRates",),
    "pstokes1d": ("backgroundLayout",),
    "pbad": ("problem",),
}


# The routines converted from the aborting allocators to RH_E_NOMEM (Q-141, src/physics; Q-142, src/transfer and src/nlte; Q-143, model, io, numerics, plane1d; Q-144, the rest): every one of them that a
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
    # Q-144: the rest of the library (the lead adjusts the names after the merge)
    "atomDepthArrays", "moleculeDepthArrays", "moleculeAtmosArrays", "molecularAtmosArrays", "Gaunt_ff_readTable",
    "Hminus_bf_readTable", "problem", "readSpecies", "readOutputRays", "fillList", "mirrorTransition",
    "mirrorQuadrature", "copyIndices", "copySpecies", "optionsCopy", "rhMakeSpeciesRecords", "copyPopsRestart",
    "popsOf", "rhStateCreateOnRays", "dupVector", "addBlock", "SolveGTH", "pchipSlopes", "backgroundScratchCreate",
    "Damping", "COcollisions", "firstReport", "distribute_nH", "H2minus_ff_prepare", "H2plus_ff_prepare", "Metal_bf",
    "FMetals", "profileWorker", "prdBlockSizes", "prdAngleBlockSizes", "bgScatterSetup", "tridiagSolve",
    "bgScatterAfter", "negTauColumns", "StokesGrid_init", "Feautrier", "apiInterpItop", "stageTimer",
    # Q-153: the matrices (allocMatrix* name their caller): the functions converted from matrix_*, and the callers that
    # made them with allocMatrix* before
    "Bproject_1D", "Bproject_2D", "Bproject_3D", "parseAtmos1D", "parseAtmos2D", "parseAtmos3D", "parseBoundary2D",
    "parseBoundary3D", "readBarklemTable", "LTEmolecule", "NgInit",
    "solverGammaAlloc", "copyInput", "allocVijSet", "captureOne", "initPRDhTables", "legacyJ", "legacyJgas", "initJgasRows",
    "parseBoundary1D", "assignBoundary_1D", "rhRestartJ", "rhReadStateJ", "rhReadStateJgas",
}

REACHED = set()   # the converted routines that got an injected failure, over the variants


def choose(trace, K, sites):
    """The N of the failures: every one (--all), or the first and the last of each allocation site and a spread of
    the sites with many; the first of each site only for a slow variant (--routines, --first-only), in the
    routines of --routines if given."""
    if ea.all:
        Ns = list(range(1, K + 1))
    else:
        first = bool(ea.routines or ea.first_only)
        chosen = set() if first or K == 0 else {K}
        for ns in sites.values():
            chosen.add(ns[0])
            if first:
                continue
            chosen.add(ns[-1])
            if len(ns) > 6:
                chosen.update(ns[len(ns) * i // 5] for i in range(1, 5))
        Ns = sorted(chosen)
    if ea.routines:
        only = set(ea.routines.split(","))
        rof = {tn: tr for tn, tr, tw, tb in trace}
        Ns = [n for n in Ns if rof.get(n) in only]
    return Ns


def parse_trace(text):
    """(trace [(n, routine, what, bytes)], K) of the RH_ALLOC lines and the RH_ALLOC_COUNT line of text."""
    trace = []
    for line in text.splitlines():
        m = re.search(r"RH_ALLOC (\d+) (\S+) (.+) (\d+)$", line)  # (a message without its newline may precede it)
        if m:
            trace.append((int(m.group(1)), m.group(2), m.group(3), int(m.group(4))))
    m = re.search(r"RH_ALLOC_COUNT: (\d+)", text)
    return trace, int(m.group(1)) if m else 0


def sites_of(trace):
    sites = {}
    for n, routine, what, nbytes in trace:
        sites.setdefault((routine, what), []).append(n)
    return sites


def plan(variant, trace, K):
    """The N of the variant's failures and the checks that the count run has what the variant exists for and that
    every converted routine it reaches gets a failure; prints the routines reached."""
    sites = sites_of(trace)
    Ns = choose(trace, K, sites)
    hit = {r for n, r, w, b in trace if n in Ns}
    only = set(ea.routines.split(",")) if ea.routines else CONVERTED
    for routine in sorted(CONVERTED & {r for r, w in sites} & only):
        ck.check(routine in hit, f"{variant}: an injected failure in the converted routine {routine}")
    for what in EXPECT.get(variant, ()):
        ck.check(any(w == what or r == what for r, w in sites), f"{variant}: the count run has the allocation {what}")
    reached = CONVERTED & hit
    REACHED.update(reached)
    print(f"alloc_nomem: {variant}: K = {K}, {len(sites)} allocation sites, {len(Ns)} runs with a failure")
    print(f"alloc_nomem: {variant} reached: " + ",".join(sorted(reached)))
    return Ns, sites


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
    trace, K = parse_trace(err)
    ck.check(rc == 0 and K > 100 and K == len(trace) and "NOMEM failures=0" in err,
             f"{variant}: the count run has no failure and K problem-sized allocations", f"(status {rc}, K {K}, trace {len(trace)})")
    clean_bytes = open(clean, "rb").read() if os.path.exists(clean) else b""
    ck.check(len(clean_bytes) > 0, f"{variant}: the count run wrote its spectrum")

    # --- which N -----------------------------------------------------------------------------------

    Ns, sites = plan(variant, trace, K)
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


# --- the variants that run the rh program -------------------------------------------------------------------

def sub(text, pattern, repl):
    """re.sub of the one match of pattern (an edit of a run.toml that must find its place)."""
    new, n = re.subn(pattern, repl, text, count=1, flags=re.M)
    assert n == 1, f"alloc_nomem: no place for the edit {pattern!r}"
    return new


def slim(case, ca, iters=1, scatter=None, angles=None, passive=(), active=()):
    """An edit of the TOML text of a tomlcases case: hydrogen passive and `ca` (a Ca II atom file) active, H2 the only
    molecule, `iters` iterations and one PRD iteration (the convergence is not needed), angles = (n_inclination, n_azimuth);
    passive, active: more passive and active atoms (before Ca II)."""
    h = "H_6" if case.startswith("1d") else "H"

    def edit(t):
        t = t[:t.index("[species]")]
        t += '[species]\natoms = [\n  { file = "../../Atoms/%s.atom" },\n' % h
        for p in passive:
            t += '  { file = "../../Atoms/%s.atom" },\n' % p
        for p in active:
            t += '  { file = "../../Atoms/%s.atom", active = true, initial = "zero_radiation" },\n' % p
        t += '  { file = "../../Atoms/%s.atom", active = true, initial = "zero_radiation" },\n' % ca
        t += ']\nmolecules = [\n  { file = "../../Molecules/H2.molecule" },\n]\n'
        t = sub(t, r"^(\[solver\]\nn_max_iter = )\d+", r"\g<1>%d" % iters)
        t = sub(t, r"^(\[prd\]\nn_max_iter = )\d+", r"\g<1>1")
        if scatter is not None:
            t = sub(t, r"^(\[background.scattering\]\nn_max_scatter = )\d+", r"\g<1>%d" % scatter)
        if angles is not None:
            t = sub(t, r"^n_inclination = \d+", "n_inclination = %d" % angles[0])
            t = sub(t, r"^n_azimuth = \d+", "n_azimuth = %d" % angles[1])
        return t
    return edit


def append(text):
    return lambda t: t.rstrip("\n") + "\n\n" + text


def mode_gcheck(t):
    t = sub(t, r'^(geometry = "plane_1d")', r'\g<1>\nmode = "gcheck"')
    return sub(t, r"^\[solver\]", '[solver]\nmethod = "fixed_point"')


RAYS = '[[output.rays]]\nmuz = 0.5\nname = "a"\n\n[[output.rays]]\nmuz = 0.85\n'
STOKES_FIELD = '[polarization]\nmode = "full_stokes"\nfield_file = "field.B"\nb_char_tesla = 0.05\n'


def from_state(t):
    """The second run of a restart: Ca II starts from the populations of state.h5 (the first run's), as do J and the rays."""
    t = sub(t, r'(C\.atom)", active = true, initial = "zero_radiation"', r'\g<1>", initial = "old_populations"')  # C: passive now, from the state (copyPopsRestart of the ray's state)
    t = sub(t, r'initial = "zero_radiation"', 'initial = "old_populations"')
    return t.rstrip("\n") + '\n\n[restart]\nstate_file = "state.h5"\n'


# name: the case of tomlcases, its edits, the arguments of rh, and what the variant needs beyond that:
#   first: edits of a second run that starts from the state.h5 that a first run of the edits above wrote
#   field: make_field.py of this geometry writes field.B (the atmosphere's magnetic field)
#   minK: the least number of allocations that the count run must have; status: those it may end with
PROGRAMS = {
    "p2d": dict(case="2d", edits=[slim("2d", "CaII")]),                                   # the 2-D geometry, PRD
    "p3d": dict(case="3d_run", edits=[slim("3d_run", "CaII_CRD", scatter=1, angles=(1, 1))]),  # the 3-D geometry
    "p2dstokes": dict(case="2d", edits=[slim("2d", "CaII_CRD", scatter=1, angles=(1, 1)), append(STOKES_FIELD)], field="2d"),   # Stokes in 2-D
    "pgcheck": dict(case="1d_nofield", edits=[slim("1d_nofield", "CaII"), mode_gcheck], args=("--steps", "3", "--lag", "1")),
    "pnonice": dict(case="1d_nofield", edits=[slim("1d_nofield", "CaII")],      # the concentrations of a state file
                    second=[append('[chemistry]\nnon_ice = true\nnon_ice_file = "state.h5"\n')]),
    "prays": dict(case="1d_nofield", edits=[slim("1d_nofield", "CaII", active=("C",))],        # [[output.rays]] of a run from a state file
                  second=[from_state, append(RAYS)]),
    "pstokes1d": dict(case="1d", edits=[slim("1d", "CaII"), lambda t: sub(t, r'^mode = "field_free"', 'mode = "full_stokes"')]),   # Stokes, the files of the stores
    "pbad": dict(case="1d_nofield", edits=[slim("1d_nofield", "CaII"), append("[bogus]\nx = 1\n")], minK=0, status=(EXIT_FATAL,)),   # a configuration with a problem
}


def rh_run(d, args, env_extra, timeout=1200):
    env = dict(os.environ)
    env.pop("RH_ALLOC_FAIL_AT", None)
    env.pop("RH_ALLOC_COUNT", None)
    env.update(env_extra)
    r = subprocess.run([os.path.abspath(a.rh), *args, "run.toml"], cwd=d, env=env, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True, timeout=timeout)
    return r.returncode, r.stdout


def program_variant(variant):
    spec = PROGRAMS[variant]
    args = spec.get("args", ())
    d = tomlcases.setup(work, f"nomem_{variant}", spec["case"], "toml", edits=spec["edits"])
    if "field" in spec:   # the magnetic field of the atmosphere (the XDR file of tests/make_field.py)
        atmos = os.path.join(a.src, "Atmos", {"2d": "FALC_03x82.atmos", "3d": "FALC_04x04x82.atmos"}[spec["field"]])
        subprocess.run([sys.executable, os.path.join(a.src, "tests", "make_field.py"), spec["field"], atmos,
                        os.path.join(d, "field.B")], check=True, stdout=subprocess.DEVNULL)
    if "second" in spec:   # a first run writes the state.h5 that the second starts from
        rc, out = rh_run(d, (), {})
        ck.check(rc in RAN and os.path.exists(os.path.join(d, "state.h5")), f"{variant}: the first run writes state.h5", f"(status {rc})\n" + out[-400:])
        text = open(os.path.join(d, "run.toml")).read()
        for edit in spec["second"]:
            text = edit(text)
        with open(os.path.join(d, "run.toml"), "w") as f:
            f.write(text)
    cd = work.join("runs", f"nomem_{variant}_count")
    shutil.rmtree(cd, ignore_errors=True)
    shutil.copytree(d, cd)
    rc, out = rh_run(cd, args, {"RH_ALLOC_COUNT": "2"})
    trace, K = parse_trace(out)
    ck.check(rc in spec.get("status", RAN) and K >= spec.get("minK", 100) and K == len(trace),
             f"{variant}: the program's count run runs to its end (status 1: the iterations do not converge)",
             f"(status {rc}, K {K}, trace {len(trace)})\n" + out[-600:])
    Ns, sites = plan(variant, trace, K)
    routine_of = {n: r for n, r, w, b in trace}

    def one(n):
        rd = work.join("runs", f"nomem_{variant}_n{n}")
        shutil.rmtree(rd, ignore_errors=True)
        shutil.copytree(d, rd)
        rc, out = rh_run(rd, args, {"RH_ALLOC_FAIL_AT": str(n)})
        flat = " ".join(out.split())
        routine = routine_of.get(n, "?")
        problems = []
        if rc != EXIT_FATAL:
            problems.append(f"status {rc}, not {EXIT_FATAL}")
        # a converted routine names itself; the helpers (andersonInit) fail in the message of their caller; allocMatrix* names its caller (Q-153)
        if not re.search(r"TERMINATING_ERROR in routine \S+", flat) or (routine in CONVERTED and routine not in flat):
            problems.append(f"the message does not name the routine {routine}")
        if not re.search(r"\d+ bytes", flat):
            problems.append("no size in the message")
        if "Aborting" in flat or "OUT_OF_MEMORY" in flat:
            problems.append("the abort path of the small allocations is taken")
        if rc != EXIT_FATAL or problems:
            problems.append("end of the output: " + flat[-300:])
        shutil.rmtree(rd, ignore_errors=True)
        return n, problems

    with concurrent.futures.ThreadPoolExecutor(max_workers=ea.jobs) as pool:
        for n, problems in pool.map(one, Ns):
            ck.check(not problems, f"{variant}: N = {n} ({routine_of.get(n, '?')}): the program ends with status 70 and a message "
                                   "with the routine and the bytes", "; ".join(problems))
    return {r for r, w in sites}


routines = set()
for v in VARIANTS:
    routines |= program_variant(v) if v in PROGRAMS else variant_run(v)
print(f"alloc_nomem: {len(routines)} allocation routines failed and recovered: " + ", ".join(sorted(routines)))
print("alloc_nomem: converted routines (Q-141 to Q-144) reached by these variants: " + ", ".join(sorted(REACHED)))
print("alloc_nomem: converted routines (Q-141 to Q-144) not reached by these variants: " + (", ".join(sorted(CONVERTED - REACHED)) or "none"))

if not ea.no_program:
    # --- the program: one failure ------------------------------------------------------------------------------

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
    ptrace = [(int(m.group(1)), m.group(2), m.group(3)) for m in re.finditer(r"^RH_ALLOC (\d+) (\S+) (\S+) ", r0.stdout, re.M)]
    ck.check(r0.returncode in (0, 1) and len(ptrace) > 10, "the program's count run runs to its end (status 1: two iterations do not converge)", f"(status {r0.returncode}, {len(ptrace)} allocations)")
    # the first mean-intensity matrix of initSolution: a large array of a run
    # (Q-153: a matrix of the allocMatrix* family fails in the routine that calls it, with what = "matrix")
    target, troutine = next(((n, routine) for n, routine, what in ptrace if what == "matrix"), (None, None))
    ck.check(target is not None, "the program's count run has an allocMatrix* (what = matrix)")
    if target is not None:
        r1 = program("fail", {"RH_ALLOC_FAIL_AT": str(target)})
        flat = " ".join(r1.stdout.split())
        ck.check(r1.returncode == EXIT_FATAL, "the program ends with status 70 (a fatal error, no abort)", f"(status {r1.returncode})")
        ck.check(troutine in flat and re.search(r"\d+ bytes", flat) is not None and "Could not allocate" in flat,
                 "its message names the routine and the bytes", flat[-300:])
        ck.check("Aborting" not in flat and "OUT_OF_MEMORY" not in flat, "the abort path of the small allocations is not taken")

ck.finish("alloc_nomem", work)
