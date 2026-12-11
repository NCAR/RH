#!/usr/bin/env python3
"""End-to-end test of the ray state (Q-80 a): a ray run in a state of its own, built from the
state of a main run in this process.

usage: ray_state.py --rh PATH --raystate PATH [--src DIR] [--work DIR] [-v]

--raystate is the test driver of src/program/raystatetest.c: rh, with ray states built from the
main state after the run (rhRayStateFrom, rhRunRayFrom, rhRayStateFree) for the directions of
RH_RAYSTATE_DIRS, written to RH_RAYSTATE_OUTDIR, one after the other (RH_RAYSTATE_ORDER=seq) or
all built before the first is run (overlap).

The main run is a TOML run of the 1-D toy case (FALC_82, Ca II active, 5 rays; converged to 1e-7),
static, chemistry.solve_ne = "once", one thread, the stores in memory, with output.j_file. A
separate ray run of the same main run (run.mode = "ray" in a copy of its directory, restart.j_file
and the populations and rates of Ca II from its files, its own output.dir, the memory store of the
background) is what the ray state must reproduce, byte for byte (D4 of the design of Q-80):

 1. one direction, and two directions (mu = 0.5 and 0.8) from the same main state, one after
    the other: each file is that of the separate ray run of the direction;
 2. the same with the two states alive at once, and the main state with them (overlap);
 3. the J of the main state is the same before and after the rays (the rays are lent it);
 4. the files of the main run are those of a plain rh run: the driver changes nothing in them;
 5. the same with the hybrid PRD approximation (the Jgas of the main run is copied into the ray);
 6. the 2-D toy case (FALC_03x82, GL 3x2, 1 thread): two directions, as in 1;
 7. a PASSIVE atom with OLD_POPULATIONS in the main (He, from an earlier run that had it ACTIVE),
    the background polarization (J20 lent too), and a main at 2 threads against a ray run at 2
    threads (the slots of the wavelengths are fixed by their number, so a fixed count is bitwise
    deterministic): one direction each, as in 1;
 8. a ray state that fails (RH_RAYSTATE_EXPECT, 2-D, where freeing a geometry that was never made
    crashed): a direction that is no direction (mux = 2) stops rhRayStateFrom, an output directory
    that does not exist stops rhRunRayFrom; each state is freed (ASan: no crash, no leak) and the
    next direction (when it has a good one) is a ray as any other;
 9. negative controls: the driver changes the J, the populations or the rates of the main state
    by 1% (RH_RAYSTATE_BREAK, test driver only) before the rays, and the spectrum must then
    differ from that of the separate ray run: what the equality of 1 shows is that the state
    is what the ray reads.

Not covered: a hydrostatic main (the depth scale of the main, hydrostatic_final's own test:
the ray is closer to the main than a separate ray run, not equal), the Imu of full
angle-dependent PRD (N-78) and 3-D (no 3-D atmosphere small enough for a test).

With the sanitizers of the build (AddressSanitizer, LeakSanitizer) 2 and the frees of 1 are
checked for what the states leave behind or double free.

Python 3 standard library only. Exit status 0 = pass.
"""
import filecmp
import os
import re
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.cli import argv, parse, prog
from rhtest.run import RAN, copy_dir, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d", "raystate"), verbose=True)  # --rh, --raystate
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

DIRS = {"1d_nofield": ["0.5", "0.8"], "2d": ["-0.5:0.7", "0.3:0.9"]}


def edits(*pairs):
    def apply(text):
        for old, new in pairs:
            assert text.count(old) == 1, old
            text = text.replace(old, new, 1)
        return text
    return apply


POL = ("[prd]", "[polarization]\nbackground_polarization = true\n\n[prd]")


def main_edits(case, hybrid, flavor=None):
    e = [('[storage.background]\nstore = "file"\nfile = "background.dat"', '[storage.background]\nstore = "memory"'),
         ('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "memory"'),
         ('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"'),
         ("[data]", '[chemistry]\nsolve_ne = "once"\n\n[data]')]
    if case == "1d_nofield":
        e.append(("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", "[solver]\nn_max_iter = 200\niter_limit = 1.0e-7"))
    if hybrid:
        e.append(('angle_dependence = "averaged"', 'angle_dependence = "approximate"'))
        e.append(('j_file = "J.dat"', 'j_file = "J.dat"\njgas_file = "Jgas.dat"'))
    if flavor == "pol":
        e.append(POL)
    if flavor == "threads2":
        e.append(("threads = 1", "threads = 2"))
    return edits(*e)


def ray_edits(case, mu, hybrid, outdir):
    """The TOML of the main run as a ray run of the direction mu: the restart files of the main
    run, a ray table, the output directory."""
    if case == "1d_nofield":
        ray = f"muz = {mu}"
    else:
        mux, muz = mu.split(":")
        ray = f"mux = {mux}\nmuz = {muz}"
    restart = 'j_file = "J.dat"' + ('\njgas_file = "Jgas.dat"' if hybrid else "")
    e = [("[run]\n", '[run]\nmode = "ray"\n'),
         ("[output]\n", f'[restart]\n{restart}\n\n[ray]\n{ray}\n\n[output]\ndir = "{outdir}"\n')]
    return edits(*e)


def spectra(d):
    return sorted(f for f in os.listdir(d) if f.startswith("spectrum_"))


def driver(prog_, d, dirs, outdir, order, brk=None):
    env = dict(os.environ, RH_RAYSTATE_DIRS=",".join(dirs), RH_RAYSTATE_OUTDIR=outdir, RH_RAYSTATE_ORDER=order)
    if brk:
        env["RH_RAYSTATE_BREAK"] = brk
    r = subprocess.run(argv(prog_, "run.toml"), cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True, timeout=1200)
    with open(os.path.join(d, f"out-{order}{brk or ''}.log"), "w") as f:
        f.write(r.stdout)
    return r


def checksums(r):
    return re.findall(r"raystate: J checksum ([0-9a-f]{16})", r.stdout)


def passive_pops():
    """The earlier run of the passive case: He ACTIVE (Ca II passive), 3 iterations; it leaves pops.HE.out."""
    atoms = [("He", "ACTIVE", "ZERO_RADIATION") if x[0] == "He" else ("CaII", "PASSIVE", "LTE_POPULATIONS")
             if x[0] == "CaII" else x for x in tomlcases.ATOMS_1D]
    d = tomlcases.setup(work, "he_pops", "1d_nofield", "toml", variant={"atoms": atoms},
                        edits=[edits(('[storage.background]\nstore = "file"\nfile = "background.dat"',
                                      '[storage.background]\nstore = "memory"'),
                                     ('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "memory"'),
                                     ('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"'))])
    r = execute(prog(a.rh, "1d"), d, ["run.toml"])
    ck.check(r.ran and os.path.exists(os.path.join(d, "pops.HE.out")), "passive: the earlier run with He ACTIVE ran",
             f"(status {r.returncode})\n{r.tail(15)}")
    return d


def failing(case):
    """A ray state that fails, in the 2-D main: freed, the rest as if nothing had happened."""
    g = {"plane_1d": "1d", "plane_2d": "2d"}[tomlcases.geometry(case)]
    p = prog(a.raystate, g)
    for name, sel, out in (("dir", ["2.0:0.5", DIRS[case][0]], "ok"), ("outdir", DIRS[case][:1], "missing")):
        d = tomlcases.setup(work, f"{case}_fail_{name}", case, "toml", edits=[main_edits(case, False)])
        os.makedirs(os.path.join(d, "raystate"))
        env = dict(os.environ, RH_RAYSTATE_DIRS=",".join(sel), RH_RAYSTATE_EXPECT="fail", RH_RAYSTATE_ORDER="seq",
                   RH_RAYSTATE_OUTDIR=os.path.join(d, "raystate" if out == "ok" else "nodir"))
        r = subprocess.run(argv(p, "run.toml"), cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           text=True, timeout=1200)
        text = {"dir": "mux = 2", "outdir": "does not exist"}[name]
        ck.check(r.returncode in RAN and f"raystate: failed: " in r.stdout and text in r.stdout,
                 f"{case}: failing ray state ({name}): rhRayStateFrom/rhRunRayFrom fail with their message and the state is freed",
                 f"(status {r.returncode})\n{r.stdout[-3000:]}")
        n = len(spectra(os.path.join(d, "raystate")))
        ck.check(n == (1 if out == "ok" else 0), f"{case}: failing ray state ({name}): {n} spectra written")


def case(case, hybrid=False, flavor=None, breaks=()):
    """flavor None: the full set of checks; "passive", "pol", "threads2": one direction (the first), one state;
    breaks: the negative controls, each a driver run of the first direction that must differ from the reference."""
    full = flavor is None
    label = case + (" hybrid PRD" if hybrid else "") + (f" {flavor}" if flavor else "")
    geom = tomlcases.geometry(case)
    g = {"plane_1d": "1d", "plane_2d": "2d"}[geom]
    p = prog(a.raystate, g)
    rh = prog(a.rh, g)
    dirs = DIRS[case] if full else DIRS[case][:1]
    tag = case + ("_hy" if hybrid else "") + (f"_{flavor}" if flavor else "")
    variant = {}
    pre = {}
    if flavor == "passive":
        variant = {"atoms": [("He", "PASSIVE", "OLD_POPULATIONS", "pops.HE.out") if x[0] == "He" else x
                             for x in tomlcases.ATOMS_1D]}
        pre = dict(copy_from=passive_pops(), copy_names=("pops.HE.out",))

    # --- the main run, by the driver without rays (plain: the reference of the main's files) and with them
    main = tomlcases.setup(work, f"{tag}_main", case, "toml", edits=[main_edits(case, hybrid, flavor)], variant=variant,
                           **pre)
    r = execute(rh, main, ["run.toml"])
    ck.check(r.ran, f"{label}: the main run ran", f"(status {r.returncode})\n{r.tail(15)}")
    if not r.ran:
        return
    for f in ("J.dat", "pops.CA.out", "radrate.CA.out") + (("Jgas.dat",) if hybrid else ()) + (
            ("J20.out",) if flavor == "pol" else ()):
        ck.check(os.path.exists(os.path.join(main, f)), f"{label}: the main run wrote {f}")

    # --- the separate ray runs: the reference
    ref = {}
    for mu in dirs:
        rd = copy_dir(work, f"{tag}_ref_{mu.replace(':', '_')}", main)
        os.makedirs(os.path.join(rd, "rayfile"))
        text = open(os.path.join(rd, "run.toml")).read()
        text = ray_edits(case, mu, hybrid, "rayfile")(text)
        # the active atom starts from the populations and rates of the main run
        old = '{ file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" }'
        assert text.count(old) == 1, text
        text = text.replace(old, '{ file = "../../Atoms/CaII.atom", active = true, initial = "old_populations", '
                                 'populations_file = "pops.CA.out", radrate_file = "radrate.CA.out" }')
        with open(os.path.join(rd, "run.toml"), "w") as f:
            f.write(text)
        rr = execute(rh, rd, ["run.toml"])
        ck.check(rr.ran and len(spectra(os.path.join(rd, "rayfile"))) == 1,
                 f"{label}: the separate ray run of mu = {mu} ran", f"(status {rr.returncode})\n{rr.tail(15)}")
        ref[mu] = os.path.join(rd, "rayfile")

    # --- the ray states from the state of the main run: one direction, two in turn, two alive at once
    plain = {f: os.path.join(main, f) for f in ("J.dat", "spectrum.out", "pops.CA.out", "radrate.CA.out")}
    runs = (("seq", dirs[:1]), ("seq", dirs), ("overlap", dirs)) if full else (("seq", dirs[:1]),)
    for order, sel in runs:
        d = tomlcases.setup(work, f"{tag}_{order}_{len(sel)}", case, "toml", edits=[main_edits(case, hybrid, flavor)],
                            variant=variant, **pre)
        out = os.path.join(d, "raystate")
        os.makedirs(out)
        r = driver(p, d, sel, out, order)
        ck.check(r.returncode in RAN and len(spectra(out)) == len(sel),
                 f"{label}: {len(sel)} ray state(s), {order}: the driver ran and wrote the spectra",
                 f"(status {r.returncode})\n{r.stdout[-3000:]}")
        for mu in sel:
            name = spectra(ref[mu])[0]
            ck.check(os.path.exists(os.path.join(out, name)) and
                     filecmp.cmp(os.path.join(out, name), os.path.join(ref[mu], name), shallow=False),
                     f"{label}: {order}, mu = {mu}: the spectrum of the ray state is that of the separate ray run,"
                     " byte for byte")
        c = checksums(r)
        ck.check(len(c) == 2 and c[0] == c[1], f"{label}: {order}, {len(sel)} ray(s): the J of the main state is"
                 " unchanged by the rays", str(c))
        for f in plain:
            ck.check(os.path.exists(os.path.join(d, f)) and filecmp.cmp(os.path.join(d, f), plain[f], shallow=False),
                     f"{label}: {order}: {f} of the run with the driver is that of a plain run")

    # --- negative controls: the main state changed by 1% in what the ray takes from it
    for brk in breaks:
        d = tomlcases.setup(work, f"{tag}_break_{brk}", case, "toml", edits=[main_edits(case, hybrid, flavor)],
                            variant=variant, **pre)
        out = os.path.join(d, "raystate")
        os.makedirs(out)
        r = driver(p, d, dirs[:1], out, "seq", brk)
        name = spectra(ref[dirs[0]])[0]
        ck.check(r.returncode in RAN and os.path.exists(os.path.join(out, name)),
                 f"{label}: break {brk}: the driver ran", f"(status {r.returncode})\n{r.stdout[-3000:]}")
        ck.check(os.path.exists(os.path.join(out, name)) and
                 not filecmp.cmp(os.path.join(out, name), os.path.join(ref[dirs[0]], name), shallow=False),
                 f"{label}: break {brk}: the spectrum of the ray state differs from the separate ray run"
                 " (the control sees what the state hands over)")


case("1d_nofield", breaks=("j", "pops", "rates"))
case("1d_nofield", hybrid=True, breaks=("rates",))
case("2d")
failing("2d")
case("1d_nofield", flavor="passive")
case("1d_nofield", flavor="pol")
case("1d_nofield", flavor="threads2")
ck.finish("ray_state", work)
