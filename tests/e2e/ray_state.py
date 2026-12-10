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
 6. the 2-D toy case (FALC_03x82, GL 3x2, 1 thread): two directions, as in 1.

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


def main_edits(case, hybrid):
    e = [('[storage.background]\nstore = "file"\nfile = "background.dat"', '[storage.background]\nstore = "memory"'),
         ('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "memory"'),
         ('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"'),
         ("[data]", '[chemistry]\nsolve_ne = "once"\n\n[data]')]
    if case == "1d_nofield":
        e.append(("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", "[solver]\nn_max_iter = 200\niter_limit = 1.0e-7"))
    if hybrid:
        e.append(('angle_dependence = "averaged"', 'angle_dependence = "approximate"'))
        e.append(('j_file = "J.dat"', 'j_file = "J.dat"\njgas_file = "Jgas.dat"'))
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


def driver(prog_, d, dirs, outdir, order):
    env = dict(os.environ, RH_RAYSTATE_DIRS=",".join(dirs), RH_RAYSTATE_OUTDIR=outdir, RH_RAYSTATE_ORDER=order)
    r = subprocess.run(argv(prog_, "run.toml"), cwd=d, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       text=True, timeout=1200)
    with open(os.path.join(d, f"out-{order}.log"), "w") as f:
        f.write(r.stdout)
    return r


def checksums(r):
    return re.findall(r"raystate: J checksum ([0-9a-f]{16})", r.stdout)


def case(case, hybrid=False):
    label = case + (" hybrid PRD" if hybrid else "")
    geom = tomlcases.geometry(case)
    g = {"plane_1d": "1d", "plane_2d": "2d"}[geom]
    p = prog(a.raystate, g)
    rh = prog(a.rh, g)
    dirs = DIRS[case]
    tag = case + ("_hy" if hybrid else "")

    # --- the main run, by the driver without rays (plain: the reference of the main's files) and with them
    main = tomlcases.setup(work, f"{tag}_main", case, "toml", edits=[main_edits(case, hybrid)])
    r = execute(rh, main, ["run.toml"])
    ck.check(r.ran, f"{label}: the main run ran", f"(status {r.returncode})\n{r.tail(15)}")
    if not r.ran:
        return
    for f in ("J.dat", "pops.CA.out", "radrate.CA.out") + (("Jgas.dat",) if hybrid else ()):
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
    for order, sel in (("seq", dirs[:1]), ("seq", dirs), ("overlap", dirs)):
        d = tomlcases.setup(work, f"{tag}_{order}_{len(sel)}", case, "toml", edits=[main_edits(case, hybrid)])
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


case("1d_nofield")
case("1d_nofield", hybrid=True)
case("2d")
ck.finish("ray_state", work)
