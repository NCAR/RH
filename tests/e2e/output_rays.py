#!/usr/bin/env python3
"""End-to-end test of [[output.rays]] (Q-80 b): the rays of a run, each in a state of its own built from the
state of the run, written after the run's own outputs.

usage: output_rays.py --rh PATH [--src DIR] [--work DIR] [-v] [--measure]

The main run is the TOML run of the 1-D toy case (FALC_82, Ca II active, 5 rays; converged to 1e-7), static,
chemistry.solve_ne = "once", one thread, the stores in memory, with output.j (ray_state.py, Q-80 a has the
same). A separate ray run of that main run (run.mode = "ray" in a copy of its directory, restart.state_file =
its state.h5 (J, the populations and rates of Ca II), its own output.dir, the memory store of the background) is
what the in-run ray must reproduce value for value, in rays.h5 (a TOML run writes no XDR file, Q-100; D4 of
the design of Q-80):

 1. the rays of the run (1-D: three directions, the first with a name and the ASCII table; 2-D: two): each group
    of rays.h5 is that of the separate ray run of its direction (so each equals the ray of a single-direction run);
 2. the run's own files are those of the same run without [[output.rays]], but for stats.toml
    and the log; stats.toml of the run with rays has the stage "Ray";
 3. a ray at one of the main run's own quadrature directions, given to full double precision, reproduces
    the main's emergent intensity at that mu (the largest relative difference is printed; tolerance 1e-6);
 4. a stop file present at the start: the run stops after one iteration, the rays are skipped with a warning;
 5. a TOML run with the memory stores and no J in the state leaves no Imu.dat, background.dat or PRD weights files
    and has its rays;
 6. ray mode with [[output.rays]] (two directions) equals two ray runs with [ray];
 7. the errors: at read time (both [ray] and [[output.rays]], a bad name, a bad
    direction, gcheck mode, unknown and misplaced keys) and before the run's work (the same resulting file
    twice, a name that is an output derived from a species) each with its message and no iteration run;
 7b. prd.angle_dependence = "full" (N-78, Q-152): the rays of a run take the main run's angle quadrature as the
    incoming directions of the PRD integral and read its Imu store (1-D, and 2-D with SET_A2): each is the ray of
    a separate ray run from the state.h5 and the Imu.dat of the same main run, value for value, and is
    close to the main run's own ray at its directions (the largest relative difference is printed);
 8. a ray that fails (a wavelength index outside the grid): the run's outputs are complete, the ray's error is
    reported, stats.toml is written and the status is 70, the next rays are not run.

With --measure, one more measurement (not a check): a 1-D main with chemistry.solve_ne = "iteration" and its
in-run ray against a separate ray run (B-112, D4 of the design): the largest relative difference.

Python 3 standard library only. Exit status 0 = pass.
"""
import filecmp
import os
import re
import struct
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5cmp, tomlcases
from rhtest.check import Checker
from rhtest.cli import argv, parse, prog
from rhtest.run import EXIT_FATAL, RAN, copy_dir, execute
from rhtest.workdir import WorkDir

measure = "--measure" in sys.argv
sys.argv = [x for x in sys.argv if x != "--measure"]
a = parse(required=("rhf1d",), verbose=True)  # --rh
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

DIRS = {"1d_nofield": ["0.5", "0.8", "0.3"], "2d": ["-0.5:0.7", "0.3:0.9"]}


def edits(*pairs):
    def apply(text):
        for old, new in pairs:
            assert text.count(old) == 1, old
            text = text.replace(old, new, 1)
        return text
    return apply


def main_edits(case, extra_edits=()):
    e = [('[storage.background]\nstore = "file"\nfile = "background.dat"', '[storage.background]\nstore = "memory"'),
         ('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "memory"'),
         ('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"'),
         ("[data]", '[chemistry]\nsolve_ne = "once"\n\n[data]')]
    if case == "1d_nofield":
        e.append(("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", "[solver]\nn_max_iter = 200\niter_limit = 1.0e-7"))
    return edits(*e, *extra_edits)


def entry(case, mu, name=None, ascii_=False, waves=None):
    """One [[output.rays]] table for the direction mu (1-D: muz; 2-D: "mux:muz")."""
    if case == "1d_nofield":
        t = f"[[output.rays]]\nmuz = {mu}\n"
    else:
        mux, muz = mu.split(":")
        t = f"[[output.rays]]\nmux = {mux}\nmuz = {muz}\n"
    if name is not None:
        t += f'name = "{name}"\n'
    if ascii_:
        t += "ascii_table = true\n"
    if waves is not None:
        t += f"wavelengths = {waves}\n"
    return t


def with_rays(text, tables):
    return text.rstrip("\n") + "\n\n" + "\n".join(tables)


def ray_ref_edits(case, mu, outdir, ascii_=False, store=None, imu=False):
    """The TOML of the main run as a ray run of the direction mu from the files of the main run."""
    if case == "1d_nofield":
        ray = f"muz = {mu}"
    else:
        mux, muz = mu.split(":")
        ray = f"mux = {mux}\nmuz = {muz}"
    if ascii_:
        ray += "\nascii_table = true"
    imu_file = 'imu_file = "Imu.dat"\n' if imu else ""
    e = [("[run]\n", '[run]\nmode = "ray"\n'),
         ("[output]\n", f'[restart]\nstate_file = "state.h5"\n{imu_file}j = true\n\n[ray]\n{ray}\n\n[output]\ndir = "{outdir}"\n')]
    return edits(*e)


def old_pops(text):
    """The active atom starts from the populations and rates of the main run."""
    old = '{ file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" }'
    assert text.count(old) == 1, text
    return text.replace(old, '{ file = "../../Atoms/CaII.atom", active = true, initial = "old_populations" }')


def ref_run(case, main, rh, tag, mu, ascii_=False, imu=False):
    """The separate ray run of the direction mu from the files of main: its output directory."""
    rd = copy_dir(work, f"ref_{tag}_{mu.replace(':', '_')}", main)
    os.makedirs(os.path.join(rd, "rayfile"))
    text = open(os.path.join(rd, "run.toml")).read()
    if "[[output.rays]]" in text:  # a main run with in-run rays: the ray run has its own [ray]
        text = text[:text.index("[[output.rays]]")]
    text = old_pops(ray_ref_edits(case, mu, "rayfile", ascii_, imu=imu)(text))
    with open(os.path.join(rd, "run.toml"), "w") as f:
        f.write(text)
    rr = execute(rh, rd, ["run.toml"])
    ck.check(rr.ran, f"{tag}: the separate ray run of mu = {mu} ran", f"(status {rr.returncode})\n{rr.tail(15)}")
    return os.path.join(rd, "rayfile")


def ray_intensity(d, group):
    """The intensities I of the group of the rays.h5 of directory d"""
    import h5py
    with h5py.File(os.path.join(d, "rays.h5")) as f:
        return f[group]["I"][()].reshape(-1)


def spectra(d):
    """The rays of the rays.h5 of directory d: the groups of the directions"""
    import h5py
    path = os.path.join(d, "rays.h5")
    if not os.path.exists(path):
        return []
    with h5py.File(path) as f:
        return sorted(k for k, v in f.items() if isinstance(v, h5py.Group) and "I" in v)


def ray_same(d1, g1, d2, g2):
    """The ray g1 of the rays.h5 of d1 is the ray g2 of the rays.h5 of d2 (its datasets, and the shared ones
    at the root), value for value"""
    p1, p2 = os.path.join(d1, "rays.h5"), os.path.join(d2, "rays.h5")
    return os.path.exists(p1) and os.path.exists(p2) and not h5cmp.diff_group(p1, g1, p2, g2)


def same(d1, f1, d2, f2):
    return os.path.exists(os.path.join(d1, f1)) and os.path.exists(os.path.join(d2, f2)) and filecmp.cmp(
        os.path.join(d1, f1), os.path.join(d2, f2), shallow=False)


def new_run(tag, case, edit_list, rh, files=(), copy_from=None, args=("run.toml",)):
    d = tomlcases.setup(work, tag, case, "toml", edits=edit_list)
    for f in files:
        open(os.path.join(d, f), "w").close()
    return d, execute(rh, d, list(args))


def failed_run(tag, case, edit_list, rh, text, label, no_run=True):
    """A run that must fail with status 70 and a message that has `text` (a string or a list of them)."""
    d, r = new_run(tag, case, edit_list, rh)
    texts = [text] if isinstance(text, str) else text
    ck.check(r.returncode == EXIT_FATAL and all(t in r.stdout for t in texts), label,
             f"(status {r.returncode}; wanted {texts})\n{r.tail(12)}")
    if no_run:
        ck.check(not os.path.exists(os.path.join(d, "result.h5")) and not os.path.exists(os.path.join(d, "state.h5")),
                 f"{label}: nothing was computed")
    return d


plain_status = {}  # the status of the run without rays, per case


def check_case(case):
    geom = tomlcases.geometry(case)
    g = {"plane_1d": "1d", "plane_2d": "2d"}[geom]
    rh = prog(a.rh, g)
    dirs = DIRS[case]
    ascii_ = (case == "1d_nofield")
    names = {dirs[0]: "mu05"} if case == "1d_nofield" else {}

    # --- the main run without rays: the reference of the files of the run and of the separate ray runs
    plain, r = new_run(f"{case}_plain", case, [main_edits(case)], rh)
    ck.check(r.ran, f"{case}: the main run ran", f"(status {r.returncode})\n{r.tail(15)}")
    if not r.ran:
        return
    plain_status[case] = r.returncode
    ref = {mu: ref_run(case, plain, rh, case, mu, ascii_=(ascii_ and mu in names)) for mu in dirs}

    # --- the run with the rays
    tables = [entry(case, mu, name=names.get(mu), ascii_=(ascii_ and mu in names)) for mu in dirs]
    d, r = new_run(f"{case}_rays", case, [main_edits(case), lambda t: with_rays(t, tables)], rh)
    ck.check(r.returncode in RAN and "Ray 1 of" in r.stdout, f"{case}: the run with {len(dirs)} rays ran",
             f"(status {r.returncode})\n{r.tail(15)}")
    ck.check(r.returncode == plain_status[case], f"{case}: its status is that of the run without rays")
    for mu in dirs:
        rname = spectra(ref[mu])[0]
        got = names.get(mu, rname)
        ck.check(ray_same(d, got, ref[mu], rname),
                 f"{case}: mu = {mu}: the ray of the run ({got}) is the separate ray run's {rname}, value for value")
        if ascii_ and mu in names:
            ck.check(same(d, names[mu] + ".asc", ref[mu], rname + ".asc"),
                     f"{case}: mu = {mu}: the ASCII table of the named ray is <name>.asc, and the separate run's")
    # the run's own files: those of the plain run
    own = sorted(f for f in os.listdir(plain) if f not in ("out.log", "stats.toml", "run.toml") and os.path.isfile(os.path.join(plain, f)))
    got = sorted(f for f in os.listdir(d) if f not in ("out.log", "stats.toml", "run.toml", "rays.h5") and os.path.isfile(os.path.join(d, f))
                 and not f.startswith("spectrum_") and f not in [n + ".asc" for n in names.values()] + list(names.values()))
    ck.check(got == own, f"{case}: the files of the run with rays are those of the run without, and the rays", f"{got}\n{own}")
    for f in own:
        if f.endswith(".h5"):
            # (/provenance holds the configuration, which has the rays in it: the values are compared)
            try:
                from rhtest import quantities
                from rhtest.compare import compare_quantities
                qa, qb = quantities.read_h5_run(plain, [f])[0], quantities.read_h5_run(d, [f])[0]
                res = compare_quantities(qa, qb, exact=True)
                ck.check(not res.differences and not res.missing and res.compared > 0,
                         f"{case}: {f} has the values of the run without rays", str(res.differences[:3] + res.missing[:3]))
            except ImportError:
                print(f"{case}: result.h5 not compared (numpy or h5py is not installed)")
            continue
        ck.check(same(d, f, plain, f), f"{case}: {f} is that of the run without rays")
    check_rays_h5(case, d, dirs, names, ref)
    # the ray file has the row of the main run (Q-113): fresh, from iteration 1 to the last one, exact
    n, rows, exact = h5cmp.segments(os.path.join(d, "rays.h5"))
    nr, rowr, exr = h5cmp.segments(os.path.join(d, "result.h5"))
    ck.check(n == 1 and len(rows) == 1 and rows[0][-1] == "fresh" and rows[0][0] == "1" and int(rows[0][1]) > 1 and exact == 1,
             f"{case}: rays.h5 has the main run's segment: fresh, from iteration 1 to the last, exact = 1", str((n, rows, exact)))
    ck.check(rows == rowr and (n, exact) == (nr, exr), f"{case}: the segments of rays.h5 are those of result.h5", str((rows, rowr)))
    st = open(os.path.join(d, "stats.toml")).read()
    m = re.search(r'label = "Ray"\nlevel = \d+\ncount = (\d+)', st)
    ck.check(m is not None and int(m.group(1)) == len(dirs),
             f"{case}: stats.toml of the run with rays has the stage Ray, counted once per ray ({len(dirs)})",
             str(m and m.group(0)))
    return plain, rh


def check_rays_h5(case, d, dirs, names, ref):
    """rays.h5 has one group per ray, with the intensities I"""
    path = os.path.join(d, "rays.h5")
    ck.check(os.path.isfile(path), f"{case}: rays.h5 is written", "")
    if not os.path.isfile(path):
        return
    import h5py
    with h5py.File(path, "r") as f:
        for mu in dirs:
            rname = spectra(ref[mu])[0]
            group = names.get(mu, rname)
            ck.check(group in f and "I" in f[group], f"{case}: mu = {mu}: rays.h5 has the group {group} with I", str(sorted(f)))


def measure_gauss(plain, rh, case):
    """Test 3: a ray at one of the main run's quadrature directions, given to full double precision."""
    import h5py
    with h5py.File(os.path.join(plain, "result.h5")) as f:
        mu = list(f["rays/mu_z"][()])
        I = f["spectrum/I"][()]          # (wavelength, ray)
    lam = range(I.shape[0])
    # the direction in the middle: its ray in the run with a ray at that mu
    k = 1  # a node off the centre (the middle one is exactly 0.5)
    d, r = new_run("gauss", case, [main_edits(case), lambda t: with_rays(t, [entry(case, repr(float(mu[k])), waves="[]")])], rh)
    ck.check(r.returncode in RAN, "gauss: the run with a ray at a quadrature direction ran",
             f"(status {r.returncode})\n{r.tail(15)}")
    f = spectra(d)
    ck.check(len(f) == 1, "gauss: one ray", str(f))
    if len(f) != 1:
        return
    ray = ray_intensity(d, f[0])
    rel = max(abs(ray[i] - I[i][k]) / abs(I[i][k]) for i in lam)
    ck.report(rel <= 1e-6, f"gauss: mu[{k}] = {mu[k]!r}: the ray of the run against the emergent intensity of the main:"
                           f" largest relative difference {rel:.3e} (tolerance 1e-6)")


def stop_case(rh):
    d, r = new_run("stop", "1d_nofield", [main_edits("1d_nofield"),
                                           lambda t: with_rays(t, [entry("1d_nofield", m) for m in DIRS["1d_nofield"]])],
                   rh, files=("STOP_RH",))
    ck.check(r.returncode in RAN, "stop: a run with the stop file present ended with a status of a stop",
             f"(status {r.returncode})\n{r.tail(15)}")
    ck.check("Stopping iterations because file STOP_RH is present" in r.stdout and r.stdout.count("Iteration") <= 3,
             "stop: the run stopped after one iteration", r.tail(20))
    ck.check("not running the 3 remaining rays" in r.stdout and not spectra(d) and
             r.stdout.count("Stopping iterations because file STOP_RH is present") == 1,
             "stop: the rays are skipped with a warning and none is written", r.tail(20))
    ck.check(os.path.exists(os.path.join(d, "result.h5")) and os.path.exists(os.path.join(d, "stats.toml")),
             "stop: the outputs of the run and stats.toml are written")


def lean_case(rh):
    lean = [edits(("background = true\n", ""), ("metals = true\n", ""),
                  ("radrate = true\n", ""), ("collrate = true\n", ""), ("damping = true\n", ""),
                  ("j = true\n", ""))]
    case = "1d_nofield"
    p, r0 = new_run("lean_plain", case, [main_edits(case)] + lean, rh)
    d, r = new_run("lean", case, [main_edits(case)] + lean + [lambda t: with_rays(t, [entry(case, m) for m in DIRS[case][:2]])], rh)
    ck.check(r0.ran and r.returncode in RAN and len(spectra(d)) == 2, "lean: a memory-store run without a J file has its two rays",
             f"(status {r.returncode})\n{r.tail(15)}")
    left = [f for f in os.listdir(d) if f in ("J.dat", "J20.out", "Imu.dat", "background.dat", "brs.out", "Jgas.dat")
            or f.startswith("PRD_")]
    ck.check(not left, "lean: no J.dat, Imu.dat, background.dat or PRD weights file is left", str(left))
    more = sorted(set(os.listdir(d)) - set(os.listdir(p)))
    ck.check(more == ["rays.h5"], "lean: the rays add their file rays.h5 and no other", str(more))
    ck.check(len(spectra(d)) == 2, "lean: rays.h5 has the two rays", str(spectra(d)))
    ck.check(os.path.exists(os.path.join(d, "result.h5")), "lean: result.h5 is there")


def ray_mode_case(plain, rh, case):
    dirs = DIRS[case]
    tag = f"raymode_{case}"
    rd = copy_dir(work, tag, plain)
    os.makedirs(os.path.join(rd, "rayfile"))
    text = open(os.path.join(rd, "run.toml")).read()
    e = [("[run]\n", '[run]\nmode = "ray"\n'),
         ("[output]\n", '[restart]\nstate_file = "state.h5"\nj = true\n\n[output]\ndir = "rayfile"\n')]
    text = old_pops(edits(*e)(text))
    text = with_rays(text, [entry(case, mu, name=("m" + str(i) if case == "1d_nofield" and i == 1 else None))
                            for i, mu in enumerate(dirs)])
    with open(os.path.join(rd, "run.toml"), "w") as f:
        f.write(text)
    r = execute(rh, rd, ["run.toml"])
    ck.check(r.ran, f"{case}: ray mode with [[output.rays]] ran", f"(status {r.returncode})\n{r.tail(15)}")
    n, rows, exact = h5cmp.segments(os.path.join(rd, "rayfile", "rays.h5"))
    ck.check(n == 1 and len(rows) == 1 and rows[0][-1] == "fresh" and rows[0][:2] == ["0", "0"] and exact == 1,
             f"{case}: ray mode: rays.h5 has one fresh segment with iterations 0 and 0, exact = 1", str((n, rows, exact)))
    for i, mu in enumerate(dirs):
        refd = ref_run(case, plain, rh, f"{case}m", mu)
        rname = spectra(refd)[0]
        got = "m1" if (case == "1d_nofield" and i == 1) else rname
        ck.check(ray_same(os.path.join(rd, "rayfile"), got, refd, rname),
                 f"{case}: ray mode, [[output.rays]] mu = {mu}: the ray is that of the [ray] run, value for value")


def error_cases(rh):
    case = "1d_nofield"
    R = lambda *m: (lambda t: with_rays(t, [entry(case, x) if isinstance(x, str) else x[0] for x in m]))
    one = lambda t: with_rays(t, [entry(case, "0.5")])

    # --- read time
    failed_run("e_both", case, [edits(("[run]\n", '[run]\nmode = "ray"\n'),
                                      ("[output]\n", '[restart]\nstate_file = "state.h5"\nj = true\n\n[ray]\nmuz = 0.5\n\n[output]\n')), one], rh,
               "[ray] and [[output.rays]] are both given", "error: [ray] with [[output.rays]]")
    for tag, nm, text in (("empty", "", "is an empty string"), ("long", "x" * 64, "longer than 63"),
                          ("slash", "a/b", "has a '/'"), ("fixed", "spectrum.out", "is the name of an output of the run"),
                          ("jfile", "J.dat", "is the name of an output of the run"),
                          ("state", "state.h5", "is the name of an output of the run"),
                          ("result", "result.h5", "is the name of an output of the run"),
                          ("diagnostics", "diagnostics.h5", "is the name of an output of the run"),
                          ("rays", "rays.h5", "is the name of an output of the run"),
                          ("flux", "flux.out", "is the name of an output of the run")):
        failed_run(f"e_name_{tag}", case, [lambda t, nm=nm: with_rays(t, [entry(case, "0.5", name=nm)])], rh,
                   text, f"error: name {tag}")
    failed_run("e_name_renamed_h5", case, [edits(("[output]\n", '[output]\nstate_file = "mystate.h5"\n')),
                                           lambda t: with_rays(t, [entry(case, "0.5", name="mystate.h5")])], rh,
               "is the name of an output of the run", "error: name of a renamed state file")
    failed_run("e_dupname", case, [lambda t: with_rays(t, [entry(case, "0.5", name="twin"), entry(case, "0.8", name="twin")])], rh,
               "is the name of output.rays[1] as well", "error: two rays named alike")
    failed_run("e_name_h5root", case, [lambda t: with_rays(t, [entry(case, "0.5", name="lambda")])], rh,
               "is a name at the root of rays.h5", "error: a ray named like a name at the root of rays.h5")
    failed_run("e_range", case, [lambda t: with_rays(t, [entry(case, "1.5")])], rh,
               "output.rays[1].muz = 1.5 does not lie in the interval (0, 1]", "error: muz out of range")
    failed_run("e_nomu", case, [lambda t: with_rays(t, ["[[output.rays]]\nname = \"a\"\n"])], rh,
               "output.rays[1].muz is required in plane_1d", "error: no muz")
    failed_run("e_mux", case, [lambda t: with_rays(t, ["[[output.rays]]\nmuz = 0.5\nmux = 0.1\n"])], rh,
               "output.rays[1].mux is for plane_2d and plane_3d only", "error: mux in plane_1d")
    failed_run("e_key", case, [lambda t: with_rays(t, ["[[output.rays]]\nmuz = 0.5\nfoo = 1\n"])], rh,
               "unknown key \"foo\" in output.rays[1]", "error: unknown key")
    failed_run("e_gcheck", case, [edits(("[run]\n", '[run]\nmode = "gcheck"\n')), one], rh,
               "[[output.rays]] is for run.mode = \"run\" and \"ray\"", "error: [[output.rays]] in gcheck mode")
    failed_run("e_2d", "2d", [lambda t: with_rays(t, ["[[output.rays]]\nmux = 0.9\nmuz = 0.9\n"])], prog(a.rh, "2d"),
               "inconsistent: mux^2 + muz^2", "error: 2-D mux^2 + muz^2 above 1")

    # --- before the work
    failed_run("e_same", case, [main_edits(case), R("0.5", "0.5")], rh,
               "output.rays[1] and output.rays[2] write the same file, \"spectrum_0.50\"",
               "error: two rays of the same direction")
    failed_run("e_samename", case, [main_edits(case), lambda t: with_rays(t, [entry(case, "0.5"), entry(case, "0.8", name="spectrum_0.50")])],
               rh, "write the same file, \"spectrum_0.50\"", "error: a name that is the default name of another ray")
    failed_run("e_asc", case, [main_edits(case), lambda t: with_rays(t, [entry(case, "0.5", ascii_=True), entry(case, "0.8", name="spectrum_0.50.asc")])],
               rh, "write the same file, \"spectrum_0.50.asc\"", "error: a name that is the ASCII table of another ray")
    for tag, nm in (("atom", "atom.CA.out"), ("pops", "pops.CA.out"), ("radrate", "radrate.CA.out")):
        failed_run(f"e_{tag}", case, [main_edits(case), lambda t, nm=nm: with_rays(t, [entry(case, "0.5", name=nm)])], rh,
                   f"the file \"{nm}\" is the name of an output of the run", f"error: name {nm} derived from a species")


def bytes_of(d, f):
    with open(os.path.join(d, f), "rb") as fh:
        return fh.read()


def overwrite_cases(rh, plain):
    """A ray named like a file the configuration names (input, restart, store, atmosphere): refused, the file is
    not touched; the same direction names that collide by rounding."""
    case = "1d_nofield"
    # ray mode, restart.state_file = earlier.h5, the ray named earlier.h5, output in the working directory
    import shutil
    shutil.copy(os.path.join(plain, "state.h5"), os.path.join(plain, "earlier.h5"))
    rd = copy_dir(work, "ow_raymode", plain)
    text = open(os.path.join(rd, "run.toml")).read()
    assert text.count("j = true\n") == 1
    text = text.replace("j = true\n", "")  # (output.j of the main would refuse it at read time)
    e = [("[run]\n", '[run]\nmode = "ray"\n'),
         ("[output]\n", '[restart]\nstate_file = "earlier.h5"\nj = true\n\n[output]\n')]
    text = with_rays(old_pops(edits(*e)(text)), [entry(case, "0.5"), entry(case, "0.8", name="earlier.h5")])
    with open(os.path.join(rd, "run.toml"), "w") as f:
        f.write(text)
    before = bytes_of(rd, "earlier.h5")
    r = execute(rh, rd, ["run.toml"])
    ck.check(r.returncode == EXIT_FATAL and "a restart file" in r.stdout and "output.rays[2]" in r.stdout,
             "overwrite: ray mode, a ray named like restart.state_file is refused", f"(status {r.returncode})\n{r.tail(8)}")
    ck.check(bytes_of(rd, "earlier.h5") == before and not os.path.exists(os.path.join(rd, "rays.h5")),
             "overwrite: earlier.h5 is untouched and no ray ran")
    # run mode: the file store of the background
    d, r = new_run("ow_store", case, [edits(("[solver]\nn_max_iter = 3", "[solver]\nn_max_iter = 3"),
                                             ('file = "background.dat"', 'file = "bg.dat"')),
                                       lambda t: with_rays(t, [entry(case, "0.5", name="bg.dat")])], rh)
    ck.check(r.returncode == EXIT_FATAL and "a store file" in r.stdout and not os.path.exists(os.path.join(d, "bg.dat")),
             "overwrite: run mode, a ray named like storage.background.file is refused before the run", f"(status {r.returncode})\n{r.tail(8)}")
    # the atmosphere file, in the working directory
    d = tomlcases.setup(work, "ow_atmos", case, "toml", edits=[edits(('file = "../../Atmos/FALC_82.atmos"', 'file = "atm.atmos"')),
                                                               lambda t: with_rays(t, [entry(case, "0.5", name="atm.atmos")])])
    import shutil
    shutil.copy(os.path.join(a.src, "Atmos", "FALC_82.atmos"), os.path.join(d, "atm.atmos"))
    before = bytes_of(d, "atm.atmos")
    r = execute(rh, d, ["run.toml"])
    ck.check(r.returncode == EXIT_FATAL and "an input file" in r.stdout and bytes_of(d, "atm.atmos") == before,
             "overwrite: a ray named like the atmosphere file is refused, the file is untouched", f"(status {r.returncode})\n{r.tail(8)}")
    # two directions with the same default name
    failed_run("e_round", case, [main_edits(case), lambda t: with_rays(t, [entry(case, "0.501"), entry(case, "0.504")])], rh,
               "write the same file, \"spectrum_0.50\"", "error: two directions whose default names round to the same")


def ray_mode_failures(rh, plain):
    case = "1d_nofield"
    rd = copy_dir(work, "rm_fail", plain)
    os.makedirs(os.path.join(rd, "rayfile"))
    text = open(os.path.join(rd, "run.toml")).read()
    e = [("[run]\n", '[run]\nmode = "ray"\n'),
         ("[output]\n", '[restart]\nstate_file = "state.h5"\nj = true\n\n[output]\ndir = "rayfile"\n')]
    text = with_rays(old_pops(edits(*e)(text)), [entry(case, "0.5"), entry(case, "0.8", waves="[100000]"), entry(case, "0.3")])
    with open(os.path.join(rd, "run.toml"), "w") as f:
        f.write(text)
    r = execute(rh, rd, ["run.toml"])
    ck.check(r.returncode == EXIT_FATAL and "output.rays[2]" in r.stdout and "Illegal value of wave_index" in r.stdout,
             "ray mode failing ray: status 70 and the message names the ray", f"(status {r.returncode})\n{r.tail(8)}")
    ck.check(not os.path.exists(os.path.join(rd, "rayfile", "rays.h5")) and not os.path.exists(os.path.join(rd, "rayfile", "rays.h5.tmp")),
             "ray mode failing ray: no rays.h5 is left (an incomplete file is not published)",
             str(sorted(os.listdir(os.path.join(rd, "rayfile")))))
    # a bad direction: read time, no file
    text = open(os.path.join(rd, "run.toml")).read().replace("muz = 0.3", "muz = 1.3")
    os.makedirs(os.path.join(rd, "rayfile2"), exist_ok=True)
    text = text.replace('dir = "rayfile"', 'dir = "rayfile2"')
    with open(os.path.join(rd, "run.toml"), "w") as f:
        f.write(text)
    r = execute(rh, rd, ["run.toml"])
    ck.check(r.returncode == EXIT_FATAL and "output.rays[3].muz = 1.3" in r.stdout and not spectra(os.path.join(rd, "rayfile2")),
             "ray mode bad direction: refused at read time, no ray written", f"(status {r.returncode})\n{r.tail(8)}")


def failing_ray(rh):
    case = "1d_nofield"
    d, r = new_run("failray", case, [main_edits(case), lambda t: with_rays(t, [entry(case, "0.5"), entry(case, "0.8", waves="[100000]"),
                                                                          entry(case, "0.3")])], rh)
    ck.check(r.returncode == EXIT_FATAL and "output.rays[2]" in r.stdout and "Illegal value of wave_index" in r.stdout,
             "failing ray: the status is 70 and the message names the ray and its error",
             f"(status {r.returncode})\n{r.tail(12)}")
    ck.check(os.path.exists(os.path.join(d, "result.h5")) and os.path.exists(os.path.join(d, "state.h5")) and
             os.path.exists(os.path.join(d, "stats.toml")), "failing ray: the outputs of the run and stats.toml are written")
    ck.check(not os.path.exists(os.path.join(d, "rays.h5")) and not os.path.exists(os.path.join(d, "rays.h5.tmp")),
             "failing ray: no rays.h5 is left (an incomplete file is not published)", str(sorted(os.listdir(d))))


def full_edits(case, limit):
    """The main run of 7b: full angle-dependent PRD, the stores of main_edits but the Imu in a file (a separate ray
    run reads Imu.dat), 3 Gauss-Legendre rays (1-D) or SET_A2 (2-D), solver.iter_limit limit."""
    e = [('angle_dependence = "averaged"', 'angle_dependence = "full"'),
         ('[storage.background]\nstore = "file"\nfile = "background.dat"', '[storage.background]\nstore = "memory"'),
         ('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "memory"'),
         ("[data]", '[chemistry]\nsolve_ne = "once"\n\n[data]')]
    if case == "1d_nofield":
        e += [("[angles]\nn_rays = 5", "[angles]\nn_rays = 3"),
              ("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", f"[solver]\nn_max_iter = 400\niter_limit = {limit}")]
    else:
        e += [('[angles]\nset = "gl"\nn_inclination = 3\nn_azimuth = 2', '[angles]\nset = "a2"'),
              ("[solver]\nn_max_iter = 2\niter_limit = 1.0e-2", f"[solver]\nn_max_iter = 400\niter_limit = {limit}")]
    return edits(*e)


def full_case(case, rh):
    """7b: [[output.rays]] with prd.angle_dependence = "full"."""
    import h5py
    import numpy as np
    if case == "1d_nofield":
        dirs = ["0.1127016653792583", "0.3", "0.5", "0.8872983346207417"]  # three Gauss-Legendre nodes and one between
        nodes = {0: 0, 2: 1, 3: 2}                                          # direction -> the ray of the main run
    else:
        dirs = ["0.57735026:0.5773502875688769", "-0.57735026:0.5773502875688769"]   # the two rays of SET_A2
        nodes = {0: 0, 1: 1}
    tables = [entry(case, mu) for mu in dirs]
    d, r = new_run(f"{case}_full", case, [full_edits(case, "1.0e-4"), lambda t: with_rays(t, tables)], rh)
    ck.check(r.returncode in RAN and f"Ray {len(dirs)} of" in r.stdout and len(spectra(d)) == len(dirs),
             f"{case}, full: the run with {len(dirs)} rays ran and wrote them", f"(status {r.returncode})\n{r.tail(15)}")
    if len(spectra(d)) != len(dirs):
        return
    with h5py.File(os.path.join(d, "result.h5")) as f:
        I = f["spectrum/I"][()]
    worst = 0.0
    for i, mu in enumerate(dirs):
        refd = ref_run(case, d, rh, f"{case}_full", mu, imu=True)
        rname = spectra(refd)[0]
        ck.check(ray_same(d, rname, refd, rname),
                 f"{case}, full: mu = {mu}: the ray of the run is the separate ray run's {rname} (from state.h5 and Imu.dat), value for value")
        if i in nodes:
            ray = ray_intensity(d, rname).reshape(I[:, nodes[i]].shape)
            worst = max(worst, float(np.max(np.abs(ray - I[:, nodes[i]]) / np.abs(I[:, nodes[i]]))))
    print(f"measure: {case}, full, iter_limit 1e-4: a ray at a direction of the main run against the main run's own ray: "
          f"largest relative difference {worst:.3e}")
    ck.check(worst < 1e-3, f"{case}, full: the in-run ray at a direction of the main run is its ray, to the convergence of the main run ({worst:.2e})")


def measure_iteration(rh):
    """B-112: a main with solve_ne = iteration, its in-run ray against a separate ray run (file store)."""
    case = "1d_nofield"
    ed = [edits(('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "memory"'),
                ('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"'),
                ("[data]", '[chemistry]\nsolve_ne = "iteration"\n\n[data]'),
                ("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", "[solver]\nn_max_iter = 200\niter_limit = 1.0e-7")),
          lambda t: with_rays(t, [entry(case, "0.5")])]
    d, r = new_run("meas_iter", case, ed, rh)
    print(f"measure: main solve_ne = iteration with a ray: status {r.returncode}")
    rd = copy_dir(work, "meas_iter_ref", d)
    os.makedirs(os.path.join(rd, "rayfile"))
    text = open(os.path.join(rd, "run.toml")).read()
    text = text[:text.index("[[output.rays]]")]
    e = [("[run]\n", '[run]\nmode = "ray"\n'),
         ("[output]\n", '[restart]\nstate_file = "state.h5"\nj = true\n\n[ray]\nmuz = 0.5\n\n[output]\ndir = "rayfile"\n'),
         ('solve_ne = "iteration"', 'solve_ne = "none"')]
    text = old_pops(edits(*e)(text))
    with open(os.path.join(rd, "run.toml"), "w") as f:
        f.write(text)
    rr = execute(rh, rd, ["run.toml"])
    print(f"measure: separate ray run: status {rr.returncode}")
    if not (r.ran and rr.ran):
        print(rr.tail(15))
        return
    x = ray_intensity(d, "spectrum_0.50")
    y = ray_intensity(os.path.join(rd, "rayfile"), "spectrum_0.50")
    rel = max(abs(u - v) / abs(u) for u, v in zip(x, y))
    print(f"measure: solve_ne = iteration: largest relative difference of the in-run ray and the separate ray run: {rel:.3e}")


res = {}
for case_ in ("1d_nofield", "2d"):
    out_ = check_case(case_)
    if out_:
        res[case_] = out_
if "1d_nofield" in res:
    plain, rh1 = res["1d_nofield"]
    measure_gauss(plain, rh1, "1d_nofield")
    ray_mode_case(plain, rh1, "1d_nofield")
if "2d" in res:
    plain2, rh2 = res["2d"]
    ray_mode_case(plain2, rh2, "2d")
if "1d_nofield" in res:
    overwrite_cases(prog(a.rh, "1d"), res["1d_nofield"][0])
    ray_mode_failures(prog(a.rh, "1d"), res["1d_nofield"][0])
full_case("1d_nofield", prog(a.rh, "1d"))
if "2d" in res:
    full_case("2d", prog(a.rh, "2d"))
stop_case(prog(a.rh, "1d"))
lean_case(prog(a.rh, "1d"))
error_cases(prog(a.rh, "1d"))
failing_ray(prog(a.rh, "1d"))
if measure:
    measure_iteration(prog(a.rh, "1d"))
ck.finish("output_rays", work)
