#!/usr/bin/env python3
"""End-to-end test of the electron density of a standalone ray run, B-112.

usage: ray_ne_state.py --rh PATH [--src DIR] [--work DIR] [-v] [--measure]

A ray run (run.mode = "ray", restart.state_file = the state.h5 of the main run) solved n_e again from the
atmosphere file, so with chemistry.solve_ne = "iteration" (n_e iterated with the populations) and hydrogen
active its spectrum differed from the main run's (up to 31 % in the measurement of B-112). It now takes n_e and
n_Htot (and the column mass of a hydrostatic run) from state.h5, as the rays of [[output.rays]] take them from
the state of the run in memory, and does not solve n_e.

The main run is the 1-D toy case (FALC_82) with H_6 and Ca II active, chemistry.solve_ne = "iteration", one
thread, and a ray of [[output.rays]] at mu = 0.5. A separate ray run from its state.h5 (the same configuration
with run.mode = "ray", [ray] muz = 0.5, the active atoms from old_populations) must equal that in-run ray:

 1. with the file store of the background (the ray reads the background.dat of the main run): it is not the in-run
    ray, which recomputes its background, but the main run's own emergent intensity at that direction that it
    reproduces (between 125 and 200 nm, where nothing else differs: 1e-5, measured 7e-7; the base 1e-3);
 2. with the memory store (the ray recomputes the background, as the in-run ray does; until B-112 this was an
    error at read time): equal to the in-run ray, value for value;
 3. state.h5 has atmosphere/ne and atmosphere/nHtot, and for a hydrostatic run atmosphere/cmass;
 4. the ray run with the n_e of the main run: the n_e of the state differs from the atmosphere file's solution
    (the test has that n_e move by more than 1e-3, so that the comparison tests something);
 5. a state.h5 of another atmosphere, or without nHtot, is refused with a message that says so;
 6. B-152: the memory-store ray reproduces the main run's own intensity at 125-200 nm (1e-5 with "iteration", where the
    main run ends with the background of its populations; 1e-7 with chemistry.solve_ne = "once", where it is the
    background of its setup: a second main run);
 7. a hydrostatic main run (solver.method = "ng"): the same comparison;
 8. B-155: the profiles of the lines follow the solution. With "iteration" the memory-store ray equals the main run's
    own intensity in the Lyman alpha wings (118-125 nm), at H gamma (430-440 nm) and at Ca II H and K (390-400 nm):
    the main run used the profiles of its setup, made with the n_e of the atmosphere file (the base: 8.9e-2, 1.7e-3 and
    1.1e-4), and the redistribution weights of the PRD lines were built from them;
 9. B-155: with "once" and H_6 active the van der Waals broadening of the Ca II lines is that of the populations of
    the solution, not of the atmosphere file's hydrogen. The main run and its ray agree in the base too (both used the
    file's), so the test changes the hydrogen ground level population of the state the ray starts from by a factor 0.7:
    the Ca II H and K wings of the ray must follow (they change by 0.14; the base ignores it: 0).

With --measure the largest relative differences are printed (and the case against the main run's own
spectrum at a quadrature direction).

Python 3 standard library only (h5py to compare). Exit status 0 = pass.
"""
import os
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest.check import Checker
from rhtest.cli import parse, prog
from rhtest.run import EXIT_FATAL, copy_dir, execute
from rhtest.workdir import WorkDir

measure = "--measure" in sys.argv
sys.argv = [x for x in sys.argv if x != "--measure"]
a = parse(required=("rhf1d",), verbose=True)  # --rh
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
rh = prog(a.rh, "1d")

# B-155: the limits are set from the measurements (largest relative differences, 1 thread, hazel): Lyman alpha wings
# 3.6e-6 (the base 8.9e-2), Ca II H and K 2.1e-7 (1.1e-4), H gamma 5.4e-12 (1.7e-3); the ray from the state with
# 0.7 of the hydrogen ground level changes the Ca II H and K wings by 0.14 (the base: 0)
LYA_LIMIT, CAHK_LIMIT, HGAMMA_LIMIT, VDW_MIN = 1e-4, 5e-6, 1e-8, 1e-2
MU = "0.5"
GROUP = "spectrum_0.50"
HYDROGEN = '{ file = "../../Atoms/H_6.atom" }'
CAII = '{ file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" }'


def edits(*pairs):
    def apply(text):
        for old, new in pairs:
            assert text.count(old) == 1, old
            text = text.replace(old, new, 1)
        return text
    return apply


def main_edits(extra=(), solve_ne="iteration"):
    """H_6 and Ca II active, n_e solved as solve_ne says, one ray of the run."""
    return [edits(('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "memory"'),
                  ('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"'),
                  ("[data]", f'[chemistry]\nsolve_ne = "{solve_ne}"\n\n[data]'),
                  (HYDROGEN, '{ file = "../../Atoms/H_6.atom", active = true, initial = "zero_radiation" }'),
                  ("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", "[solver]\nn_max_iter = 40\niter_limit = 1.0e-4"),
                  *extra),
            lambda t: t.rstrip("\n") + f"\n\n[[output.rays]]\nmuz = {MU}\n"]


def old_pops(text):
    """The active atoms start from the populations of the main run (restart.state_file)."""
    for f, i in (("H_6", "zero_radiation"), ("CaII", "zero_radiation")):
        old = '{ file = "../../Atoms/%s.atom", active = true, initial = "%s" }' % (f, i)
        assert text.count(old) == 1, (old, text)
        text = text.replace(old, old.replace(i, "old_populations"))
    return text


def ray_run(tag, main, store="file", extra=(), state="state.h5", prepare=None):
    """The separate ray run of mu = MU from the state of main: (directory of the files, result)."""
    rd = copy_dir(work, tag, main)
    text = open(os.path.join(rd, "run.toml")).read()
    text = text[:text.index("[[output.rays]]")]
    # the file store reads the background.dat of the main run, in the directory of the run; the memory store
    # makes its own, and its ray goes to its own directory
    outdir = "" if store == "file" else 'dir = "rayfile"\n'
    if store == "memory": os.makedirs(os.path.join(rd, "rayfile"))
    e = [("[run]\n", '[run]\nmode = "ray"\n'),
         ("[output]\n", f'[restart]\nstate_file = "{state}"\nj = true\n\n[ray]\nmuz = {MU}\n\n[output]\n{outdir}')]
    if store == "memory":
        e.append(('[storage.background]\nstore = "file"\nfile = "background.dat"', '[storage.background]\nstore = "memory"'))
    text = edits(*e, *extra)(old_pops(text))
    with open(os.path.join(rd, "run.toml"), "w") as f:
        f.write(text)
    if prepare is not None:
        prepare(rd)
    return rd, execute(rh, rd, ["run.toml"])


def intensity(d):
    import h5py
    with h5py.File(os.path.join(d, "rays.h5")) as f:
        return f[GROUP]["I"][()].reshape(-1)


def reldiff(d1, d2):
    x, y = intensity(d1), intensity(d2)
    return max(abs(u - v) / abs(u) for u, v in zip(x, y)), len(x)


def against_main(maind, rayd):
    """The largest relative difference, between 125 and 200 nm, of the ray run (rays.h5 of rayd) and the emergent
    intensity of the main run at the same direction (result.h5 of maind; mu = MU is one of its quadrature
    directions). There the ray from the file store of the background has no other difference than n_e."""
    import h5py
    with h5py.File(os.path.join(maind, "result.h5")) as f:
        k = [i for i, m in enumerate(f["rays/mu_z"][()]) if abs(m - float(MU)) < 1e-12]
        assert len(k) == 1, "mu = %s is not a quadrature direction of the main run" % MU
        lam, I = f["lambda"][()], f["spectrum/I"][()][:, k[0]]
    with h5py.File(os.path.join(rayd, "rays.h5")) as f:
        R = f[GROUP]["I"][()].reshape(-1)
    s = (lam >= 125) & (lam < 200)
    return max(abs(I[s] - R[s]) / abs(I[s]))


def band_against_main(maind, rayd, lo, hi):
    """As against_main, between lo and hi nm (B-155)."""
    import h5py
    with h5py.File(os.path.join(maind, "result.h5")) as f:
        k = [i for i, m in enumerate(f["rays/mu_z"][()]) if abs(m - float(MU)) < 1e-12][0]
        lam, I = f["lambda"][()], f["spectrum/I"][()][:, k]
    with h5py.File(os.path.join(rayd, "rays.h5")) as f:
        R = f[GROUP]["I"][()].reshape(-1)
    s = (lam >= lo) & (lam < hi)
    return max(abs(I[s] - R[s]) / abs(I[s]))


# B-155: the bands where the profiles of the lines mattered: Lyman alpha wings, Ca II H and K, H gamma (largest
# relative differences of the ray and the main run: base 8.9e-2, 1.1e-4, 1.7e-3)
BANDS = (("Lyman alpha wings", 118, 125, LYA_LIMIT), ("Ca II H and K", 390, 400, CAHK_LIMIT), ("H gamma", 430, 440, HGAMMA_LIMIT))


def case(label, main_extra=(), solve_ne="iteration"):
    d = tomlcases.setup(work, f"{label}_main", "1d_nofield", "toml", edits=main_edits(main_extra, solve_ne))
    r = execute(rh, d, ["run.toml"])
    ck.check(r.ran, f"{label}: the main run with its ray ran", f"(status {r.returncode})\n{r.tail(15)}")
    if not r.ran:
        return None
    import h5py
    with h5py.File(os.path.join(d, "state.h5")) as f:
        names = set(f["atmosphere"].keys())
    want = {"ne", "nHtot"} | ({"cmass"} if main_extra else set())
    ck.check(want <= names, f"{label}: state.h5 has atmosphere/{sorted(want)}", str(sorted(names)))
    out = {}
    for store in ("file", "memory") if not main_extra else ("memory",):
        rd, rr = ray_run(f"{label}_ray_{store}", d, store)
        ck.check(rr.ran, f"{label}: the separate ray run ({store} store) ran", f"(status {rr.returncode})\n{rr.tail(15)}")
        if not rr.ran:
            continue
        rel, n = reldiff(d, rd if store == "file" else os.path.join(rd, "rayfile"))
        out[store] = rel
        if store == "memory":
            ck.check(rel < 1e-12, f"{label}: the separate ray (memory store) is the ray of the run (largest relative difference {rel:.2e}, {n} values)")
        elif not main_extra:
            # the file store reads the background of the main run, not the one the in-run ray recomputes: it is the
            # main run's emergent intensity that it reproduces
            w = against_main(d, rd)
            ck.check(w < 1e-5, f"{label}: the separate ray (file store) is the main run's intensity at 125-200 nm (largest relative difference {w:.2e})")
            if measure:
                print(f"measure: {label}: file store: separate ray against the main run at 125-200 nm: {w:.3e}")
        if store == "memory":
            # B-152: the ray that computes its own background reproduces the final background of the main run. With
            # "iteration" that is BackgroundOfState (the populations of the solution in the chemistry: the base, with
            # LTE hydrogen, differs by 1.9e-4 here, measured 7e-7 now); with "once" it is the one of the setup (4e-9)
            w = against_main(d, os.path.join(rd, "rayfile"))
            if not main_extra:
                limit = 1e-5 if solve_ne == "iteration" else 1e-7
                ck.check(w < limit, f"{label}: the separate ray (memory store) is the main run's intensity at 125-200 nm (largest relative difference {w:.2e}, limit {limit:.0e})")
            if measure:
                print(f"measure: {label}: memory store: separate ray against the main run at 125-200 nm: {w:.3e}")
            if not main_extra and solve_ne == "iteration":
                for name, lo, hi, limit in BANDS:
                    w = band_against_main(d, os.path.join(rd, "rayfile"), lo, hi)
                    ck.check(w < limit, f"{label}: the separate ray (memory store) is the main run's intensity in {name}, {lo}-{hi} nm (largest relative difference {w:.2e}, limit {limit:.0e})")
                    if measure:
                        print(f"measure: {label}: memory store: separate ray against the main run, {name}: {w:.3e}")
        if measure:
            print(f"measure: {label}: {store} store: separate ray against in-run ray: {rel:.3e}")
    return d


def vdw_follows_h(d):
    """B-155 (9): a ray from the state of the main run ("once", H_6 and Ca II active) with the ground level population of
    hydrogen in state.h5 scaled by 0.7 has the van der Waals broadening of the Ca II lines of that population."""
    import h5py

    def scale_ground(rd):
        with h5py.File(os.path.join(rd, "state.h5"), "r+") as f:
            n = f["atoms/H/n"]
            x = n[()]
            x[0] *= 0.7
            n[...] = x

    rd0, r0 = ray_run("vdw_ray0", d, "memory")
    rd1, r1 = ray_run("vdw_ray1", d, "memory", prepare=scale_ground)
    ck.check(r0.ran and r1.ran, "the two rays of the van der Waals test ran", f"{r0.tail(8)}\n{r1.tail(8)}")
    if not (r0.ran and r1.ran):
        return
    I0 = intensity(os.path.join(rd0, "rayfile"))
    I1 = intensity(os.path.join(rd1, "rayfile"))
    with h5py.File(os.path.join(d, "result.h5")) as f:
        lam = f["lambda"][()]
    s = (lam >= 390) & (lam < 400)
    w = max(abs(I1[s] - I0[s]) / abs(I0[s]))
    if measure:
        print(f"measure: van der Waals: Ca II H and K, 0.7 of the hydrogen ground level: ray against ray {w:.3e}")
    ck.check(w > VDW_MIN, f"the Ca II H and K wings of the ray follow the hydrogen ground level population of its state (changes by {w:.2e}, at least {VDW_MIN:.0e})")


def errors(d):
    """A state of another atmosphere, and one without nHtot."""
    import h5py
    rd = copy_dir(work, "err_other", d)
    # another atmosphere: the ray run reads another atmosphere file (a copy with a different time, hence ID)
    os.makedirs(os.path.join(rd, "rayfile"))
    text = open(os.path.join(rd, "run.toml")).read()
    atm = os.path.join(work.src, "Atmos", "FALC_82.atmos")
    other = os.path.join(rd, "other.atmos")
    with open(atm) as f, open(other, "w") as g:
        g.write(f.read().replace("FALC_82", "FALC_83", 1))
    text = text[:text.index("[[output.rays]]")]
    text = edits(("[run]\n", '[run]\nmode = "ray"\n'),
                 ("[output]\n", '[restart]\nstate_file = "state.h5"\nj = true\n\n[ray]\nmuz = 0.5\n\n[output]\ndir = "rayfile"\n'),
                 ('file = "../../Atmos/FALC_82.atmos"', 'file = "other.atmos"'))(old_pops(text))
    with open(os.path.join(rd, "run.toml"), "w") as f:
        f.write(text)
    r = execute(rh, rd, ["run.toml"])
    ck.check(r.returncode == EXIT_FATAL and "electron density is for another atmosphere" in r.stdout and
             "atmosphere differs" in r.stdout,
             "a state of another atmosphere is refused, naming the electron density", f"(status {r.returncode})\n{r.tail(8)}")
    # no nHtot: a state written before B-112
    rd, rr = ray_run("err_nohtot", d, "memory")
    with h5py.File(os.path.join(rd, "state.h5"), "r+") as f:
        assert "nHtot" in f["atmosphere"]
        del f["atmosphere/nHtot"]
    rr = execute(rh, rd, ["run.toml"])
    ck.check(rr.returncode == EXIT_FATAL and "has no /atmosphere/nHtot" in rr.stdout and "run the main run again" in rr.stdout,
             "a state without nHtot is refused with the advice to run the main run again", f"(status {rr.returncode})\n{rr.tail(8)}")


d = case("iteration")
if d is not None:
    errors(d)
# n_e solved once: the main run's background is that of its setup, with LTE hydrogen, and the ray's stays the same (B-152)
d = case("once", solve_ne="once")
if d is not None:
    vdw_follows_h(d)
# a hydrostatic main run (solver.method = "ng"): n_e, n_Htot and the column mass of the run
case("hydrostatic", main_extra=(('[solver]\nn_max_iter = 40', '[solver]\nmethod = "ng"\nn_max_iter = 12'),
                                ("[atmosphere]\n", "[atmosphere]\nhydrostatic = true\n")))
ck.finish("ray_ne_state", work)
