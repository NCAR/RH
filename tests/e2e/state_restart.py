#!/usr/bin/env python3
"""End-to-end test of the restart of a TOML run from state.h5 (Q-100).

usage: state_restart.py --rh PATH [--src DIR] [--work DIR] [-v]

A TOML run restarts from restart.state_file only (the state.h5 of an earlier run) and writes no XDR
file. The 1-D toy case (FALC_82, Ca II active, no field), a few iterations:

 1. a TOML run leaves HDF5 files, stats.toml, the log and the scratch files, and no XDR output file;
 2. restart.state_file may be the file the restart writes (state.h5 read and closed before the
    run writes it): the restart from the file's own path is the one from a copy, value for value, and
    the file was rewritten (the run's own J is in it);
 3. the checks of the file (R2 of Q-100), each a status 70 with the file, the quantity and what
    differs: another wavelength grid (J), another atmosphere (J and, in ray mode, J), a level
    structure that is not the model's (populations), dimensions that are not the run's, a schema of
    another major version, a file that is not a state file, a file that is not there;
 4. populations of another atmosphere are accepted with a WARNING that names the file and both
    atmosphere hashes (they only seed the run), a J of another atmosphere is refused (3);
 5. NON_ICE reads the molecular concentrations from the /molecules of a state file (concentrations
    that were perturbed give another result than the ones the run wrote itself), and refuses a state
    file that lacks them;
 6. more checks: populations whose dimensions are the run's in another order (2-D, same number of points),
    a molecule with another E, and a restart with output.radrate = true from a state of a run with
    output.radrate = false (no rates for an atom without PRD lines: it runs);
 7. the removed keys (restart.j_file, ..., species populations_file and radrate_file) are refused by
    toml_errors.py; here: a restart needs the file its keys name.

The edited state files are named bad.h5, not state.h5 (the h5py copy of a group is not
what the netCDF readers of the e2e harness check).

Exit status 77 (ctest: skipped) when h5py or numpy is not installed. 0 = pass."""
import os
import shutil
import sys

try:
    import h5py
    import numpy as np
except ImportError:
    print("numpy or h5py is not installed: skipped")
    sys.exit(77)

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5cmp, tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), optional=("rhsc2d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)


def rep(old, new):
    def f(text):
        assert text.count(old) == 1, old
        return text.replace(old, new, 1)
    return f


def squash(text):
    return " ".join(text.split())


def run(d):
    return execute(a.rhf1d, d, ["-i", "run.toml"])


# --- 1. the first run
first = tomlcases.setup(work, "first", "1d_nofield", "toml")
r = run(first)
ck.check(r.ran, "first run ran", f"(status {r.returncode})\n{r.tail(10)}")
ALLOWED = {"result.h5", "state.h5", "diagnostics.h5", "stats.toml", "out.log", "run.toml", "ray.input", "brs.out",
           "background.dat"}
extra = [f for f in os.listdir(first) if f not in ALLOWED and not f.startswith("PRD_")]
ck.check(not extra, "a TOML run writes the HDF5 files, stats.toml, the log and the scratch files and no XDR file",
         f"(also: {extra})")

RESTART = tomlcases.restart("toml")


def restart_dir(name, edits=(), state="state.h5", copy_as="state.h5"):
    """A restart directory with the first run's state.h5 as copy_as; the run.toml reads restart.state_file = state"""
    d = tomlcases.setup(work, name, "1d_nofield", "toml", variant=RESTART,
                        edits=[rep('state_file = "state.h5"', f'state_file = "{state}"')] + list(edits))
    shutil.copy(os.path.join(first, "state.h5"), os.path.join(d, copy_as))
    return d


# --- 2. the file the restart writes is the file it reads
own = restart_dir("own_path")
other = restart_dir("copy_path", state="earlier.h5", copy_as="earlier.h5")
ro, rc = run(own), run(other)
ck.check(ro.ran and rc.ran, "restarts from state.h5 (the file it writes) and from a copy ran",
         f"(status {ro.returncode}, {rc.returncode})\n{ro.tail(6)}")
ck.check(h5cmp.same(os.path.join(own, "result.h5"), os.path.join(other, "result.h5")),
         "the restart from its own path has the result of the one from a copy")
ck.check(h5cmp.same(os.path.join(own, "state.h5"), os.path.join(other, "state.h5")),
         "the restart from its own path has the state of the one from a copy")
ck.check(not h5cmp.same(os.path.join(own, "state.h5"), os.path.join(first, "state.h5")),
         "the state.h5 it read was rewritten by the restart")


# --- 3. the checks
def bad_state(name, edit, edits=(), j=True):
    """A restart from bad.h5, the first run's state with edit(h5py file) applied. j False: populations only"""
    ed = list(edits)
    if not j:
        ed.append(rep('state_file = "bad.h5"\nj = true\n', 'state_file = "bad.h5"\n'))
    d = restart_dir(name, ed, state="bad.h5", copy_as="bad.h5")
    with h5py.File(os.path.join(d, "bad.h5"), "r+") as f:
        edit(f)
    return d, run(d)


def refused(label, d, r, *needles):
    out = squash(r.stdout)
    ck.check(r.returncode == EXIT_FATAL and all(n in out for n in needles), label,
             f"(status {r.returncode}, wanted 70 and {needles})\n{r.tail(8)}")
    ck.check(not os.path.exists(os.path.join(d, "result.h5")), f"{label}: nothing was written")


d, r = bad_state("bad_grid", lambda f: f["provenance"].attrs.__setitem__("grid_sha256", "0" * 64))
refused("J of another wavelength grid is refused", d, r, "Cannot restart from bad.h5", "the wavelength grid differs", "grid_sha256")
d, r = bad_state("bad_atmos_j", lambda f: f["provenance"].attrs.__setitem__("atmosphere_sha256", "f" * 64))
refused("J of another atmosphere is refused", d, r, "Cannot restart from bad.h5", "the atmosphere differs", "atmosphere_sha256")


def levels(f):
    E = f["atoms/CA/E"]
    E[0] = E[0] * 1.5 + 1.0e-20


d, r = bad_state("bad_levels", levels, j=False)
refused("populations of an atom with another level structure are refused", d, r, "Cannot restart from bad.h5",
        "level structure of atom CA differs")


def dims(f):
    n = f["atoms/CA/n"][()]
    del f["atoms/CA/n"]
    f.create_dataset("atoms/CA/n", data=n[:, :-1])


d, r = bad_state("bad_dims", dims, j=False)
refused("populations with other dimensions are refused", d, r, "Cannot restart from bad.h5", "the dimensions differ")
d, r = bad_state("bad_schema", lambda f: f.attrs.__setitem__("rh_schema", "2.0"))
refused("a state file of another schema version is refused", d, r, "bad.h5", "has the schema version 2.0")
d, r = bad_state("bad_kind", lambda f: f.attrs.__setitem__("rh_file", "result"))
refused("a file that is not a state file is refused", d, r, "bad.h5", "is not a state file")
d = restart_dir("absent", state="nostate.h5")
r = run(d)
refused("a state file that is not there is refused", d, r, "nostate.h5")

# --- 4. populations of another atmosphere: a warning
d, r = bad_state("warn_atmos", lambda f: f["provenance"].attrs.__setitem__("atmosphere_sha256", "f" * 64), j=False)
out = squash(r.stdout)
ck.check(r.ran and ("populations of atom CA of bad.h5 are for another atmosphere" in out or
                    ("bad.h5 are for another atmosphere" in out and "they only seed this run" in out)),
         "populations of another atmosphere: a warning naming the file", f"(status {r.returncode})\n{r.tail(10)}")
ck.check(r.ran and "f" * 64 in out, "the warning names the atmosphere hash of the file", out[-500:])
ck.check(r.ran, "populations of another atmosphere: the run goes on", f"(status {r.returncode})")

# --- 5. NON_ICE from a state file
NON_ICE = [rep("[data]", '[chemistry]\nsolve_ne = "iteration"\nnon_ice = true\nnon_ice_file = "mol.h5"\n\n[data]'),
           rep("[solver]\n", '[solver]\nmethod = "ng"\n')]
gen = tomlcases.setup(work, "ni_gen", "1d_nofield", "toml", edits=[rep("[data]", '[chemistry]\nsolve_ne = "iteration"\n\n[data]')])
r = run(gen)
ck.check(r.ran, "NON_ICE: the generating run ran", f"(status {r.returncode})\n{r.tail(8)}")


def non_ice(name, edit=None):
    d = tomlcases.setup(work, name, "1d_nofield", "toml", edits=NON_ICE)
    shutil.copy(os.path.join(gen, "state.h5"), os.path.join(d, "mol.h5"))
    if edit:
        with h5py.File(os.path.join(d, "mol.h5"), "r+") as f:
            edit(f)
    return d, run(d)


def halve(f):
    for k, g in f["molecules"].items():
        if k == "nHmin":
            g[...] = 2.0 * g[...]
        else:
            g["n"][...] = 0.5 * g["n"][...]


d0, r0 = non_ice("ni_plain")
d1, r1 = non_ice("ni_perturbed", halve)
ck.check(r0.returncode in RAN and r1.returncode in RAN, "NON_ICE from a state file runs",
         f"(status {r0.returncode}, {r1.returncode})\n{r0.tail(6)}\n{r1.tail(6)}")
ck.check(h5cmp.diff(os.path.join(d0, "result.h5"), os.path.join(d1, "result.h5")),
         "NON_ICE: the concentrations of the file are what the run applies (perturbed ones give another result)")
d2, r2 = non_ice("ni_nomol", lambda f: f.__delitem__("molecules"))
ck.check(r2.returncode == EXIT_FATAL and "molecule" in squash(r2.stdout), "NON_ICE: a state file without /molecules is refused",
         f"(status {r2.returncode})\n{r2.tail(8)}")
d3, r3 = non_ice("ni_atmos", lambda f: f["provenance"].attrs.__setitem__("atmosphere_sha256", "f" * 64))
ck.check(r3.returncode in RAN and "another atmosphere" in squash(r3.stdout),
         "NON_ICE: the concentrations of another atmosphere: a warning", f"(status {r3.returncode})\n{r3.tail(8)}")

# --- 6. more refusals and acceptances (review of Q-100)
# (a) populations with the dimensions of the run's in another order: a 2-D state of (Nz, Nx) = (82, 3) read by a
#     (Nx, Nz) = (3, 82) run has the same number of points; only the full shape tells
RESTART2D = dict(tomlcases.restart("toml"), atoms=[a_ if a_[0] != "CaII" else ("CaII", "ACTIVE", "OLD_POPULATIONS", "pops.CA.out")
                                                    for a_ in tomlcases.ATOMS_2D])
first2d = tomlcases.setup(work, "first2d", "2d", "toml")
r = execute(a.rhsc2d, first2d, ["-i", "run.toml"])
ck.check(r.returncode in RAN, "2-D first run ran", f"(status {r.returncode})\n{r.tail(10)}")


def restart2d(name, edit=None):
    d = tomlcases.setup(work, name, "2d", "toml", variant=RESTART2D, edits=[
        rep('state_file = "state.h5"', 'state_file = "bad.h5"'), rep('state_file = "bad.h5"\nj = true\n', 'state_file = "bad.h5"\n')])
    shutil.copy(os.path.join(first2d, "state.h5"), os.path.join(d, "bad.h5"))
    if edit:
        with h5py.File(os.path.join(d, "bad.h5"), "r+") as f:
            edit(f)
    return d, execute(a.rhsc2d, d, ["-i", "run.toml"])


d, r = restart2d("shape_ok")
ck.check(r.returncode in RAN, "2-D: populations from a state file of the same run restart", f"(status {r.returncode})\n{r.tail(8)}")


def transpose(f):
    n = f["atoms/CA/n"][()]
    assert n.ndim == 3 and n.shape[1] != n.shape[2], n.shape
    del f["atoms/CA/n"]
    f.create_dataset("atoms/CA/n", data=np.ascontiguousarray(n.swapaxes(1, 2)))


d, r = restart2d("shape_transposed", transpose)
nz, nx = h5py.File(os.path.join(first2d, "state.h5"))["atoms/CA/n"].shape[1:]
refused("populations of a transposed shape (same product) are refused", d, r, "Cannot restart from bad.h5", "the dimensions differ",
        f"{nx} x {nz}", f"{nz} x {nx}")

# (b) a molecule whose E differs (CO active, from its populations)
CO_ACTIVE = rep('{ file = "../../Molecules/CO.molecule" }',
                '{ file = "co_small.molecule", active = true, initial = "old_populations" }')
CO_FIRST = rep('{ file = "../../Molecules/CO.molecule" }', '{ file = "co_small.molecule", active = true }')
with open(os.path.join(a.src, "Molecules", "CO_NLTE.molecule")) as f:
    co = [ln for ln in f.read().splitlines() if "Molecules/CO/" not in ln]
co.append("  ../../Molecules/CO/vmax=3_Jmax=49_dv=1_26")
CO_FILE = "\n".join(co) + "\n"


def with_co(d):
    with open(os.path.join(d, "co_small.molecule"), "w") as f:
        f.write(CO_FILE)


mfirst = tomlcases.setup(work, "mol_first", "1d_nofield", "toml", edits=[CO_FIRST])
with_co(mfirst)
r = run(mfirst)
ck.check(r.returncode in RAN, "molecule: the first run (CO active) ran", f"(status {r.returncode})\n{r.tail(8)}")


def mol_restart(name, edit=None):
    d = tomlcases.setup(work, name, "1d_nofield", "toml", variant=RESTART, edits=[
        rep('state_file = "state.h5"', 'state_file = "bad.h5"'), rep('state_file = "bad.h5"\nj = true\n', 'state_file = "bad.h5"\n'), CO_ACTIVE])
    with_co(d)
    shutil.copy(os.path.join(mfirst, "state.h5"), os.path.join(d, "bad.h5"))
    if edit:
        with h5py.File(os.path.join(d, "bad.h5"), "r+") as f:
            edit(f)
    return d, run(d)


d, r = mol_restart("mol_ok")
ck.check(r.returncode in RAN, "molecule: populations of the same molecule restart", f"(status {r.returncode})\n{r.tail(8)}")


def mol_E(f):
    E = f["molecules/CO/E"]
    E[1, 1] = E[1, 1] * 1.5 + 1.0e-20


d, r = mol_restart("mol_bad_E", mol_E)
refused("a molecule with another E is refused", d, r, "Cannot restart from bad.h5", "level structure of molecule CO differs", "E = ")

# (c) the earlier run had output.radrate = false: no rates for an atom without PRD lines, and the restart
#     (output.radrate = true) runs; Ca II CRD has no PRD lines
CRD = [(x[0].replace("CaII", "CaII_CRD"),) + x[1:] if x[0] == "CaII" else x for x in tomlcases.ATOMS_1D]
nr_first = tomlcases.setup(work, "norate_first", "1d_nofield", "toml", variant=dict(atoms=CRD), edits=[rep("radrate = true", "radrate = false")])
r = run(nr_first)
ck.check(r.returncode in RAN, "no rates: the first run (output.radrate = false, Ca II without PRD) ran", f"(status {r.returncode})\n{r.tail(8)}")
with h5py.File(os.path.join(nr_first, "state.h5")) as f:
    ck.check("Rij" not in f["atoms/CA"], "no rates: the first run's state has no rates of the atom")
CRD_RESTART = dict(RESTART, atoms=[x if x[0] != "CaII" else ("CaII_CRD", "ACTIVE", "OLD_POPULATIONS", "pops.CA.out") for x in tomlcases.ATOMS_1D])
d = tomlcases.setup(work, "norate_restart", "1d_nofield", "toml", variant=CRD_RESTART)
shutil.copy(os.path.join(nr_first, "state.h5"), os.path.join(d, "state.h5"))
r = run(d)
ck.check(r.returncode in RAN, "no rates: a restart with output.radrate = true runs for an atom without PRD lines",
         f"(status {r.returncode})\n{r.tail(8)}")

# (d) J20 and Jgas share checkGrid and checkAtmosphere with J (3), whose refusals are tested above; their own
#     datasets need background_polarization and hybrid PRD, which this case does not have.

# --- ray mode: J of another atmosphere is refused too
ray = tomlcases.setup(work, "ray_atmos", "1d_nofield", "toml", variant=RESTART, edits=[
    rep('state_file = "state.h5"', 'state_file = "bad.h5"'),
    rep("[run]\n", '[run]\nmode = "ray"\n'), rep("[output]\n", "[ray]\nmuz = 0.5\n\n[output]\n")])
shutil.copy(os.path.join(first, "state.h5"), os.path.join(ray, "bad.h5"))
shutil.copy(os.path.join(first, "background.dat"), ray)
with h5py.File(os.path.join(ray, "bad.h5"), "r+") as f:
    f["provenance"].attrs["atmosphere_sha256"] = "f" * 64
r = run(ray)
ck.check(r.returncode == EXIT_FATAL and "the atmosphere differs" in squash(r.stdout),
         "ray mode: the J of another atmosphere is refused", f"(status {r.returncode})\n{r.tail(8)}")

ck.finish("state_restart", work)
