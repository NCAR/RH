#!/usr/bin/env python3
"""End-to-end test of the initial solutions of PASSIVE atoms in atoms.input (B-59).

usage: passive_atoms.py --rh PATH [--src DIR] [--work DIR] [-v]

A PASSIVE atom keeps the populations it starts with: LTE (LTE_POPULATIONS),
or populations read from the state file (OLD_POPULATIONS, restart.state_file). Passive hydrogen takes its
populations from the atmosphere (LTE with HYDROGEN_LTE). Before B-59 RH
accepted input that it then ignored, without a word: ZERO_RADIATION gave
LTE, a populations file without OLD_POPULATIONS was not read, and passive
hydrogen read OLD_POPULATIONS and threw them away. The first and the last
now stop at input with a message and status 70, the second gives a warning
(in the keyword reader; the converter of a keyword file drops a populations
file that is not read). The valid runs here are keyword files converted by
rh-convert; the refused ones are the TOML (initial = "zero_radiation" on a
passive atom, initial = "old_populations" on passive hydrogen) edited into
the converted configuration of a valid run:

 1. PASSIVE atom with initial = "zero_radiation".
 2. PASSIVE hydrogen with initial = "old_populations".

What stays valid:

 3. PASSIVE atom with LTE_POPULATIONS and a populations file: runs, and
    gives the spectrum of 4.
 4. PASSIVE atom with LTE_POPULATIONS (no file): runs.
 5. ACTIVE atom with LTE_POPULATIONS and a file (read with STARTING_J =
    OLD_J): runs.
 6. PASSIVE atom with OLD_POPULATIONS: He solved ACTIVE writes state.h5;
    He PASSIVE reads it ("NLTE populations for atom HE"), and the spectrum
    differs from He PASSIVE in LTE (the He I and He II continua below
    50.4 nm), so the populations read are the ones used.

Exit status 0 = pass.
"""
import os
import re
import shutil
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5out
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN, copy_dir, execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

H6 = ("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS")
CAII = ("../../Atoms/CaII.atom", "ACTIVE", "ZERO_RADIATION", "pops.CA.out")
HE = "../../Atoms/He.atom"
KWS = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("N_THREADS", "1"),
       ("PRINT_CPU", "FALSE"), ("STARTING_J", "NEW_J"), ("KURUCZ_DATA", "none"),
       ("N_MAX_ITER", "2"), ("SOLVE_NE", "NONE")]


def run(name, atoms, files=None):
    """rh (1-D) on the rhf1d example with the atoms of atoms.input; files
    {name: path} are copied into the run directory first."""
    d = prepare(work, name, "rhf1d", KWS, atoms, copy=(),
                required=("molecules.input", "ray.input"))
    for f, path in (files or {}).items():
        shutil.copy(path, os.path.join(d, f))
    return execute(a.rhf1d, d, timeout=600)


def refused(name, base, atom, initial, text):
    """The converted configuration of the run base with the atom file `atom` (an entry of species.atoms)
    given initial = `initial` must stop at input with `text`."""
    d = copy_dir(work, name, base.dir)
    path = os.path.join(d, "run.toml")
    with open(path) as f:
        toml = f.read()
    new, n = re.subn(r'^(\s*\{ file = "[^"]*' + re.escape(atom) + r'"[^}]*?)(, initial = "[^"]*")?(\s*\},?)$',
                     lambda m: f'{m.group(1)}, initial = "{initial}"{m.group(3)}', toml, flags=re.M)
    assert n == 1, f"{atom} not found once in the species of {path}"
    if initial == "old_populations":
        new = new.replace("\n[species]", '\n[restart]\nstate_file = "state.h5"\n\n[species]', 1)
        assert "[restart]" in new
    with open(path, "w") as f:
        f.write(new)
    r = execute(a.rhf1d, d, ["-i", "run.toml"], timeout=300)
    flat = " ".join(r.stdout.split())
    ck.check(r.returncode == EXIT_FATAL and text in flat,
             f"{name}: stops at input ({text!r})",
             f"(status {r.returncode})\n{r.tail()}" if r.returncode != EXIT_FATAL or text not in flat else "")


# --- 4-6: valid --                                           ------------

lte = run("passive_lte", [H6, CAII, (HE, "PASSIVE", "LTE_POPULATIONS")])
ck.check(lte.ran, "passive He with LTE_POPULATIONS runs", f"(status {lte.returncode})")

# --- 1, 2: refused --                                        ------------

ZERO = "initial = \"zero_radiation\" is for active atoms only"
refused("passive_zero_radiation", lte, "He.atom", "zero_radiation", ZERO)
refused("passive_h_old", lte, "H_6.atom", "old_populations", "PASSIVE hydrogen cannot read \"old_populations\"")

warned = run("passive_lte_file", [H6, CAII, (HE, "PASSIVE", "LTE_POPULATIONS", "pops.HE.out")])
ck.check(warned.ran, "passive He with LTE_POPULATIONS and a file runs", f"(status {warned.returncode})")
if warned.ran and lte.ran:
    ck.check(h5out.same_outputs(warned.dir, lte.dir, ["spectrum.out"]),
             "... and gives the spectrum of LTE_POPULATIONS without a file")

act = run("active_lte_file", [H6, ("../../Atoms/CaII.atom", "ACTIVE", "LTE_POPULATIONS", "pops.CA.out")])
ck.check(act.ran, "active Ca II with LTE_POPULATIONS and a file runs", f"(status {act.returncode})")

he = run("active_he", [H6, CAII, (HE, "ACTIVE", "ZERO_RADIATION", "pops.HE.out")])
state = os.path.join(he.dir, "state.h5")
ck.check(he.ran and os.path.exists(state) and h5out.has(he.dir, "state/atoms/HE/n"),
         "active He writes its populations to state.h5", f"(status {he.returncode})")

if os.path.exists(state):
    old = run("passive_old", [H6, CAII, (HE, "PASSIVE", "OLD_POPULATIONS", "pops.HE.out")],
              files={"state.h5": state})
    ck.check(old.ran and "NLTE populations for atom HE" in old.stdout,
             "passive He reads OLD_POPULATIONS", f"(status {old.returncode})")
    if old.ran and lte.ran:
        s_old = h5out.array(old.dir, "result/spectrum/I")
        s_lte = h5out.array(lte.dir, "result/spectrum/I")
        ck.check(s_old.shape == s_lte.shape and (s_old != s_lte).any(),
                 "the populations read change the spectrum (not LTE)")

ck.finish("passive_atoms", work)
