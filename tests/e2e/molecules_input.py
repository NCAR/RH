#!/usr/bin/env python3
"""End-to-end test of the H2 requirement of the molecule list (B-62).

usage: molecules_input.py --rh PATH [--src DIR] [--work DIR] [-v]

RH uses atmos.H2, the molecule with ID H2, in the background opacities
(H2- free-free, Rayleigh scattering by H2), the H2 collisions and
hydrostatic equilibrium, and takes molecules[0] for H2 where Background()
frees the passive molecules and (until B-62) where Hydrostatic() decides
whether H2 is present at a depth point. readMolecularModels (readmolecule.c) required the first
molecule to be H2 with a substring test, so H2+ or H2O first passed, and an
empty list was not checked:

 1. H2+ first, no H2 in the list: atmos.H2 was NULL, segmentation fault in
    the background opacities (H2minus_ff).
 2. H2O first, H2 later: Background() freed the passive H2 that atmos.H2
    points to (read afterwards by the collisions of an active CO or H2);
    with HYDROSTATIC = TRUE, H2 was switched on and off by H2O's
    temperature range (converged nHtot of FAL-C off by 2.7e-4).
 3. No molecules: as 1.
 4. H2 first with its ID written "h2" in the file: the first-molecule
    check (on getMoleculeID's upper case) passed, atmos.H2 stayed NULL.

Each now stops at input with a message and status 70 (the empty list in the
TOML reader, before anything is read). The shipped lists
(H2 first) run in every other test.

The shipped run is a keyword file converted by rh-convert; its species.molecules
is then edited in run.toml (the converter does not take an empty list). Exit status 0 = pass.
"""
import os
import re
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, convert_keywords, execute, prepare
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

KWS = [("STOKES_MODE", "NO_STOKES"), ("STOKES_INPUT", "none"), ("N_THREADS", "1"),
       ("PRINT_CPU", "FALSE"), ("KURUCZ_DATA", "none"), ("N_MAX_ITER", "1")]
ATOMS = [("../../Atoms/H_6.atom", "PASSIVE", "LTE_POPULATIONS")]


def shipped_list(d):
    """The molecule files of the converted run.toml of the run directory d (those of the shipped
    examples/rhf1d/molecules.input)."""
    with open(os.path.join(d, "run.toml")) as f:
        return re.findall(r'file = "([^"]*\.molecule)"', f.read().split("\nmolecules = [", 1)[1])


def case(name, files_, text, local=None):
    """The shipped run with species.molecules = files_ (paths of molecule files) in its converted
    configuration, and the local files {name: content} in the run directory."""
    d = prepare(work, name, "rhf1d", KWS, ATOMS, copy=("molecules.input", "ray.input"))
    convert_keywords(a.rhf1d, d)
    for fname, content in (local or {}).items():
        with open(os.path.join(d, fname), "w") as f:
            f.write(content)
    path = os.path.join(d, "run.toml")
    with open(path) as f:
        toml = f.read()
    head, rest = toml.split("\nmolecules = [", 1)
    tail = rest.split("\n]", 1)[1]
    items = "".join(f'  {{ file = "{m}" }},\n' for m in files_)
    with open(path, "w") as f:
        f.write(f"{head}\nmolecules = [\n{items}]{tail}")
    r = execute(a.rhf1d, d, ["-i", "run.toml"], timeout=300)
    flat = " ".join(r.stdout.split())
    ck.check(r.returncode == EXIT_FATAL and text in flat, f"{name}: stops ({text!r})",
             f"(status {r.returncode})\n{r.tail(8)}" if r.returncode != EXIT_FATAL or text not in flat else "")


base = prepare(work, "base", "rhf1d", KWS, ATOMS, copy=("molecules.input", "ray.input"))
convert_keywords(a.rhf1d, base)
shipped = shipped_list(base)
ck.check(shipped and shipped[0].endswith("/H2.molecule") and any(l.endswith("/H2+.molecule") for l in shipped)
         and any(l.endswith("/H2O.molecule") for l in shipped),
         "shipped molecules.input lists H2 first, and H2+ and H2O")

h2plus = [l for l in shipped if l.endswith("/H2+.molecule")]
no_h2 = h2plus + [l for l in shipped if not l.endswith(("/H2.molecule", "/H2+.molecule"))]
case("h2plus_first", no_h2, "The first molecule in species.molecules must be H2, not H2+")

h2o = [l for l in shipped if l.endswith("/H2O.molecule")]
h2o_first = h2o + [l for l in shipped if not l.endswith("/H2O.molecule")]
case("h2o_first", h2o_first, "The first molecule in species.molecules must be H2, not H2O")

# H2 first, but its file's ID in lower case: atmos.H2 (ID compared as written)
# is not set: caught by the check after the list is read.
with open(os.path.join(a.src, "Molecules", "H2.molecule")) as f:
    h2_lower = f.read().replace("\n  H2\n", "\n  h2\n", 1)
case("h2_lowercase", ["h2.molecule"] + shipped[1:], "species.molecules: the first molecule must be the only model with ID H2 (found none)", {"h2.molecule": h2_lower})

case("none", [], "species.molecules must have at least one entry (H2 first)")

ck.finish("molecules_input", work)
