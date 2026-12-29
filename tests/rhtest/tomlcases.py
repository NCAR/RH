"""Hand-written twins for the TOML reader (Q-72 b2): the same run as a
keyword file (keyword.input, atoms.input, molecules.input) and as a TOML
document (run.toml). Both set the interim-required keys (background file,
J file), threads = 1 and nothing the TOML front end does not have.

A case is a dict: geom (the template directory of examples/, the program),
legacy (keyword.input text), toml (run.toml text), copy (files taken from
the template).

rh does not read keyword files (Q-122): setup(..., "legacy") writes the keyword files, which only rh-convert reads;
setup_converted() makes the TOML of them, to be run and compared with the hand-written one."""
import os
import shutil

from . import run

ATOMS_1D = [("H_6", "PASSIVE", "LTE_POPULATIONS"), ("C", "PASSIVE", "LTE_POPULATIONS"),
            ("O", "PASSIVE", "LTE_POPULATIONS"), ("Si", "PASSIVE", "LTE_POPULATIONS"),
            ("Al", "PASSIVE", "LTE_POPULATIONS"),
            ("CaII", "ACTIVE", "ZERO_RADIATION"),
            ("Fe", "PASSIVE", "LTE_POPULATIONS"), ("He", "PASSIVE", "LTE_POPULATIONS"),
            ("Mg", "PASSIVE", "LTE_POPULATIONS"), ("N", "PASSIVE", "LTE_POPULATIONS"),
            ("Na", "PASSIVE", "LTE_POPULATIONS"), ("S", "PASSIVE", "LTE_POPULATIONS")]
ATOMS_2D = [("H" if a[0] == "H_6" else a[0],) + a[1:] for a in ATOMS_1D]
MOLECULES_1D = ["H2", "H2+", "C2", "N2", "O2", "CH", "CO", "CN", "NH", "NO", "OH", "H2O"]
MOLECULES_2D = MOLECULES_1D + ["MgH"]


# The files a case puts in its run directory (setup() below): inputs, not output
INPUT_FILES = {"keyword.input", "atoms.input", "molecules.input", "run.toml", "kurucz.input",
               "out.log", "ray.input", "FALC_82_500G_45.B", "convert.log", ".keyword.sha1"}


def atoms_file(atoms):
    return f"{len(atoms)}\n" + "".join(
        f"  ../../Atoms/{a[0]}.atom  " + "  ".join(a[1:]) + "\n" for a in atoms)


def molecules_file(mols):
    return f"{len(mols)}\n" + "".join(
        f"  ../../Molecules/{m}.molecule  PASSIVE  LTE_POPULATIONS\n" for m in mols)


def species_toml(atoms, mols):
    out = "[species]\natoms = [\n"
    for a in atoms:
        extra = ""
        if a[1] == "ACTIVE":
            extra = ", active = true"
        if len(a) > 2 and a[2] == "ZERO_RADIATION":
            extra += ', initial = "zero_radiation"'
        if len(a) > 2 and a[2] == "OLD_POPULATIONS":
            extra += ', initial = "old_populations"'   # from restart.state_file (Q-100); a[3] is the keyword twin's file
        out += '  { file = "../../Atoms/%s.atom"%s },\n' % (a[0], extra)
    out += "]\nmolecules = [\n"
    for m in mols:
        out += '  { file = "../../Molecules/%s.molecule" },\n' % m
    return out + "]\n"


LEGACY_1D = """
ATMOS_FILE = ../../Atmos/FALC_82.atmos
ABUND_FILE = ../../Atoms/abundance.input
NRAYS = 5
ATOMS_FILE = atoms.input
MOLECULES_FILE = molecules.input
N_MAX_SCATTER = 2
I_SUM = -1
N_MAX_ITER = 3
ITER_LIMIT = 1.0E-2
PRD_N_MAX_ITER = 3
PRD_ANGLE_DEP = PRD_ANGLE_AVER
J_FILE = J.dat
STARTING_J = NEW_J
BACKGROUND_FILE = background.dat
OLD_BACKGROUND = FALSE
KURUCZ_PF_DATA = ../../Atoms/pf_Kurucz.input
KURUCZ_DATA = none
SPECTRUM_OUTPUT = spectrum.out
OPACITY_OUTPUT = opacity.out
RADRATE_OUTPUT = radrate.out
COLLRATE_OUTPUT = collrate.out
DAMPING_OUTPUT = damping.out
VMICRO_CHAR = 3.0
VMACRO_TRESH = 0.0
S_INTERPOLATION = S_BEZIER3
S_INTERPOLATION_STOKES = DELO_BEZIER3
VACUUM_TO_AIR = TRUE
STOKES_INPUT = ./FALC_82_500G_45.B
STOKES_MODE = FIELD_FREE
B_STRENGTH_CHAR = 0.05
PRINT_CPU = FALSE
N_THREADS = 1
"""

TOML_1D = """
[run]
geometry = "plane_1d"
threads = 1
stop_file = "STOP_RH"

[atmosphere]
file = "../../Atmos/FALC_82.atmos"

[abundances]
file = "../../Atoms/abundance.input"

[angles]
n_rays = 5

[background.scattering]
n_max_scatter = 2

[data]
dir = "../../Atoms"

[formal_solution]
source = "bezier3"
source_stokes = "delo_bezier3"

[lines]
vmicro_kms = 3.0
vmacro_threshold_kms = 0

[wavelengths]
vacuum_to_air = true

[polarization]
mode = "field_free"
field_file = "./FALC_82_500G_45.B"
b_char_tesla = 0.05

[prd]
n_max_iter = 3
angle_dependence = "averaged"

[solver]
n_max_iter = 3
iter_limit = 1.0e-2

[storage.background]
store = "file"
file = "background.dat"

[storage.prd_weights]
store = "file"

[storage.imu]
store = "file"

[output]
metals = true
background = true
stats = true
opacity = true
radrate = true
collrate = true
damping = true
j = true
"""

LEGACY_2D = """
ATMOS_FILE = ../../Atmos/FALC_03x82.atmos
ABUND_FILE = ../../Atoms/abundance.input
ANGLE_SET = SET_GL_3X2
ATOMS_FILE = atoms.input
MOLECULES_FILE = molecules.input
N_MAX_SCATTER = 3
I_SUM = -1
N_MAX_ITER = 2
ITER_LIMIT = 1.0E-2
PRD_N_MAX_ITER = 3
PRD_ANGLE_DEP = PRD_ANGLE_AVER
XRD = FALSE
J_FILE = J.dat
STARTING_J = NEW_J
BACKGROUND_FILE = background.dat
KURUCZ_PF_DATA = ../../Atoms/pf_Kurucz.input
KURUCZ_DATA = none
OPACITY_OUTPUT = opacity.out
RADRATE_OUTPUT = radrate.out
COLLRATE_OUTPUT = collrate.out
DAMPING_OUTPUT = damping.out
VMICRO_CHAR = 3.0
VMACRO_TRESH = 1.0E-1
LAMBDA_REF = 0.0
VACUUM_TO_AIR = TRUE
S_INTERPOLATION = S_BEZIER3
INTERPOLATE_2D = BEZIER_2D
S_INTERPOLATION_LONGCHAR = S_LINEAR
PRINT_CPU = FALSE
N_THREADS = 1
"""

TOML_2D = """
[run]
geometry = "plane_2d"
threads = 1
stop_file = "STOP_RH"

[atmosphere]
file = "../../Atmos/FALC_03x82.atmos"

[abundances]
file = "../../Atoms/abundance.input"

[angles]
set = "gl"
n_inclination = 3
n_azimuth = 2

[background.scattering]
n_max_scatter = 3

[data]
dir = "../../Atoms"

[formal_solution]
source = "bezier3"
source_longchar = "linear"
interp_2d = "bezier"

[lines]
vmicro_kms = 3.0
vmacro_threshold_kms = 0.1

[wavelengths]
reference_nm = 0.0
vacuum_to_air = true

[prd]
n_max_iter = 3
angle_dependence = "averaged"
xrd = false

[solver]
n_max_iter = 2
iter_limit = 1.0e-2

[storage.background]
store = "file"
file = "background.dat"

[storage.prd_weights]
store = "file"

[storage.imu]
store = "file"

[output]
metals = true
background = true
stats = true
opacity = true
radrate = true
collrate = true
damping = true
j = true
"""

LEGACY_3D = (LEGACY_2D.replace("FALC_03x82", "FALC_04x04x82")
             .replace("INTERPOLATE_2D = BEZIER_2D", "INTERPOLATE_3D = BICUBIC_3D"))

TOML_3D = (TOML_2D.replace("plane_2d", "plane_3d").replace("FALC_03x82", "FALC_04x04x82")
           .replace('interp_2d = "bezier"', 'interp_3d = "bicubic"'))

# 1-D without the magnetic field: the background is not recomputed for a ray (ray mode
# reads it, as in 2-D and 3-D), and XDR_ENDIAN can be FALSE (it only concerns the field file)
LEGACY_1D_NOFIELD = "".join(l + "\n" for l in LEGACY_1D.split("\n") if not l.startswith(("STOKES_INPUT", "STOKES_MODE", "B_STRENGTH_CHAR")))
TOML_1D_NOFIELD = TOML_1D.replace('''[polarization]
mode = "field_free"
field_file = "./FALC_82_500G_45.B"
b_char_tesla = 0.05

''', "")
assert "STOKES_INPUT" not in LEGACY_1D_NOFIELD and "[polarization]" not in TOML_1D_NOFIELD

# geom: the example directory of the case (examples/<geom>, data, not a program);
# geometry: the value of run.geometry / --geometry= (the program is rh)
CASES = {
    # 3-D: the TOML only (the error cases of toml_errors, the converter)
    "3d": dict(geom="rhsc3d", geometry="plane_3d", legacy=LEGACY_2D, toml=TOML_3D, atoms=ATOMS_2D, mols=MOLECULES_2D,
               copy=("ray.input",)),
    # 3-D with its own keywords, run by rh_program (the smallest 3-D atmosphere)
    "3d_run": dict(geom="rhsc3d", geometry="plane_3d", legacy=LEGACY_3D, toml=TOML_3D, atoms=ATOMS_2D, mols=MOLECULES_2D,
                   copy=("ray.input",)),
    "1d": dict(geom="rhf1d", geometry="plane_1d", legacy=LEGACY_1D, toml=TOML_1D, atoms=ATOMS_1D, mols=MOLECULES_1D,
               copy=("FALC_82_500G_45.B", "ray.input")),
    "1d_nofield": dict(geom="rhf1d", geometry="plane_1d", legacy=LEGACY_1D_NOFIELD, toml=TOML_1D_NOFIELD, atoms=ATOMS_1D,
                       mols=MOLECULES_1D, copy=("ray.input",)),
    "2d": dict(geom="rhsc2d", geometry="plane_2d", legacy=LEGACY_2D, toml=TOML_2D, atoms=ATOMS_2D, mols=MOLECULES_2D,
               copy=("ray.input",)),
}


KURUCZ_LISTS = ["../../Atoms/Kurucz/gf06302_1564.kur", "../../Atoms/Kurucz/gbandlines.kur"]


def kurucz(front):
    """Edits for the variant with two Kurucz line lists: (legacy edit, TOML
    edit, extra files): the list file of the keyword front end names them
    (with a comment, a blank line and a trailing comment, which the log
    prints as it reads them), the TOML has the array."""
    legacy_text = "# Kurucz line lists\n\n%s\n  %s   # more\n" % tuple(KURUCZ_LISTS)
    return dict(legacy=lambda t: t.replace("KURUCZ_DATA = none", "KURUCZ_DATA = kurucz.input"),
                toml=lambda t: t.replace("[data]", "[background.kurucz]\nline_lists = [\n  \"%s\",\n  \"%s\",\n]"
                                         "\n\n[data]" % tuple(KURUCZ_LISTS), 1),
                files={"kurucz.input": legacy_text} if front == "legacy" else {})


def restart(front):
    """Edits for the restart variant: the Ca II atom starts from its
    populations and J from the earlier run's (the keyword front end: the files
    pops.CA.out, J.dat ..., copy them from a first run with copy_from; TOML: the
    state.h5 of the first run, copy it with copy_from; Q-100)."""
    return dict(legacy=lambda t: t.replace("STARTING_J = NEW_J", "STARTING_J = OLD_J"),
                toml=lambda t: t.replace("[output]", '[restart]\nstate_file = "state.h5"\nj = true\n\n[output]', 1),
                atoms=[a if a[0] != "CaII" else ("CaII", "ACTIVE", "OLD_POPULATIONS", "pops.CA.out")
                       for a in ATOMS_1D])


def geometry(case):
    """The geometry of a case, as --geometry= takes it (plane_1d, plane_2d, plane_3d)."""
    return CASES[case]["geometry"]


def memory_stores(text):
    """The text of a hand-written 2-D or 3-D TOML with the memory stores that rh-convert writes for such a run (Q-160):
    no file of the background, store = "memory" for the three stores. A 1-D text is returned as it is."""
    if 'geometry = "plane_1d"' in text:
        return text
    for old, new in (('[storage.background]\nstore = "file"\nfile = "background.dat"', '[storage.background]\nstore = "memory"'),
                     ('[storage.prd_weights]\nstore = "file"', '[storage.prd_weights]\nstore = "memory"'),
                     ('[storage.imu]\nstore = "file"', '[storage.imu]\nstore = "memory"')):
        assert text.count(old) == 1, old
        text = text.replace(old, new)
    return text


def setup(work, name, case, front, edits=(), variant=None, copy_from=None, copy_names=(), like_converted=False):
    """A run directory runs/<name> of the case (a key of CASES) for the
    front end "legacy" or "toml"; edits: functions text -> text applied to
    the TOML text; variant: a dict of kurucz() or restart(); copy_from: a
    directory whose files copy_names (globs) are copied in. Returns the
    directory; the command line argument for -i is returned by input_name()."""
    c = dict(CASES[case])
    variant = variant or {}
    if "atoms" in variant:
        c["atoms"] = variant["atoms"]
    if front == "legacy" and "legacy" in variant:
        c["legacy"] = variant["legacy"](c["legacy"])
    if front == "toml" and "toml" in variant:
        c["toml"] = variant["toml"](c["toml"])
    d = run.fresh_dir(work, name)
    t = run.template(work.src, c["geom"])
    for f in c["copy"]:
        if os.path.exists(os.path.join(t, f)):
            shutil.copy(os.path.join(t, f), d)
    if front == "legacy":
        with open(os.path.join(d, "keyword.input"), "w") as f:
            f.write(c["legacy"])
        with open(os.path.join(d, "atoms.input"), "w") as f:
            f.write(atoms_file(c["atoms"]))
        with open(os.path.join(d, "molecules.input"), "w") as f:
            f.write(molecules_file(c["mols"]))
    else:
        text = c["toml"] + "\n" + species_toml(c["atoms"], c["mols"])
        if like_converted:
            text = memory_stores(text)
        for e in edits:
            text = e(text)
        with open(os.path.join(d, "run.toml"), "w") as f:
            f.write(text)
    for fname, text in variant.get("files", {}).items():
        with open(os.path.join(d, fname), "w") as f:
            f.write(text)
    if copy_from:
        import glob
        for pattern in copy_names:
            for f in glob.glob(os.path.join(copy_from, pattern)):
                shutil.copy(f, d)
    return d


def input_name(front):
    return "keyword.input" if front == "legacy" else "run.toml"


def setup_converted(work, name, case, program, edits=(), variant=None, copy_from=None, copy_names=(), extra=()):
    """The keyword twin of a case converted to TOML (Q-122: rh no longer reads keyword files): setup() for the
    front end "legacy" in the directory runs/<name>, then rh-convert (run.convert_keywords with the cli.Prog
    program, which gives the geometry and the mode; extra: more rh-convert arguments) writes d/run.toml (the
    warnings of the keyword file are in d/convert.log). edits are applied to the converted TOML text (as
    setup() does to the hand-written one). The directory is run with `-i run.toml`
    (input_name("toml"), which is also what run.execute does when no -i is given and a keyword.input is there:
    pass -i run.toml to be explicit)."""
    d = setup(work, name, case, "legacy", variant=variant, copy_from=copy_from, copy_names=copy_names)
    run.convert_keywords(program, d, extra=extra)
    if edits:
        path = os.path.join(d, "run.toml")
        with open(path) as f:
            text = f.read()
        for e in edits:
            text = e(text)
        with open(path, "w") as f:
            f.write(text)
    return d
