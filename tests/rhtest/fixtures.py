"""The checked-in outputs of keyword runs (Q-122): tests/fixtures/keyword_runs/<name>/.

`rh` no longer writes the XDR files of a keyword run in the test suite, and the tests of rh-convert (convert*.py) need
them: the files a conversion reads (J.dat, pops.CA.out, spectrum.out, ray files, ...) are fixtures, made once by
tests/fixtures/make_keyword_fixtures.py with a build that still reads keyword files (tests/fixtures/README.md). A
fixture is outputs only: the inputs (keyword.input, atoms.input, ...) are what tomlcases.setup(..., "legacy") writes,
and the fixture is the output of exactly those inputs (variant(name) is the variant of tomlcases.setup).

make_dir(work, label, name) is the run directory of a fixture: the inputs and the files; copy_fixture() adds more
fixtures to a directory (the ray files of "<name>_rays" go on top of the main run "<name>")."""
import os
import shutil

from . import tomlcases

# What a conversion reads of the main run (docs of rh-convert --to-state): J.dat and radrate.XX.out only for the state
# file, which is written only with J.dat; pops.CA.out and the five files of the results always.
RESULTS = ("pops.CA.out", "spectrum.out", "atmos.out", "geometry.out", "flux.out", "input.out")
STATE = ("J.dat", "radrate.CA.out") + RESULTS


def _iterations(n):
    return lambda t: t.replace("\nN_MAX_ITER = 3", "\nN_MAX_ITER = %d" % n)


def _prd(t):
    return t.replace("PRD_ANGLE_DEP = PRD_ANGLE_AVER", "PRD_ANGLE_DEP = PRD_ANGLE_DEP").replace("NRAYS = 5", "NRAYS = 3")


def _small3d(t):
    # two iterations, and one angle (the smallest ray set: the 3-D spectrum.out is the size of the fixture)
    assert "SET_GL_3X2" in t
    return _iterations(2)(t).replace("SET_GL_3X2", "SET_GL_1X1")


# name -> dict(case: of tomlcases, edit: the keyword.input edit or None, files: those of the run directory that the
# fixture holds, rays: the ray.input texts and the ray files they give (the main run is the fixture of main))
FIXTURES = {
    "1d": dict(case="1d", edit=None, files=STATE),
    # (the fixture was made with ANDERSON_EXTRAPOLATE = ALL, the 1-D default until S-16: pinned, since the TOML run of
    # the main case, from which e2e_convert_to_rays restarts the rays, must repeat it)
    "1d_nofield": dict(case="1d_nofield", edit=lambda t: t.rstrip("\n") + "\nANDERSON_EXTRAPOLATE = ALL\n", files=RESULTS),
    "1d_prd": dict(case="1d", edit=_prd, files=RESULTS),
    "2d": dict(case="2d", edit=None, files=RESULTS),
    "3d_run": dict(case="3d_run", edit=_small3d, files=RESULTS),
}

# the ray mode runs (after the main run of the same name, its populations restarted): ray.input, the file that it writes
RAYS = {
    "1d": [("0.5\n3\n10 100 200\n", "spectrum_0.50"), ("0.8\n0\n", "spectrum_0.80")],
    "1d_nofield": [("0.5\n2\n10 100\n", "spectrum_0.50")],
    "2d": [("-0.5 0.5\n2\n10 100\n", "spectrum_-0.50_0.50"), ("0.3 0.9\n0\n", "spectrum_0.30_0.90")],
    "3d_run": [("0.3 0.4\n2\n10 100\n", "spectrum_0.30_0.40")],
}


def variant(name):
    """The variant argument of tomlcases.setup for the run of a fixture (None: the case as it is)."""
    edit = FIXTURES[name]["edit"]
    return dict(legacy=edit) if edit else None


def files(name):
    """The names of the files of the fixture name ("<main>" or "<main>_rays")."""
    if name.endswith("_rays"):
        return [g for _, g in RAYS[name[:-5]]]
    return list(FIXTURES[name]["files"])


def copy_fixture(src_tree, name, dst_dir):
    """Copy the files of the fixture name ("1d", "1d_rays", ...) from the source tree src_tree to the directory
    dst_dir (existing files are replaced). Returns the names copied."""
    src = os.path.join(src_tree, "tests", "fixtures", "keyword_runs", name)
    if not os.path.isdir(src):
        raise SystemExit("fixture %s is not in %s (tests/fixtures/README.md)" % (name, src))
    names = sorted(os.listdir(src))
    for f in names:
        shutil.copy(os.path.join(src, f), dst_dir)
    return names


def make_dir(work, label, name, src_tree, rays=False):
    """The run directory runs/<label> of the fixture name: tomlcases.setup of its case with the keyword inputs, and the
    files of the fixture (and, with rays, those of <name>_rays). Returns the directory."""
    f = FIXTURES[name]
    d = tomlcases.setup(work, label, f["case"], "legacy", variant=variant(name))
    copy_fixture(src_tree, name, d)
    if rays:
        copy_fixture(src_tree, name + "_rays", d)
    return d
