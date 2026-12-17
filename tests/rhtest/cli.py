"""The command line the e2e scripts share."""
import argparse
import os

# The old program names the scripts use, as (geometry, mode) of `rh`: --rh
# is the one program (Q-73 c2); a name below is rh with --geometry= (and
# --mode=) in front, a Prog.
ALIASES = {
    "rhf1d": ("1d", None), "rhsc2d": ("2d", None), "rhsc3d": ("3d", None),
    "gcheck1d": ("1d", "gcheck"), "gcheck2d": ("2d", "gcheck"), "gcheck3d": ("3d", "gcheck"),
    "solveray1d": ("1d", "ray"), "solveray2d": ("2d", "ray"), "solveray3d": ("3d", "ray"),
}
GEOMETRY = {"1d": "plane_1d", "2d": "plane_2d", "3d": "plane_3d"}


class Prog(str):
    """The path of `rh` that also carries the arguments that select a
    geometry and a mode (prefix). Pass it to run.execute() and friends, or
    build a command line with argv()."""

    def __new__(cls, path, geom, mode=None, rhconvert=None):
        o = super().__new__(cls, path)
        o.prefix = ("--geometry=" + GEOMETRY[geom],) + (("--mode=" + mode,) if mode else ())
        o.geom, o.mode = geom, mode
        # rh-convert, for run.execute(): a run directory with a keyword.input and no -i is converted
        # (run.convert_keywords) and rh runs the TOML (Q-122)
        o.rhconvert = rhconvert
        return o


# The test drivers of src/geometry/plane1d (twosolves, stoptest, sharedmodel): 1-D programs with the command line of
# rh without --geometry and --mode; they read TOML only (Q-122), so run.execute converts a keyword.input for them too
DRIVERS = ("twosolves", "stoptest", "sharedmodel")


class Driver(Prog):
    """The path of a 1-D test driver, a Prog without the arguments that select a geometry."""

    def __new__(cls, path, rhconvert=None):
        o = Prog.__new__(cls, path, "1d", None, rhconvert)
        o.prefix = ()
        return o


def argv(program, *args):
    """The command line [program, *prefix, *args] of a Prog or a plain path."""
    return [str(program), *getattr(program, "prefix", ()), *args]


def prog(rh, geom, mode=None, rhconvert=None):
    """rh (a path) with --geometry= for geom ("1d", "2d", "3d") and --mode=."""
    return Prog(rh, geom, mode, rhconvert)


def find_rhconvert(rh):
    """rh-convert next to rh (the build directory), or None."""
    p = os.path.join(os.path.dirname(os.path.abspath(rh)), "rh-convert")
    return p if os.access(p, os.X_OK) else None


# tests/rhtest/cli.py -> the source tree
SRC = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def parse(required=(), optional=(), verbose=False, src_help=None, argv=None):
    """Parse --PROGRAM for the names in required and optional (paths of
    executables; the names of ALIASES are rh with a geometry and a mode, from
    --rh, which they make required), --src (default: the source tree this file is in), --work,
    and, with verbose, -v. The paths and src come back absolute (optional
    programs not given stay None)."""
    p = argparse.ArgumentParser()
    names = tuple(required) + tuple(optional)
    if any(k in ALIASES for k in names):
        p.add_argument("--rh", required=True, help="the rh program")
    if "rhconvert" not in names:
        p.add_argument("--rhconvert", help="the rh-convert program (default: next to rh)")
    for k in required:
        if k not in ALIASES:
            p.add_argument("--" + k, required=True)
    for k in optional:
        if k not in ALIASES:
            p.add_argument("--" + k)
    p.add_argument("--src", default=SRC,
                   help=src_help or "RH source tree (Atoms/, Atmos/, Molecules/, "
                                    "examples/)")
    p.add_argument("--work", help="run directory, kept (default: a temporary dir under "
                                  "$TMPDIR, removed when the test passes, kept and named "
                                  "on failure)")
    if verbose:
        p.add_argument("-v", "--verbose", action="store_true")
    a = p.parse_args(argv)
    for k in names + ("src",):
        if k not in ALIASES:
            v = getattr(a, k)
            if v:
                setattr(a, k, os.path.abspath(v))
    if hasattr(a, "rh"):
        a.rh = os.path.abspath(a.rh)
    if getattr(a, "rhconvert", None):
        a.rhconvert = os.path.abspath(a.rhconvert)
    elif hasattr(a, "rh"):
        a.rhconvert = find_rhconvert(a.rh)
    if hasattr(a, "rh"):
        for k in names:
            if k in ALIASES:
                setattr(a, k, Prog(a.rh, *ALIASES[k], rhconvert=a.rhconvert))
    for k in names:
        if k in DRIVERS:
            v = getattr(a, k)
            if v:
                setattr(a, k, Driver(v, a.rhconvert))
    return a
