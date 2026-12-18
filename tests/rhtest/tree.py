"""Locating the programs and the data of an RH tree (the logic of tests/tree.sh,
which make_references.sh still sources).

A tree is given as
  * a CMake build directory (it contains CMakeCache.txt): the programs are
    there, the data (Atoms/, example runs, ...) in its source directory;
  * a source tree with a CMake build in build/;
  * a source tree built in place with the old makefiles (rhf1d/rhf1d, ...),
    e.g. upstream RH as a baseline (tests/build_upstream.sh).

Which program a tree has (Q-73 c2): the one program `rh` (in the build
directory), or the old ones (<bin>/rhf1d/rhf1d, ..., the layout of upstream
and of builds before Q-73 c). program_kind() says which: "auto" is rh if the
tree has it, else the old programs; "old" and "rh" force one (a build of c1
has both).
"""
import os
import re
import subprocess

from . import cli

PROGRAMS = ("rhf1d", "rhsc2d", "rhsc3d")
# geometry (1d, 2d, 3d) -> the old program and its directory, and the name of
# the example directory of the geometry (examples/rhf1d, ...; rhsphere was
# retired in Q-43)
GEOMDIR = {"1d": "rhf1d", "2d": "rhsc2d", "3d": "rhsc3d"}
PROGRAM_KINDS = ("auto", "old", "rh")


def _cache(d):
    return os.path.join(d, "CMakeCache.txt")


def tree_bin(d):
    """The directory holding rhf1d/rhf1d etc."""
    if os.path.isfile(_cache(d)):
        return d
    if os.path.isfile(_cache(os.path.join(d, "build"))):
        return os.path.join(d, "build")
    return d


def _cache_lines(d):
    with open(_cache(tree_bin(d)), errors="replace") as f:
        return f.read().split("\n")


def tree_sanitized(d):
    """A CMake build with RH_SANITIZE set (to anything)."""
    if not os.path.isfile(_cache(tree_bin(d))):
        return False
    return any(re.match(r"RH_SANITIZE:STRING=.+", l) for l in _cache_lines(d))


def tree_src(d):
    """The source tree (the one a build directory was configured from)."""
    if os.path.isfile(_cache(d)):
        prefix = "CMAKE_HOME_DIRECTORY:INTERNAL="
        for l in _cache_lines(d):
            if l.startswith(prefix):
                return l[len(prefix):]
        return ""
    return d


def has_rh(bin_dir):
    """bin_dir/rh is an executable."""
    return os.access(os.path.join(bin_dir, "rh"), os.X_OK) and not os.path.isdir(os.path.join(bin_dir, "rh"))


def program_kind(bin_dir, choice="auto"):
    """"rh" or "old": the programs of the tree to run (choice: auto, old, rh)."""
    if choice == "auto":
        return "rh" if has_rh(bin_dir) else "old"
    if choice not in ("old", "rh"):
        raise ValueError("program kind %r is not one of %s" % (choice, ", ".join(PROGRAM_KINDS)))
    return choice


def program(bin_dir, geom, kind="auto", mode=None):
    """The program for geometry geom ("1d", "2d", "3d") of the tree: a path;
    for rh a cli.Prog, the path of rh that carries --geometry= (and --mode=
    for mode "gcheck" or "ray"; the old programs have the mode of their own
    names and are not asked for it here)."""
    if program_kind(bin_dir, kind) == "rh":
        return cli.Prog(os.path.join(bin_dir, "rh"), geom, mode)
    return os.path.join(bin_dir, GEOMDIR[geom], GEOMDIR[geom])


def ray_program(bin_dir, geom, kind="auto"):
    """The program for ray mode of geometry geom of the tree: rh with --geometry=
    and --mode=ray (a cli.Prog), or of the old programs bin_dir/<rhf1d, ...>/solveray
    (installed as solveray_1d, ...: a base of c1 or before)."""
    if program_kind(bin_dir, kind) == "rh":
        return program(bin_dir, geom, kind, "ray")
    return os.path.join(bin_dir, GEOMDIR[geom], "solveray")


def missing_programs(bin_dir, kind="auto"):
    """The programs of the tree that are not executable: bin_dir/rh, or
    bin_dir/<p>/<p> of the old programs."""
    if program_kind(bin_dir, kind) == "rh":
        return [] if has_rh(bin_dir) else [os.path.join(bin_dir, "rh")]
    return [os.path.join(bin_dir, p, p) for p in PROGRAMS
            if not os.access(os.path.join(bin_dir, p, p), os.X_OK)]


def has_convert_program(bin_dir):
    """bin_dir/rh-convert is an executable (Q-120)."""
    p = os.path.join(bin_dir, "rh-convert")
    return os.access(p, os.X_OK) and not os.path.isdir(p)


def rh_help(bin_dir):
    """The --help text of bin_dir/rh ("" when it does not run)."""
    try:
        r = subprocess.run([os.path.join(bin_dir, "rh"), "--help"], stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return ""
    return r.stdout.decode(errors="replace")


def converter_kind(bin_dir):
    """The program of the tree that converts a keyword file to TOML (Q-121): "rh-convert"
    (Q-120), else "rh --convert" (an rh that says so in its --help), else "none"."""
    if has_convert_program(bin_dir):
        return "rh-convert"
    if has_rh(bin_dir) and "--convert" in rh_help(bin_dir):
        return "rh --convert"
    return "none"


def reads_toml(bin_dir):
    """The rh of the tree reads TOML configurations (-i FILE.toml): its --help says so. The old
    programs (rhf1d, ...) and upstream do not."""
    return has_rh(bin_dir) and "TOML" in rh_help(bin_dir)


def runs_keyword(bin_dir, kind="auto"):
    """The programs of the tree (kind as for program_kind) run a keyword file (Q-123): the old programs
    (upstream, builds before Q-73 c) do; an rh does when its --help names keyword.input (the default
    input of rh until Q-123, which made it run.toml and says nothing of keyword.input)."""
    if program_kind(bin_dir, kind) == "old":
        return True
    return has_rh(bin_dir) and "keyword.input" in rh_help(bin_dir)


def converter_argv(bin_dir, geom, mode=None, to_state=None):
    """The command line (a list) with which the tree converts the keyword file of the current
    directory (TOML on standard output; mode "ray": the ray part; to_state: also the files of the
    run, into the state file of that name); None when the tree has no converter."""
    kind = converter_kind(bin_dir)
    if kind == "none":
        return None
    if kind == "rh-convert":
        argv = [os.path.join(bin_dir, "rh-convert"), "--geometry=" + cli.GEOMETRY[geom]]
        if mode:
            argv.append("--mode=" + mode)
    else:
        argv = cli.argv(cli.Prog(os.path.join(bin_dir, "rh"), geom, mode))
        argv.append("--convert")
    if to_state:
        argv.append("--to-state=" + to_state)
    return argv
