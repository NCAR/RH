"""Run directories and running the RH programs."""
import os
import hashlib
import re
import shutil
import subprocess
import sys
import threading

from . import keywords

# Exit statuses of the RH programs (error.h): 0, RH_EXIT_NOT_CONVERGED = 1
# (the run ended but not converged, expected when a test stops after a few
# iterations), RH_EXIT_USAGE = 64 (a usage error of the command line, Q-61),
# RH_EXIT_FATAL = 70 (a fatal error, after its message), above 128 a signal.
# run_tests.py accepts every flag combination 0-63; the e2e tests of runs
# expect 0 or 1 (RAN), those of failures 70, cli_options also 64.
EXIT_OK = 0
EXIT_NOT_CONVERGED = 1
EXIT_USAGE = 64
EXIT_FATAL = 70
RAN = (EXIT_OK, EXIT_NOT_CONVERGED)     # the run went to its end


def template(src, geom):
    """The shipped example of a geometry, e.g. template(src, "rhf1d"):
    examples/rhf1d since the source layout of Q-40, rhf1d/run in older
    trees (a baseline or reference tree of run_stress.py)."""
    d = os.path.join(src, "examples", geom)
    old = os.path.join(src, geom, "run")
    return old if not os.path.isdir(d) and os.path.isdir(old) else d


# The modification time of the atmosphere file goes into the atmosphere ID that
# the programs write (atmos.out, brs.out, pops.*.out): the atmosphere files that
# the harness generates get this one, so that runs of different times agree.
FIXED_MTIME = 1000000000        # 2001-09-09


def fix_mtime(path):
    """Set the access and modification time of path to FIXED_MTIME."""
    os.utime(path, (FIXED_MTIME, FIXED_MTIME))


def _remove(d):
    """Remove the directory d if it exists; a failed removal raises."""
    if os.path.lexists(d):
        shutil.rmtree(d)


def fresh_dir(work, name, create=True):
    """<work>/runs/<name>, removed if it exists and (create) made again."""
    d = work.join("runs", name)
    _remove(d)
    if create:
        os.makedirs(d)
    return d


def setup_dir(d, src, geom, pairs, atoms=None, copy=("molecules.input", "ray.input"),
              required=()):
    """Fill the run directory d from the template of the geometry geom
    (rhf1d, rhsc2d, ...): keyword.input with pairs applied (keywords.apply),
    atoms.input from atoms (keywords.atoms_input) if given, the files of
    copy that the template has, and the files of required, which it must
    have (else FileNotFoundError)."""
    t = template(src, geom)
    with open(os.path.join(t, "keyword.input")) as f:
        text = f.read()
    with open(os.path.join(d, "keyword.input"), "w") as f:
        f.write(keywords.apply(text, pairs))
    if atoms is not None:
        keywords.write_atoms_input(d, atoms)
    for f in copy:
        if os.path.exists(os.path.join(t, f)):
            shutil.copy(os.path.join(t, f), d)
    for f in required:
        shutil.copy(os.path.join(t, f), d)
    return d


def prepare(work, name, geom, pairs, atoms=None, copy=("molecules.input", "ray.input"),
            required=()):
    """fresh_dir + setup_dir: a run directory of the template of geom."""
    return setup_dir(fresh_dir(work, name), work.src, geom, pairs, atoms, copy, required)


def copy_dir(work, name, source):
    """A fresh copy of the directory source as <work>/runs/<name>."""
    d = fresh_dir(work, name, create=False)
    shutil.copytree(source, d)
    return d


class Result:
    """What execute() returns: program, dir, returncode, stdout (stdout and
    stderr merged, str)."""

    def __init__(self, program, d, returncode, stdout):
        self.program, self.dir = program, d
        self.returncode, self.stdout = returncode, stdout

    @property
    def ran(self):
        """The status is one of RAN."""
        return self.returncode in RAN

    def tail(self, n=40):
        return "\n".join(self.stdout.splitlines()[-n:])

    def require(self, ok=RAN, bad_text=None, tail=40):
        """Exit the test (status 1, message with the end of out.log, which
        carries the backtrace of a trapped floating-point exception, B-33)
        unless the status is in ok (None: any status) and bad_text (e.g.
        "ERROR") is not in the output. Returns self."""
        if (ok is not None and self.returncode not in ok) or (bad_text and bad_text in self.stdout):
            sys.exit(f"{os.path.basename(self.program)} failed in {self.dir} "
                     f"(status {self.returncode}); end of out.log:\n{self.tail(tail)}")
        return self


# The files rh-convert reads for a keyword.input: its list files and ray.input
KEYWORD_FILES = ("keyword.input", "atoms.input", "molecules.input", "kurucz.input", "ray.input")


def _keyword_stamp(d, keyword="keyword.input"):
    h = hashlib.sha1()
    for f in (keyword,) + KEYWORD_FILES[1:]:
        p = os.path.join(d, f)
        if os.path.isfile(p):
            h.update(f.encode() + b"\0")
            with open(p, "rb") as fh:
                h.update(fh.read())
    return h.hexdigest()


def convert_keywords(program, d, keyword="keyword.input", out="run.toml", timeout=300, extra=()):
    """The keyword file of the run directory d (and the list files it names) as the TOML configuration out, made by
    rh-convert (program.rhconvert, with the geometry and mode of program, a cli.Prog); the output of rh-convert
    (the warnings of the keyword file) is in d/convert.log. A failure ends the test. Not repeated while the
    keyword files and the rh-convert arguments are as the last conversion saw them (d/.keyword.sha1). Q-122: rh no longer reads keyword
    files; the tests that edit one (rhtest.keywords) run the TOML that this makes."""
    conv = getattr(program, "rhconvert", None)
    if not conv:
        sys.exit("no rh-convert next to rh: this test converts a keyword file (give --rhconvert)")
    cmd = [conv, "--geometry=" + cli_geometry(program)]
    mode = getattr(program, "mode", None)
    if mode:
        cmd.append("--mode=" + mode)
    cmd += list(extra) + ["-i", keyword, "-o", out]
    # the stamp covers the keyword files and the command (geometry, mode, extra arguments, output name): a run
    # directory copied for another geometry or mode converts again
    stamp = _keyword_stamp(d, keyword) + " " + " ".join(cmd[1:])
    stamp_file = os.path.join(d, ".keyword.sha1")
    if os.path.isfile(os.path.join(d, out)) and os.path.isfile(stamp_file) and open(stamp_file).read() == stamp:
        return
    try:
        r = subprocess.run(cmd, cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        sys.exit(f"rh-convert timed out in {d}")
    with open(os.path.join(d, "convert.log"), "w") as f:
        f.write(r.stdout)
    if r.returncode != 0:
        sys.exit(f"rh-convert failed in {d} (status {r.returncode}):\n" + "\n".join(r.stdout.splitlines()[-30:]))
    with open(stamp_file, "w") as f:
        f.write(stamp)


def cli_geometry(program):
    from . import cli
    return cli.GEOMETRY[program.geom]


def _args(program, d, args):
    """args of a run of program in d; without -i/--input, and with a keyword.input in d and a program that has an
    rh-convert (cli.Prog), the keyword file is converted (convert_keywords) and rh gets -i run.toml."""
    args = list(args)
    if (getattr(program, "rhconvert", None) and not any(a in ("-i", "--input") or a.startswith("--input=") for a in args)
            and os.path.isfile(os.path.join(d, "keyword.input"))):
        convert_keywords(program, d)
        args = ["-i", "run.toml"] + args
    return args


_H5_SEEN = set()        # layouts that check_h5 has passed in this process


def h5_layout(path):
    """A hashable summary of the layout of an HDF5 file, read with h5py (about 0.1 s for a
    diagnostics.h5): the base name; every group path with its attribute names; every dataset path with
    shape, dtype, attribute names and the datasets its dimensions are attached to (dimension scales).
    None without h5py. Values are not in it."""
    try:
        import h5py
    except ImportError:
        return None
    items = []
    with h5py.File(path, "r") as f:
        def visit(name, obj):
            attrs = tuple(sorted(obj.attrs.keys()))
            if isinstance(obj, h5py.Dataset):
                scales = tuple(tuple(sorted(sc.name for sc in dim.values())) for dim in obj.dims
                               ) if "DIMENSION_LIST" in obj.attrs else ()
                items.append(("D", name, obj.shape, str(obj.dtype), attrs, scales))
            else:
                items.append(("G", name, attrs))
        items.append(("root", tuple(sorted(f.attrs.keys()))))
        f.visititems(visit)
    return (os.path.basename(path), tuple(sorted(items, key=repr)))


def check_h5(d):
    """With RH_H5_CHECK set in the environment (ctest sets it to 1 for the e2e tests, Q-99): the HDF5
    files that a run left in d are opened with the netCDF readers that are installed (rhtest.h5check);
    a problem ends the test. A file whose layout (h5_layout) was checked before in this process is not
    checked again (Q-138: the check costs 1 to 10 s a file); RH_H5_CHECK=all checks every file. Nothing
    happens without the variable or the modules."""
    mode = os.environ.get("RH_H5_CHECK")
    if not mode:
        return
    for name in ("result.h5", "state.h5", "diagnostics.h5", "rays.h5", "columns.h5"):
        path = os.path.join(d, name)
        if os.path.isfile(path):
            from . import h5check
            if mode != "all":
                try:
                    layout = h5_layout(path)
                except Exception:           # noqa: BLE001 - a file h5py cannot read: the full check reports it
                    layout = None
                if layout is not None:
                    if layout in _H5_SEEN:
                        continue
                    _H5_SEEN.add(layout)
            problems, _ = h5check.check_file(path)
            if problems:
                sys.exit("%s of the run in %s is not readable as netCDF:\n  %s" % (name, d, "\n  ".join(problems[:6])))


def _result(program, d, returncode, out, log, timed_out):
    """The common end of execute() and execute_streaming(): a timeout ends
    the test, the output goes to d/<log> (not written with log=None)."""
    if timed_out:
        sys.exit(f"{os.path.basename(program)} timed out in {d}")
    if log:
        with open(os.path.join(d, log), "w") as f:
            f.write(out)
    check_h5(d)
    return Result(program, d, returncode, out)


def execute(program, d, args=(), timeout=600, log="out.log"):
    """Run program in the directory d (a cli.Prog: with its --geometry and
    --mode arguments in front of args), its output (stdout and stderr merged)
    in d/<log> (not written with log=None). A timeout (seconds, None for
    none) ends the test."""
    prefix = getattr(program, "prefix", ())
    args = _args(program, d, args)
    program = os.path.abspath(program)
    try:
        r = subprocess.run([program, *prefix, *args], cwd=d, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return _result(program, d, None, "", log, True)
    return _result(program, d, r.returncode, r.stdout, log, False)


def execute_streaming(program, d, args=(), timeout=600, log="out.log", on_line=None):
    """execute(), reading the output line by line as the program writes it
    and calling on_line(line) for each, e.g. to create a STOP_RH file at a
    given point of the run. The timeout (seconds, None for none) kills the
    program; whatever ends the loop (an exception in on_line included), the
    timer is cancelled and the program does not outlive the call."""
    prefix = getattr(program, "prefix", ())
    args = _args(program, d, args)
    program = os.path.abspath(program)
    proc = subprocess.Popen([program, *prefix, *args], cwd=d, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True)
    timed_out = threading.Event()

    def kill():
        timed_out.set()
        proc.kill()

    timer = threading.Timer(timeout, kill) if timeout is not None else None
    if timer:
        timer.start()
    lines = []
    try:
        for line in proc.stdout:
            lines.append(line)
            if on_line:
                on_line(line)
        rc = proc.wait()
    finally:
        if timer:
            timer.cancel()
        if proc.poll() is None:
            proc.kill()
        proc.wait()
        proc.stdout.close()
    return _result(program, d, rc, "".join(lines), log, timed_out.is_set())


def make_field(src, geom, atmos, dst):
    """Write a magnetic field for the 2-D or 3-D atmosphere file atmos
    (tests/make_field.py; geom "2d" or "3d") to dst."""
    subprocess.run([sys.executable, "-I", os.path.join(src, "tests", "make_field.py"),
                    geom, atmos, dst], check=True, stdout=subprocess.DEVNULL)


# Programs run by the regression and stress scripts, which accept more than
# the two statuses above and measure what they use.

def completed(status):
    """The program completed: 0 = converged, 1-63 = completed with problems
    (bit 1: populations not converged, expected when a case stops after a few
    iterations); 70 = fatal error, above 128 a signal."""
    return 0 <= status <= 63


def shell_status(returncode):
    """The status a shell reports: 128 + the signal number where
    subprocess's returncode is the negative signal number."""
    return 128 - returncode if returncode < 0 else returncode


TIME = "/usr/bin/time"
TIME_FLAG = "-l" if sys.platform == "darwin" else "-v"


def have_time():
    """/usr/bin/time exists (GNU time on Linux, BSD time on macOS)."""
    return os.access(TIME, os.X_OK)


def execute_to_log(program, d, log="log.log", env=None, time_file="time.txt", args=()):
    """Run program in the directory d with stdout and stderr in d/<log>, as
    `cd d && /usr/bin/time -v -o time.txt program > log 2>&1`, and return the
    exit status as a shell reports it (128 + signal). The peak memory and the
    wall time come from /usr/bin/time (time_file None, or no /usr/bin/time:
    the program alone): the process that measures must itself be small. A
    child's ru_maxrss, which wait4 reports, starts at the resident size of
    its parent at the fork, and in a vfork child at the parent's high-water
    mark, so a Python process that has read a spectrum would put a floor of
    tens of MB under every measurement. env: the environment (default: this
    one). args: the command line arguments."""
    prefix = getattr(program, "prefix", ())
    args = _args(program, d, args)
    program = os.path.abspath(program)
    cmd = [TIME, TIME_FLAG, "-o", time_file, program] if time_file and have_time() else [program]
    cmd = cmd + list(prefix) + list(args)
    with open(os.path.join(d, log), "wb") as f:
        status = shell_status(subprocess.call(cmd, cwd=d, stdout=f, stderr=subprocess.STDOUT, env=env))
    check_h5(d)
    return status


def peak_rss_mb(d, time_file="time.txt"):
    """Peak resident set size in MB, rounded, from the time file that
    execute_to_log wrote in d (as the awk of the old run_tests.sh read it);
    None if there is no time file or it has no such line (a measurement that
    should exist but does not)."""
    try:
        with open(os.path.join(d, time_file), errors="replace") as f:
            lines = f.read().split("\n")
    except OSError:
        return None
    for l in lines:
        if sys.platform == "darwin":
            if "maximum resident set size" in l:
                return int("%.0f" % (float(l.split()[0]) / 1048576))
        elif "Maximum resident set size" in l:
            return int("%.0f" % (float(l.split()[-1]) / 1024))
    return None


# What marks a failed run in its log: a fatal error of RH, a sanitizer report,
# a crash. The text of the first report (with the line after it) is what the
# regression suite prints with a failure.
_SEGV_RE = re.compile(r"Segmentation", re.I)
_REPORT_RE = re.compile(r"TERMINATING_ERROR|AddressSanitizer|runtime error", re.I)
_NAN_RE = re.compile(r"(^|[^A-Za-z])NAN([^A-Za-z]|$)")


def log_problem(path):
    """A reason why the run with the log at path failed ("" if the log shows
    none): the first line with TERMINATING_ERROR, AddressSanitizer or
    runtime error and the next one (150 characters at most); else the first
    line that says Segmentation (the old run_tests.sh let a log with only
    that pass); else "NaN in log" if a NaN is printed."""
    with open(path, errors="replace") as f:
        lines = f.read().split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    for pattern in (_REPORT_RE, _SEGV_RE):
        for i, l in enumerate(lines):
            if pattern.search(l):
                return " ".join(lines[i:i + 2] + [""])[:150]       # grep -m1 -A1
    if any(_NAN_RE.search(l) for l in lines):
        return "NaN in log"
    return ""
