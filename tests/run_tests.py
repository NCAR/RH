#!/usr/bin/env python3
"""Regression tests for RH: compare a candidate build against an unmodified
baseline build on small, fast runs.

usage: run_tests.py --baseline DIR --candidate DIR [options]

  --baseline DIR   the reference build (e.g. upstream RH built with its
                   makefiles). DIR is a source tree with the programs built
                   in place or in build/, or a CMake build directory.
  --candidate DIR  the build under test, given the same way. Example
                   inputs, Atoms/, Atmos/ and Molecules/ are taken from its
                   source tree.
  --baseline-program=auto|old|rh
  --candidate-program=auto|old|rh (or with a space)
                   which programs of a side to run (Q-73 c2): the one program
                   `rh` (`rh --geometry=...`), or the old ones (rhf1d/rhf1d, ...:
                   upstream, builds before Q-73 c). auto (default): rh if the
                   build has it, else the old ones, so that a base from before
                   the switch still works. A build that has both (Q-73 c1)
                   is compared with --baseline-program=old. The --asan build
                   follows --candidate-program
  --asan DIR       also run the candidate cases with an AddressSanitizer
                   build, e.g. a CMake build directory configured with
                   -DRH_SANITIZE=address
  --exact          require byte-identical output between baseline and
                   candidate at 1 thread. Use for pure refactors / memory
                   management; leave off when summation order may change.
  --exact-all      with --exact semantics, and in addition compare every
                   regular file of the candidate's 1-thread run directory
                   with the baseline's, byte for byte (the cases, the ray
                   cases and the 2d/mem case; not 1d/kurucz_blank, which has no baseline run).
                   Excluded, at the top of the run directory only: the
                   files the harness writes (log.log, time.txt), time.out
                   and stats.toml. Fails too when a run directory is missing
                   or empty, or lacks spectrum.out. A file on one side
                   only fails, unless named in --allow-missing. Only the
                   baseline-vs-candidate comparisons at 1 thread are
                   compared this way; the comparisons at other thread
                   counts (candidate against its own 1-thread run) are
                   unchanged, since background.dat and brs.out differ in
                   record order, and the spectra at the 1e-9 level, from
                   run to run with more threads. Refused for an upstream RH
                   baseline (built with its makefiles), whose set of files
                   differs: the baseline must be a CMake build of modernize
                   or chrysalis. Reports per case: files compared,
                   identical, differing (sizes, first differing offset),
                   missing
  --by-value       (Q-97) with --exact-all: compare by value, as quantities of the
                   output schema (docs/OUTPUT.md, rhtest.quantities), every file
                   that rhtest.quantities reads, instead of byte for byte; the
                   other files (scratch files, text) stay byte-compared. Without
                   it, files of the same format are compared as bytes, and by
                   value a directory with *.h5 files (HDF5: /provenance ignored)
                   and the pairs of different formats (a keyword run's XDR files
                   against a TOML run's HDF5 files). On an unchanged build both
                   modes must agree: the self-test of the reader. Needs numpy
  --via-toml       the candidate side converts each case's keyword.input with its own
                   converter (`rh-convert` of its build, else `rh --convert`) and runs the case with
                   `-i converted.toml`; the baseline side runs the keyword file.
                   With --exact-all this is "each regression case from converted
                   TOML, byte-identical to the same case from keyword.input".
                   converted.toml and convert.log stay in the candidate's run
                   directories and are excluded from the comparison. A conversion
                   that fails fails the case.
  --baseline-converted
                   (Q-121) the baseline runs converted TOML too: its keyword.input is
                   converted with the candidate's converter (the same one as the
                   candidate's) and run with `-i converted.toml`, so both sides write
                   HDF5 and the comparison is HDF5 against HDF5. Implies --via-toml.
                   Refused for a baseline that cannot read TOML (upstream, the old
                   programs, builds before Q-72): without the flag such a baseline
                   keeps running the keyword files. With --reuse-baseline the hash
                   of the converter is part of the key of a saved baseline call, so a
                   changed converter runs the baseline again. Not with --via-xdr
  --store memory   (Q-75 a2, Q-76 b) the candidate keeps the background opacities
                   and the PRD weights in memory: as --via-toml, but the harness
                   first deletes from the converted TOML the lines that select the
                   file store (`store`, `file` and `reuse` of [storage.background],
                   a `background_file` of [ray], `store` of [storage.prd_weights])
                   and the `background` of [output] (Q-78 c);
                   a line that is not there is an error of the harness. The only value besides the default,
                   `file`. Implies --via-toml. Runs the 1-D and 2-D cases, the
                   ray cases, non_ice, lte_nh, boundary_tail (2-D), 2d/mem and
                   kurucz_blank; the 3-D cases are skipped (cost). Per case:
                   the candidate directory has no background.dat and no brs.out
                   (nor background.ray, nor PRD_*.dat),
                   and its log says "Background opacities kept in memory" (and, where
                   the baseline wrote PRD weight files, "PRD weights of ... kept in
                   memory"). The
                   spectra at 1 thread are compared as with --exact; with
                   --exact-all background.dat and brs.out (and the ray run's
                   background.ray) may be missing on the candidate side (only; any other file on one side still
                   fails; PRD_*.dat likewise). Ray cases: the ray run recomputes the background,
                   so the ray files (spectra) are compared at 1e-9 (--tol)
                   instead of byte for byte. 2d/mem: the limit is
                   (baseline + B) * max(memtol, 1.15), B = the baseline's
                   background.dat and PRD_*.dat
  --allow-missing NAMES
                   comma-separated names or glob patterns of files that may
                   exist on one side only (with --exact-all)
  --tol X          allowed relative difference otherwise. Defaults are set per
                   geometry from the noise of unmodified code against itself
                   at different thread counts: 1e-9 (1-D, 3-D) and 1e-7 (2-D,
                   whose shipped example is ill-conditioned, ~2e-9 noise)
  --threads "A B"  thread counts to check against the candidate's own
                   1-thread result (default "3 8": an uneven split of
                   the work and more threads than cores)
  --memtol X       candidate peak memory may be at most X times the
                   baseline's in the memory case (default 1.05)
  --via-xdr        (Q-107) only the restart cases (1d/restart, restart_j20, restart_hybrid,
                   restart_mol, 2d/restart; restart_prdangledep must be refused): the candidate
                   makes its first run from the keyword file as the baseline does, then
                   converts the keyword file of the restart with `PROGRAM --convert
                   --to-state=converted_state.h5` (the XDR files of the first run to a
                   state.h5), deletes the files of the first run, and runs the restart from
                   the converted TOML (`-i converted.toml`, restart.state_file =
                   converted_state.h5); the baseline restarts from the XDR files. With
                   --exact-all the restart is compared by value, every quantity bit for
                   bit (as --via-toml). Not with --via-toml or --store memory
  --only PATTERN   only run cases whose name contains PATTERN
  --skip PATTERN   skip cases whose name contains PATTERN
  --work DIR      scratch directory (default tests/work)
  --reuse-baseline DIR
                   take the baseline's runs from DIR instead of making them (Q-82):
                   DIR is the --work directory of an earlier run of the same mode
                   and shard. Every run of the baseline build is saved, always,
                   under WORK/baseline-calls/<run directory>/<k>/ (the files of the
                   run directory after the call, and the exit status; k counts the
                   calls in the directory: a ray case calls the baseline twice,
                   the main run and the ray run), and with this option a call is
                   restored from DIR/baseline-calls when it is saved there, was
                   made by the same baseline program (sha256) and the run
                   directory had the same contents before it (name, size and
                   hash of every file). Once a call of a directory runs, the later
                   calls of that directory run too, and a call that did not
                   complete is never restored. 2d/mem always runs (it measures the
                   baseline's memory). The summary says how many runs were reused
                   (baseline: N reused, M run) and a case record "[base reused]".
                   THE CALLER MUST GUARANTEE that nothing else the baseline reads
                   has changed since DIR was made: the baseline build, and the
                   inputs that come through ../../Atoms, ../../Atmos, ../../Molecules
                   and the example files (this program cannot see them: rh-verify
                   compares a fingerprint of them). Only for a CMake baseline
                   (not --baseline-program=old), not DIR = --work. The atmosphere
                   files the harness generates have a fixed modification time, which
                   goes into the atmosphere ID in the outputs

What is checked, per case (1-D, 2-D and 3-D geometries, with and without
Stokes, CRD only, two active atoms, ...):
  * candidate at 1 thread runs cleanly and matches the baseline
  * candidate at each thread count runs cleanly and matches its own
    1-thread result (up to floating-point summation order)
  * with --asan: no sanitizer reports at 1 thread and the largest count
    (3-D at the largest count only)
plus a memory-scaling case, a Kurucz line list with a leading blank line and
the stores of Q-76 (1d/prdangledep: PRD_ANGLE_DEP, Imu.dat; 1d/xrd: XRD with Ca II
from Atoms/CaII_XRD.atom, PRD weight files with subordinate lines; 1d/jgas_rerun: hybrid
PRD, a second run in the same directory reads Jgas.dat) and
ray mode (the solveray program of each side after a main run: 1-D with and
without a field, 2-D with a negative mux; the ray files, the ASCII table).

The code reads atomic data through hard-coded ../../Atoms paths, so runs
are made in WORK/runs/<name>, with WORK/Atoms etc. symlinked to the
candidate tree.

(Python 3.8 or newer.)
Standard library only. The tree logic is rhtest.tree, the comparison of
spectra rhtest.compare, the run directories rhtest.run.
"""
import sys

if sys.version_info < (3, 8):
    sys.exit("run_tests.py needs Python 3.8 or newer, this is %d.%d (%s).\n"
             "Run it with a newer python3."
             % (sys.version_info[0], sys.version_info[1], sys.executable))

import glob
import mmap
import os
import re
import shutil
import struct
import subprocess
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from rhtest import baseline, cli, compare, keywords, output, run, scratch, tree, workdir      # noqa: E402

HELP = __doc__.split("\n\n(Python 3.8")[0] + "\n"
USAGE = "\n".join(HELP.split("\n")[:5]) + "\n"

GEOMDIR = tree.GEOMDIR


def fail(message):
    print(message)
    sys.exit(1)


H5_ALLOWANCE_MB = 6   # (see the peak memory check)
MEMTOL_STORE = 1.15   # 2d/mem with the memory store: the factor on (baseline + background file)


def parse_args(argv):
    """The options, in order, as the old loop read them."""
    o = dict(baseline="", candidate="", asan="", exact=False, exact_all=False, via_toml=False, baseline_converted=False, via_xdr=False, by_value=False, store="file",
             allow_missing="", tol="", threads="3 8", baseline_program="auto", candidate_program="auto",
             memtol="1.05", only="", skip="", work=os.path.join(HERE, "work"), reuse_baseline="")
    with_value = {"--baseline": "baseline", "--candidate": "candidate", "--asan": "asan",
                  "--tol": "tol", "--threads": "threads", "--memtol": "memtol",
                  "--only": "only", "--store": "store", "--skip": "skip", "--work": "work", "--allow-missing": "allow_missing",
                  "--baseline-program": "baseline_program", "--candidate-program": "candidate_program",
                  "--reuse-baseline": "reuse_baseline"}
    # --option=value as well as --option value
    argv = [x for a in argv for x in (a.split("=", 1) if a.split("=", 1)[0] in with_value and "=" in a else [a])]
    i = 0
    while i < len(argv):
        a = argv[i]
        if a in with_value:
            if i + 1 >= len(argv):
                # the old loop never ended here: shift 2 failed and left the option
                fail("option needs a value: " + a)
            o[with_value[a]] = argv[i + 1]
            i += 2
        elif a == "--exact":
            o["exact"] = True
            i += 1
        elif a == "--via-toml":
            o["via_toml"] = True
            i += 1
        elif a == "--baseline-converted":
            o["baseline_converted"] = True
            o["via_toml"] = True
            i += 1
        elif a == "--via-xdr":
            o["via_xdr"] = True
            i += 1
        elif a == "--by-value":
            o["by_value"] = True
            i += 1
        elif a == "--exact-all":
            o["exact"] = o["exact_all"] = True
            i += 1
        elif a in ("-h", "--help"):
            sys.stdout.write(HELP)
            sys.exit(0)
        else:
            fail("unknown option: " + a)
    if not (o["baseline"] and o["candidate"]):
        sys.stdout.write(USAGE)
        sys.exit(1)
    if o["allow_missing"] and not o["exact_all"]:
        fail("--allow-missing needs --exact-all")
    if o["by_value"]:
        if not o["exact_all"]:
            fail("--by-value needs --exact-all")
        try:
            import numpy      # noqa: F401
        except ImportError:
            fail("--by-value needs numpy (rhtest.quantities)")
    if o["store"] not in ("file", "memory"):
        fail("--store needs file or memory, not '%s'" % o["store"])
    if o["store"] == "memory":
        o["via_toml"] = True
    if o["via_xdr"] and o["via_toml"]:
        fail("--via-xdr does not go with --via-toml, --baseline-converted or --store memory")
    for k in ("baseline_program", "candidate_program"):
        if o[k] not in tree.PROGRAM_KINDS:
            fail("--%s needs one of %s, not '%s'" % (k.replace("_", "-"), ", ".join(tree.PROGRAM_KINDS), o[k]))
    if o["reuse_baseline"] and o["baseline_program"] == "old":
        fail("--reuse-baseline: not with --baseline-program=old (the reuse is for CMake builds of the "
             "baseline only)")
    for t in o["threads"].split():
        if not (t.isdigit() and int(t) > 0):
            fail("--threads needs positive integers, not '%s'" % t)
    for k in ("tol", "memtol"):
        if o[k]:
            try:
                float(o[k])
            except ValueError:
                fail("--%s needs a number, not '%s'" % (k, o[k]))
    return o


def absdir(path, what):
    """cd DIR && pwd"""
    if not os.path.isdir(path):
        fail("%s: not a directory: %s" % (what, path))
    return os.path.abspath(path)


def perturb_molecules_out(path, out):
    """Write to out a copy of the NON_ICE file path (molecules.out, XDR:
    Nmolecule; per molecule the counted ID, Nv, NJ, Ediss, Tmin, Tmax, n[Nspace]
    and, when Nv and NJ are positive, E[Nv][NJ]; then nHmin[Nspace]) with
    every value the program applies changed: n x 0.5, nHmin x 2. Nv, NJ,
    Ediss, Tmin and Tmax are kept: they belong to the model, and since Q-85
    a3 the program refuses a file that differs in them (readonly.py tests
    that). A wrong application of n or nHmin by the program then fails the
    comparison with the baseline. Nspace is not in the file: it is the one for which the
    layout consumes exactly the bytes of the file."""
    raw = open(path, "rb").read()

    def layout(nsp):
        """(offsets of the doubles to change as (offset, kind)), or None."""
        pos, edits = 4, []
        if len(raw) < 4:
            return None
        nmol = struct.unpack(">i", raw[:4])[0]
        if nmol < 0:
            return None
        for _ in range(nmol):
            if pos + 8 > len(raw):
                return None
            length = struct.unpack(">i", raw[pos:pos + 4])[0]
            pos += 4
            if length:
                pos += 4 + 4 * ((length + 3) // 4)      # xdr_string: length, padded bytes
            if pos + 8 > len(raw):
                return None
            nv, nj = struct.unpack(">ii", raw[pos:pos + 8])
            pos += 8
            if pos + 24 + 8 * nsp > len(raw):
                return None
            edits += [(pos, "Ediss"), (pos + 8, "Tmin"), (pos + 16, "Tmax")]
            pos += 24
            edits += [(pos + 8 * i, "n") for i in range(nsp)]
            pos += 8 * nsp
            if nv > 0 and nj > 0:
                pos += 8 * nv * nj
        edits += [(pos + 8 * i, "nHmin") for i in range(nsp)]
        pos += 8 * nsp
        return edits if pos == len(raw) else None

    edits = None
    for nsp in range(1, len(raw) // 8 + 1):
        edits = layout(nsp)
        if edits:
            break
    if not edits:
        raise OSError("%s: not a molecules.out layout that perturb_molecules_out knows" % path)
    new = bytearray(raw)
    change = {"n": lambda x: 0.5 * x, "nHmin": lambda x: 2.0 * x, "Ediss": lambda x: 0.9 * x,
              "Tmin": lambda x: x + 7.0, "Tmax": lambda x: x - 11.0}
    for off, kind in edits:
        if kind in ("Ediss", "Tmin", "Tmax"):
            continue        # the program refuses a file that disagrees on them (Q-85 a3)
        new[off:off + 8] = struct.pack(">d", change[kind](struct.unpack(">d", raw[off:off + 8])[0]))
    with open(out, "wb") as f:
        f.write(bytes(new))


def result_h5_nspect(path):
    """The number of wavelengths of a TOML run's result.h5"""
    import h5py
    with h5py.File(path) as h:
        return int(h["lambda"].shape[0])


class Suite:
    def __init__(self, o):
        self.o = o
        self.exact = o["exact"]
        self.exact_all = o["exact_all"]
        self.by_value = o["by_value"]
        self.via_toml = o["via_toml"]
        self.baseline_converted = o["baseline_converted"]   # the baseline runs the candidate's converted TOML too (Q-121)
        self.via_xdr = o["via_xdr"]
        self.xdr_phase = False    # --via-xdr: the candidate's restart is being run (converted from the XDR files of its first run)
        self.first_outputs = ()   # --via-xdr: the files the candidate's first run made, deleted after the conversion
        self.memory = o["store"] == "memory"
        self.toml_extra = ""      # appended to the converted TOML of --via-toml (the jgas_rerun case)
        self.no_diagnostics = False   # the converted TOML of the peak memory run takes diagnostics_file = "none" (Q-99)
        self.allow_missing = [p for p in o["allow_missing"].split(",") if p]
        self.tol = o["tol"]
        self.threads = o["threads"].split()
        self.npass = self.nfail = self.nskip = 0
        self.failed = []
        self.rundir = ""            # the run directory the last prepare() made
        self.casedirs = []          # the run directories the current case made
        self.reuse = ""             # --reuse-baseline: the earlier work directory (main() checks it)
        self.calls = {}             # run directory name -> the number of baseline calls made in it
        self.fresh = set()          # run directory names where a baseline call ran: the later ones run too
        self.reused_dirs = set()    # the run directories restored from the earlier work directory
        self.nreused = self.nran = 0

    # -- reporting ------------------------------------------------------
    def record(self, status, name, detail, dirs=()):
        """dirs: the run directories behind a FAIL (the runs that were
        compared, or the one that failed)."""
        if status == "PASS":
            self.npass += 1
        elif status == "FAIL":
            self.nfail += 1
            self.failed.append(name)
        else:
            self.nskip += 1
        if any(d in self.reused_dirs for d in dirs):
            detail += " [base reused]"
        print("[%s] %-34s %s" % (status, name, detail))
        # Keep the logs of the runs behind a failure (the run directories
        # are reused by later cases), so that intermittent failures can be
        # looked at afterwards: in the directory itself for one run, in a
        # subdirectory named like each run directory for several. A run
        # without a log is named, so that a missing side shows
        dirs = [d for d in dirs if d and os.path.isdir(d)]
        if status == "FAIL" and dirs:
            keep = os.path.join(self.work, "failed", "%s_%s" % (
                name.replace(" ", "_").replace("/", "_").replace("=", "_"),
                time.strftime("%H%M%S")))
            for d in dirs:
                dst = keep if len(dirs) == 1 else os.path.join(keep, os.path.basename(d))
                os.makedirs(dst, exist_ok=True)
                for f in ("log.log", "keyword.input", "time.txt"):
                    try:
                        shutil.copy(os.path.join(d, f), dst)
                    except OSError:
                        pass
                if not os.path.isfile(os.path.join(d, "log.log")):
                    print("       no log.log in %s" % d)
            print("       log kept in %s" % keep)

    # -- run directories --------------------------------------------------
    def prepare(self, geom, name, label, n, mods):
        """Run directory WORK/runs/<label>_<geom>_<name>_n<n> from the
        candidate's example: keyword.input with N_THREADS, N_MAX_ITER = 4 and
        the modifications mods (KEY=VALUE or @H6_ACTIVE) set."""
        d = self.rundir = run.fresh_dir(self.wd, "%s_%s_%s_n%s" % (label, geom, name, n))
        self.casedirs.append(d)
        base_name = os.path.basename(d)         # a new run directory: no calls yet, nothing saved
        self.calls.pop(base_name, None)
        self.fresh.discard(base_name)
        self.reused_dirs.discard(d)
        baseline.clear(self.work, base_name)
        t = run.template(self.cand_src, GEOMDIR[geom])
        for f in sorted(os.listdir(t)):
            if not f.startswith(".") and os.path.isfile(os.path.join(t, f)):
                shutil.copy(os.path.join(t, f), d)
        pairs = [("N_THREADS", n), ("N_MAX_ITER", "4")]
        for m in mods:
            if m == "@H6_ACTIVE":
                self.h6_active(os.path.join(d, "atoms.input"))
            elif m == "@CAII_XRD":
                self.caii_xrd(os.path.join(d, "atoms.input"))
            elif "=" in m[1:]:
                pairs.append(tuple(m.split("=", 1)))
        keywords.edit_file(os.path.join(d, "keyword.input"), pairs)
        return d

    @staticmethod
    def h6_active(path):
        with open(path, newline="", errors="surrogateescape") as f:
            lines = f.read().split("\n")
        # B-59: an ACTIVE atom gets its initial solution and populations file
        lines = [re.sub(r"(H_6\.atom[ \t\r\f\v]+)PASSIVE.*", r"\1ACTIVE     ZERO_RADIATION    pops.H.out",
                        l, count=1) for l in lines]
        with open(path, "w", newline="", errors="surrogateescape") as f:
            f.write("\n".join(lines))

    @staticmethod
    def caii_xrd(path):
        """The Ca II atom of the example replaced by Atoms/CaII_XRD.atom, whose PRD lines
        share upper levels (3-0 and 3-1, 4-0, 4-1 and 4-2): with XRD = TRUE the lines have
        subordinate lines (Q-76 tests)."""
        with open(path, newline="", errors="surrogateescape") as f:
            text = f.read()
        assert text.count("CaII.atom") == 1, "%s: no CaII.atom line to replace" % path
        with open(path, "w", newline="", errors="surrogateescape") as f:
            f.write(text.replace("CaII.atom", "CaII_XRD.atom"))

    def is_toml(self, label):
        """The side ("base" or "cand") runs the TOML the candidate's converter wrote from the keyword
        file: the candidate with --via-toml, the baseline with --baseline-converted (Q-121)."""
        return self.baseline_converted if label == "base" else self.via_toml

    def converter(self, geom, ray=False, to_state=None):
        """The command line of the candidate's converter (Q-121: the baseline's keyword inputs are
        converted with it as well): rh-convert, else rh --convert, of the candidate's build."""
        return tree.converter_argv(self.cand_bin, geom, "ray" if ray else None, to_state)

    def converter_key(self, geom, ray=False):
        """What identifies the converter of a converted baseline call: the sha256 of its binary (rh-convert; for
        rh --convert the candidate's rh, which then also changes with every change of the candidate) and its argument
        vector, so that a changed converter invalidates the saved calls (Q-121)."""
        argv = self.converter(geom, ray)
        return baseline.file_digest(argv[0]) + " " + " ".join(argv[1:])

    def program(self, bin_dir, geom, ray=False):
        """The program of the side (its build directory bin_dir) for geometry geom
        (ray: for ray mode: rh --mode=ray, or the solveray program of the old ones)."""
        if ray:
            return tree.ray_program(bin_dir, geom, self.kind[bin_dir])
        return tree.program(bin_dir, geom, self.kind[bin_dir])

    def execute(self, bin_dir, geom, ray=False, saved=True):
        """Run the program of the tree in the last run directory (ray: ray mode,
        which runs after a main run); the exit
        status of the program (128 + signal). A run of the baseline is saved
        (rhtest.baseline), and restored from the --reuse-baseline directory when
        that has it (saved=False: not saved, not restored: 2d/mem)."""
        if not (saved and bin_dir == self.base_bin and self.base_bin != self.cand_bin):
            return self.run_program(bin_dir, geom, ray)
        d = self.rundir
        name = os.path.basename(d)
        k = self.calls.get(name, 0)
        self.calls[name] = k + 1
        prog = self.call_key(bin_dir, geom, ray)
        before = baseline.dir_digest(d)
        found = None
        if self.reuse and name not in self.fresh:
            found = baseline.find(self.reuse, name, k, prog, before, run.completed)
        if found:
            rc, src = found
            baseline.restore(d, src)
            self.nreused += 1
            self.reused_dirs.add(d)
            baseline.save(self.work, name, k, d, rc, prog, before, from_dir=src)
            return rc
        self.fresh.add(name)
        self.nran += 1
        rc = self.run_program(bin_dir, geom, ray)
        baseline.save(self.work, name, k, d, rc, prog, before)
        return rc

    def call_key(self, bin_dir, geom, ray=False):
        """What identifies the program call of the baseline: the sha256 of the program and its
        whole argument vector (the prefix of the program: --geometry=..., --mode=ray; paths
        under the run directory or the work directory made relative, so that the same call
        in another verify gives the same key)."""
        prog = self.program(bin_dir, geom, ray)
        args = [str(a).replace(self.rundir, ".").replace(os.path.abspath(self.work), "<work>")
                for a in getattr(prog, "prefix", ())]
        key = baseline.file_digest(os.path.abspath(prog)) + " " + " ".join(args)
        if self.baseline_converted:
            key += " | converted by " + self.converter_key(geom, ray)
        return key

    XDR_RESULT_FILES = ("spectrum.out", "atmos.out", "geometry.out", "flux.out", "input.out")

    def converted_result_oracle(self):
        """--via-xdr: the quantities of the XDR results of the first run (still in the run directory) against those of
        converted_result.h5, which the conversion wrote from them: by value, every quantity bit for bit (Q-107).
        Returns (ok, text)."""
        d = self.rundir
        x, h = os.path.join(d, ".xdr_results"), os.path.join(d, ".h5_results")
        for p in (x, h):
            os.makedirs(p, exist_ok=True)
        try:
            for f in self.XDR_RESULT_FILES:
                if os.path.exists(os.path.join(d, f)):
                    shutil.copy(os.path.join(d, f), x)
            if not os.path.exists(os.path.join(d, "converted_result.h5")):
                return False, "no converted_result.h5"
            shutil.copy(os.path.join(d, "converted_result.h5"), os.path.join(h, "result.h5"))
            ok, summary, lines = compare.compare_dirs(x, h, by_value=True)
            return ok, "; ".join([summary] + lines[:3])
        finally:
            shutil.rmtree(x, ignore_errors=True)
            shutil.rmtree(h, ignore_errors=True)

    def run_program(self, bin_dir, geom, ray=False):
        """execute() without the saving: run the program. Sanitizers exit with 99 when
        they report an error (their default, 1, would look like "not
        converged")."""
        env = dict(os.environ, ASAN_OPTIONS="detect_leaks=0:exitcode=99",
                   UBSAN_OPTIONS="exitcode=99")
        prog = self.program(bin_dir, geom, ray)
        is_base = bin_dir == self.base_bin
        if not (self.baseline_converted if is_base else (self.via_toml or self.xdr_phase)):
            return run.execute_to_log(prog, self.rundir, env=env)
        # --via-toml: the candidate converts the keyword file (in ray mode too:
        # [ray] from ray.input), then runs the TOML. --via-xdr (the restart of the candidate): the
        # conversion reads the XDR files of the first run into converted_state.h5 (Q-107), which
        # the TOML restarts from
        toml, convlog = ("converted_ray.toml", "convert_ray.log") if ray else ("converted.toml", "convert.log")
        to_state = ("--to-state=converted_state.h5",) if self.xdr_phase else ()
        with open(os.path.join(self.rundir, toml), "wb") as out, \
                open(os.path.join(self.rundir, convlog), "wb") as err:
            rc = run.shell_status(subprocess.call(self.converter(geom, ray, to_state[0].split("=", 1)[1] if to_state else None),
                                                  cwd=self.rundir, stdout=out, stderr=err, env=env))
        if rc == 0 and self.xdr_phase:
            self.result_oracle = self.converted_result_oracle()
            # the TOML restart writes result.h5 and state.h5 and no XDR file: what the first run left would be
            # compared with the baseline's restart files, which it overwrote (the converted state is what it reads)
            for f in self.first_outputs:
                if f not in self.EXCLUDE_ALL and f not in ("converted_state.h5", "converted_result.h5"):
                    path = os.path.join(self.rundir, f)
                    if os.path.isfile(path) or os.path.islink(path):
                        os.remove(path)
        if rc != 0:
            with open(os.path.join(self.rundir, "log.log"), "w") as log:
                log.write("--convert failed (status %d):\n" % rc)
                with open(os.path.join(self.rundir, convlog), errors="replace") as err:
                    log.write(err.read())
            return rc
        if self.toml_extra and not ray:
            # a restart that the keyword file has no keyword for (Jgas.dat of the working directory,
            # B-104 and Q-77 c: a TOML run reads it only when it is named)
            with open(os.path.join(self.rundir, toml), "a") as f:
                f.write(self.toml_extra)
        if self.no_diagnostics:
            # the peak memory of a run is measured in the default configuration: result.h5 and state.h5 on,
            # diagnostics.h5 (opt-in, not in a default TOML run; the converter turns it on with the keywords
            # that write opacity.out and the like) off (Q-99)
            path = os.path.join(self.rundir, toml)
            with open(path, newline="") as f:
                text = f.read()
            assert text.count("\n[output]\n") == 1
            with open(path, "w", newline="") as f:
                f.write(text.replace("\n[output]\n", '\n[output]\ndiagnostics_file = "none"\n'))
        if self.memory:
            try:
                self.memory_toml(os.path.join(self.rundir, toml))
            except AssertionError as e:
                with open(os.path.join(self.rundir, "log.log"), "w") as log:
                    log.write("harness error: %s\n" % e)
                return 99
        return run.execute_to_log(prog, self.rundir, env=env, args=("-i", toml))

    # The files of the file store: not written (and not changed by a ray run)
    # by a run with the memory store (background.ray: the baseline's ray run
    # with a field writes the recomputed background there; PRD_*.dat: the weights
    # of the PRD lines, Q-76 b)
    BACKGROUND_FILES = ("background.dat", "brs.out", "background.ray", "PRD_*.dat", "Imu.dat")

    @staticmethod
    def memory_toml(path):
        """--store memory: delete from the converted TOML in path the lines that
        select the file store: `store`, `file` and `reuse` of [storage.background]
        (`store` and `file` must be there; the converter writes `reuse` only
        for some cases), a `background_file` of [ray] (optional), the `store`
        of [storage.prd_weights] and of [storage.imu] (both must be there) and
        the `background = true` of [output] (Q-78 c: with no file store it asks for the
        copy of the index, which the memory run is to write none of; optional).
        An AssertionError when a required line is not there."""
        with open(path, newline="") as f:
            lines = f.read().split("\n")
        table, out, found = "", [], set()
        for l in lines:
            m = re.match(r"\s*\[([^\]]*)\]\s*$", l)
            if m:
                table = m.group(1).strip()
            key = re.match(r"\s*([A-Za-z_][\w-]*)\s*=", l)
            key = key.group(1) if key else ""
            if (table == "storage.background" and key in ("store", "file", "reuse")) or \
                    (table == "storage.prd_weights" and key == "store") or \
                    (table == "storage.imu" and key == "store") or \
                    (table == "output" and key == "background") or \
                    (table == "ray" and key == "background_file"):
                found.add((table, key))
                continue
            out.append(l)
        need = {("storage.background", k) for k in ("store", "file")} | {("storage.prd_weights", "store"), ("storage.imu", "store")}
        assert need <= found, "%s: no line %s to delete for the memory store" % (
            os.path.basename(path), sorted(need - found))
        with open(path, "w", newline="") as f:
            f.write("\n".join(out))

    def check_memory(self, cid, d, bdir=None):
        """--store memory: the candidate's run directory d has neither background.dat,
        brs.out, background.ray nor PRD_*.dat or Imu.dat, and its log (the main run's) says that the background is
        kept in memory, and, if the baseline's directory bdir has PRD weight files, that the PRD weights are, and, if it has Imu.dat, Imu."""
        if not self.memory:
            return
        problems = ["%s exists" % f for f in self.BACKGROUND_FILES if glob.glob(os.path.join(d, f))]
        prd = bdir is not None and bool(glob.glob(os.path.join(bdir, "PRD_*.dat")))
        imu = bdir is not None and bool(glob.glob(os.path.join(bdir, "Imu.dat")))
        try:
            with open(os.path.join(d, "log.log"), errors="replace") as f:
                log = f.read()
            if "Background opacities kept in memory" not in log:
                problems.append('log lacks "Background opacities kept in memory"')
            if prd and not re.search(r"PRD weights of \S+ \d+-\d+ kept in memory", log):
                problems.append('log lacks "PRD weights of ... kept in memory"')
            if imu and "Imu kept in memory" not in log:
                problems.append('log lacks "Imu kept in memory"')
        except OSError as e:
            problems.append("no log: %s" % e)
        self.record("FAIL" if problems else "PASS", "%s memory store" % cid,
                    "; ".join(problems) or "no background.dat, no brs.out%s%s, background%s%s kept in memory" % (
                        ", no PRD_*.dat" if prd else "", ", no Imu.dat" if imu else "",
                        " and PRD weights" if prd else "", " and Imu" if imu else ""), [d])

    def problem(self):
        return run.log_problem(os.path.join(self.rundir, "log.log"))

    def compare(self, a, b, geom, exact=False):
        """(ok, text) of the spectra of two run directories."""
        tol = self.tol or ("1e-7" if geom == "2d" else "1e-9")
        status, text = compare.compare_spectra(
            os.path.join(a, "spectrum.out"), os.path.join(b, "spectrum.out"),
            tol=float(tol), exact=exact,
            stokes=True if keywords.has_stokes_input(os.path.join(a, "keyword.input")) else None)
        return status == 0, text

    # Files the harness writes into the run directories, and files that are
    # not results (time.out: no longer written, Q-79; stats.toml: the timings)
    EXCLUDE_ALL = ("log.log", "time.txt", "time.out", "stats.toml", "converted.toml", "convert.log",
                   "converted_ray.toml", "convert_ray.log")

    def compare_all(self, cid, a, b, missing_candidate=()):
        """--exact-all: every file of the run directories a (baseline) and b
        (candidate), byte for byte; one line per case, the problems under it."""
        if not self.exact_all:
            return
        ok, text, lines = compare.compare_dirs(
            a, b, exclude=self.EXCLUDE_ALL + (("converted_state.h5", "converted_result.h5") if self.via_xdr else ()), allow_missing=self.allow_missing,
            allow_missing_candidate=(tuple(self.BACKGROUND_FILES) if self.memory else ()) + tuple(missing_candidate),
            by_value=self.by_value)
        self.record("PASS" if ok else "FAIL", "%s all files vs baseline" % cid, text, [a, b])
        for l in lines:
            print("       " + l)

    # -- the cases ---------------------------------------------------------
    def run_case(self, geom, name, mods):
        cid = "%s/%s" % (geom, name)
        if self.memory and geom == "3d":
            self.record("SKIP", cid, "--store memory: 3-D cases are not run (cost)")
            return
        threads_max = max(self.threads, key=int) if self.threads else ""
        self.prepare(geom, name, "base", "1", mods)
        B1 = self.rundir
        rc = self.execute(self.base_bin, geom)
        if not run.completed(rc):
            self.record("SKIP", cid, "baseline itself failed (rc=%d), nothing to compare against" % rc)
            return

        self.prepare(geom, name, "cand", "1", mods)
        C1 = self.rundir
        rc = self.execute(self.cand_bin, geom)
        why = self.problem()
        if not run.completed(rc) or why:
            self.record("FAIL", "%s candidate N=1" % cid, "rc=%d %s" % (rc, why), [C1])
            return
        ok, text = self.compare(B1, C1, geom, exact=self.exact)
        self.record("PASS" if ok else "FAIL", "%s candidate N=1 vs baseline" % cid, text, [B1, C1])
        self.check_memory(cid, C1, B1)
        self.compare_all(cid, B1, C1)

        for n in self.threads:
            self.prepare(geom, name, "cand", n, mods)
            CN = self.rundir
            rc = self.execute(self.cand_bin, geom)
            why = self.problem()
            if not run.completed(rc) or why:
                self.record("FAIL", "%s candidate N=%s" % (cid, n), "rc=%d %s" % (rc, why), [CN])
                continue
            ok, text = self.compare(C1, CN, geom)
            self.record("PASS" if ok else "FAIL", "%s N=%s vs N=1" % (cid, n), text, [C1, CN])

        if not self.asan_bin:
            return
        # 3-D only at the largest count: the code that runs only with one
        # thread (Gamma and the rates accumulated in place, the background
        # without workers) is shared by all geometries and checked by the
        # cheaper cases, and 3-D under the sanitizers at 1 thread took 105 s
        # of CI's slowest job
        counts = ["1"] + ([threads_max] if threads_max else [])
        if geom == "3d":
            counts = [threads_max] if threads_max else []
        for n in counts:
            self.prepare(geom, name, "asan", n, mods)
            rc = self.execute(self.asan_bin, geom)
            why = self.problem()
            if run.completed(rc) and not why:
                self.record("PASS", "%s ASan N=%s" % (cid, n), "clean")
            else:
                self.record("FAIL", "%s ASan N=%s" % (cid, n), "rc=%d %s" % (rc, why), [self.rundir])

    def mapped_mb(self, bin_dir, d):
        """MB of the background file that the program in bin dir maps
        read-only (P-18, recognised by its warning text) in run dir d: the
        pages it reads count in the peak RSS but are clean, shared page
        cache, which pread used to copy from, not memory the program
        allocates. 0 for a program that reads the file with pread."""
        prog = self.program(bin_dir, "2d")
        bg = os.path.join(d, "background.dat")
        with open(str(prog), "rb") as f:
            maps = False
            if os.fstat(f.fileno()).st_size > 0:
                with mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as m:
                    maps = m.find(b"Cannot map the background file") >= 0
        if maps and os.path.isfile(bg):
            return int("%.0f" % (os.path.getsize(bg) / 1048576))
        return 0

    def rss_mb(self):
        """Peak RSS of the last run in MB; OSError (a failure of the case)
        where it was not measured."""
        mb = run.peak_rss_mb(self.rundir)
        if mb is None:
            raise OSError("no peak memory in %s/time.txt" % self.rundir)
        return mb

    def run_mem_case(self):
        """Peak memory must not grow with the number of wavelengths on a
        large grid. (Per-wavelength caching of opacity buffers once added
        Nspect*Nspace*40 bytes.) Both runs use SOLVER = NG with the Ng
        settings the shipped 2-D keyword file had before S-11 made ANDERSON
        the 2-D default, so that a change of the default solver does not
        count as growth and Ng's history is still measured. 96 columns:
        about 115 MB, of which 8 MB do not grow with the grid; the old
        caching would add about 85% to the part that does, at any grid size.
        A program that maps the background file (P-18) has its pages in its
        RSS too (26 MB here); they are page cache, not allocations, and are
        not counted for either program (mapped_mb)."""
        if not run.have_time():
            self.record("SKIP", "2d/mem", "no /usr/bin/time")
            return
        tiled = os.path.join(self.work, "tiled_2d.atmos")
        tdir = run.fresh_dir(self.wd, "tile_2d_mem")       # the output of the tiling
        with open(os.path.join(tdir, "log.log"), "w") as log:
            r = subprocess.run([sys.executable, "-I", os.path.join(HERE, "make_tiled_2d_atmos.py"),
                                os.path.join(self.cand_src, "Atmos", "FALC_03x82.atmos"), tiled,
                                "96"], stdout=log, stderr=subprocess.STDOUT)
        if r.returncode == 0:
            run.fix_mtime(tiled)
        if r.returncode != 0:
            with open(os.path.join(tdir, "log.log")) as log:
                sys.stdout.write("".join("       " + l for l in log.readlines()[-20:]))
            self.record("FAIL", "2d/mem", "tiling failed", [tdir])
            return
        mods = ["ATMOS_FILE=" + tiled, "N_MAX_ITER=1", "SOLVER=NG", "NG_DELAY=6", "NG_ORDER=2",
                "NG_PERIOD=3", "PRD_ITER_LIMIT=1.0E-2"]
        self.prepare("2d", "mem", "base", "1", mods)
        B = self.rundir
        self.no_diagnostics = self.baseline_converted       # (a converted baseline too: the default configuration)
        try:
            rc = self.execute(self.base_bin, "2d", saved=False)     # measures the baseline's memory: always runs
        finally:
            self.no_diagnostics = False
        self.nran += 1
        if not run.completed(rc):
            self.record("SKIP", "2d/mem", "baseline failed (rc=%d)" % rc)
            return
        bm_raw = self.rss_mb()
        self.prepare("2d", "mem", "cand", "1", mods)
        C = self.rundir
        self.no_diagnostics = True
        try:
            rc = self.execute(self.cand_bin, "2d")
        finally:
            self.no_diagnostics = False
        why = self.problem()
        if not run.completed(rc) or why:
            self.record("FAIL", "2d/mem candidate", "rc=%d %s" % (rc, why), [C])
            return
        # Peak RSS without the mapped background file of either program (P-18)
        bmap = self.mapped_mb(self.base_bin, B)
        cmap = self.mapped_mb(self.cand_bin, C)
        bm = bm_raw - bmap
        cm = self.rss_mb() - cmap
        note = ("limit x%s; mapped background file not counted: baseline %d MB, candidate %d MB"
                % (self.o["memtol"], bmap, cmap))
        limit = bm * float(self.o["memtol"])
        if self.memory:
            # the candidate holds the background in its own memory: about the size of the baseline's file
            bg = sum(os.path.getsize(f) for f in glob.glob(os.path.join(B, "background.dat")) +
                     glob.glob(os.path.join(B, "PRD_*.dat"))) / 1048576
            # the sum is an estimate of the candidate's peak (131 MB against a limit of 136 MB at
            # x1.05): x1.15 here absorbs 10% of noise of the peak RSS (--memtol may raise it further)
            factor = max(float(self.o["memtol"]), MEMTOL_STORE)
            limit = (bm + bg) * factor
            note += ("; memory store: B = %.1f MB (the baseline's background.dat and PRD_*.dat) added to the baseline,"
                     " limit x%s" % (bg, factor))
        # The HDF5 library costs a fixed amount of RSS when it first runs: H5open alone is about 4.3 MB
        # (a standalone C test, Q-99), most of it code and tables, not data. A candidate that writes
        # HDF5 files (a TOML run) against a baseline that writes none (a keyword run) gets 6 MB on
        # top of the limit; the term disappears once both sides write HDF5.
        if glob.glob(os.path.join(C, "*.h5")) and not glob.glob(os.path.join(B, "*.h5")):
            limit += H5_ALLOWANCE_MB
            note += "; HDF5 library allowance +%d MB" % H5_ALLOWANCE_MB
        text = "candidate %d MB vs baseline %d MB (%s)" % (cm, bm, note)
        self.record("PASS" if cm <= limit else "FAIL", "2d/mem peak memory", text, [B, C])
        self.check_memory("2d/mem", C, B)
        self.compare_all("2d/mem", B, C)

    def run_kurucz_blank_case(self):
        """A Kurucz list with a leading blank line (as downloaded from the
        current kurucz.cfa.harvard.edu) must give the same result as the file
        without it."""
        mods = ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none"]
        A = self.prepare("1d", "kurucz", "cand", "1", mods)
        with open(os.path.join(A, "kurucz.input"), "w") as f:
            f.write("../../Atoms/Kurucz/gf0400.10\n")
        rc = self.execute(self.cand_bin, "1d")
        why = self.problem()
        if not run.completed(rc) or why:
            self.record("FAIL", "1d/kurucz_blank reference", "rc=%d %s" % (rc, why), [A])
            return
        B = self.prepare("1d", "kurucz_blank", "cand", "1", mods)
        with open(os.path.join(self.cand_src, "Atoms", "Kurucz", "gf0400.10"), "rb") as f:
            data = f.read()
        with open(os.path.join(B, "kurucz_blank.dat"), "wb") as f:
            f.write(b"\n" + data)
        with open(os.path.join(B, "kurucz.input"), "w") as f:
            f.write("./kurucz_blank.dat\n")
        rc = self.execute(self.cand_bin, "1d")
        why = self.problem()
        if not run.completed(rc) or why:
            self.record("FAIL", "1d/kurucz_blank", "rc=%d %s" % (rc, why), [B])
            return
        ok, text = self.compare(A, B, "1d", exact=True)
        if ok:
            self.record("PASS", "1d/kurucz_blank", "same as without the blank line")
        else:
            self.record("FAIL", "1d/kurucz_blank", text, [A, B])

    # Ray mode (Q-73 c): after a main run, the solveray program of each side
    # computes one ray in the same directory. (3-D stays out: the cost.)
    # name, geometry, modifications of the main run, ray.input
    RAY_CASES = (
        # with a field: the background is recomputed for the ray; chi and S at three wavelengths
        ("ray_field", "1d", ["STOKES_MODE=FIELD_FREE"], "0.5\n3\n10 100 200\n"),
        # no field, XDR_ENDIAN = FALSE: the ASCII table; two wavelengths
        ("ray_ascii", "1d", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "XDR_ENDIAN=FALSE"],
         "0.5\n2\n10 100\n"),
        # a negative mux (the file name has one more character)
        ("ray_negmux", "2d", [], "-0.5 0.5\n2\n10 100\n"),
    )

    @staticmethod
    def snapshot(d):
        """{name: contents} of the regular files at the top of the run directory d, without
        the ones the harness writes."""
        out = {}
        for f in sorted(os.listdir(d)):
            p = os.path.join(d, f)
            if os.path.isfile(p) and not os.path.islink(p) and f not in Suite.EXCLUDE_ALL:
                with open(p, "rb") as x:
                    out[f] = x.read()
        return out

    def run_ray_case(self, name, geom, mods, ray_input):
        """The main run, then ray mode in the same directory, on each side;
        compared: the files the ray run writes (spectrum_*: the direction, I,
        chi and S, Q, U, V; the ASCII table), the files that it changes (the
        same set on both sides; contents with --exact-all) and the main run's
        spectrum.out after it."""
        cid = "%s/%s" % (geom, name)
        side = {}
        for label, bin_dir, fatal in (("base", self.base_bin, False), ("cand", self.cand_bin, True)):
            d = self.prepare(geom, name, label, "1", mods)
            if not os.access(tree.ray_program(bin_dir, geom), os.X_OK):
                self.record("SKIP", cid, "no solveray program in %s" % bin_dir)
                return
            with open(os.path.join(d, "ray.input"), "w") as f:
                f.write(ray_input)
            for what, ray in (("", False), (" ray", True)):
                rc = self.execute(bin_dir, geom, ray=ray)
                why = self.problem()
                if not run.completed(rc) or why:
                    if fatal:
                        self.record("FAIL", "%s %s%s run" % (cid, label, what), "rc=%d %s" % (rc, why), [d])
                    else:
                        self.record("SKIP", cid, "baseline%s run failed (rc=%d), nothing to compare against"
                                    % (what, rc))
                    return
                if not ray:
                    before = self.snapshot(d)
                    if self.memory and label == "cand":
                        self.check_memory(cid, d)
            after = self.snapshot(d)
            side[label] = (d, {f for f in after if f not in before},
                           {f for f in before if after.get(f) != before[f]})
        (B, new_b, chg_b), (C, new_c, chg_c) = side["base"], side["cand"]
        # the HDF5 files of a TOML candidate (rays.h5: the ray's group) have no counterpart in the baseline's
        # run; e2e/output_rays.py compares rays.h5 with the XDR ray file by value
        both_h5 = self.baseline_converted    # (Q-121: both sides write rays.h5 and no XDR ray files)
        if not both_h5:
            new_c = {f for f in new_c if not f.endswith(".h5")}
            chg_c = {f for f in chg_c if not f.endswith(".h5")}
        ray_exact = self.exact
        if self.memory:
            # the candidate has no background.dat and brs.out, which the baseline's ray run may
            # change; the ray run recomputes the background, so its spectra are compared at 1e-9
            new_b, chg_b = new_b.difference(self.BACKGROUND_FILES), chg_b.difference(self.BACKGROUND_FILES)
            ray_exact = False

        tol = float(self.tol or ("1e-9" if self.memory or geom != "2d" else "1e-7"))
        # a TOML candidate (Q-100) writes no XDR files: its ray intensities are in rays.h5, compared by value
        h5cand = not os.path.exists(os.path.join(C, "spectrum.out"))
        if both_h5:
            xb, arrays, nspect = [], {}, 0
        else:
            raw, lam, arrays, nspect = output.read_spectrum_file(
                os.path.join(B if h5cand else C, "spectrum.out"),
                True if keywords.has_stokes_input(os.path.join(B if h5cand else C, "keyword.input")) else None)
        if h5cand and not both_h5:
            xb = sorted(f for f in new_b if f.startswith("spectrum_") and not f.endswith(".asc"))
            new_b = {f for f in new_b if f not in xb}
            chg_b = {f for f in chg_b if f.endswith(".h5")}
        nh, stokes = (1 if geom == "1d" else 2), "Q" in arrays
        problems, lines = [], []
        if new_b != new_c:
            problems.append("files written: baseline %s, candidate %s" % (sorted(new_b), sorted(new_c)))
        rays = sorted(f for f in new_b & new_c if f.startswith("spectrum_"))
        if both_h5:
            if "rays.h5" not in new_b:
                problems.append("no rays.h5 written")
        elif h5cand:
            status, text = compare.compare_ray_h5([os.path.join(B, f) for f in xb], os.path.join(C, "rays.h5"),
                                                  tol=tol, exact=ray_exact)
            lines.append("rays.h5: %s" % text)
            if status != 0:
                problems.append("rays.h5: %s" % text)
        elif not any(not f.endswith(".asc") for f in rays):
            problems.append("no ray file spectrum_* written")
        if name == "ray_ascii" and not h5cand and not any(f.endswith(".asc") for f in rays):
            problems.append("no ASCII table written")
        for f in sorted(new_b & new_c):
            a, b = os.path.join(B, f), os.path.join(C, f)
            if f.endswith(".h5"):
                status, text = compare.compare_h5_files(a, b, tol=tol, exact=ray_exact)
            elif f.endswith(".asc"):
                status, text = compare.compare_tables(a, b, tol=max(tol, 1e-5), exact=self.exact)
            elif f.startswith("spectrum_"):
                status, text = compare.compare_ray_files(a, b, nh, nspect, stokes, tol=tol, exact=ray_exact)
            else:
                same = self.snapshot(B)[f] == self.snapshot(C)[f]       # any other new file: its bytes
                if not same and scratch.is_scratch_name(f):             # a scratch file with a header (Q-98): its records
                    same = scratch.identical(a, b)[0]
                status, text = (0, "identical") if same else (1, "differs")
            lines.append("%s: %s" % (f, text))
            if status != 0:
                problems.append("%s: %s" % (f, text))
        self.record("FAIL" if problems else "PASS", "%s ray files vs baseline" % cid,
                    "; ".join(problems) if problems else "; ".join(lines), [B, C])

        problems = []
        if chg_b != chg_c:
            problems.append("files changed by the ray run: baseline %s, candidate %s" % (sorted(chg_b),
                                                                                      sorted(chg_c)))
        ok, text = self.compare(B, C, geom, exact=self.exact)
        if not ok:
            problems.append(text)
        self.record("FAIL" if problems else "PASS", "%s main run after ray vs baseline" % cid,
                    "; ".join(problems) if problems else "%s (the ray run changed %s)" % (
                        text, ", ".join(sorted(chg_c)) or "no file"), [B, C])
        self.compare_all(cid, B, C, missing_candidate=xb if h5cand else ())

    def base_is_upstream(self):
        """The baseline is upstream RH (or another build with its makefiles): no CMakeCache.txt, as for the
        --exact-all and --reuse-baseline refusals."""
        return not os.path.isfile(os.path.join(self.base_bin, "CMakeCache.txt"))

    def run_non_ice_case(self):
        """NON_ICE = TRUE with SOLVE_NE = ITERATION (Q-74 b): the molecular
        concentrations of a previous run (molecules.out, made by a candidate
        run of the same atmosphere without NON_ICE, then perturbed so that
        every applied value differs) are read once and applied
        in every Background() call of the iteration; the legacy program read
        the file in each of them. Baseline and candidate must agree (the
        candidate also from the converted TOML with --via-toml), which is
        the check that the program applies the values of the file."""
        mods = ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "SOLVER=NG", "SOLVE_NE=ITERATION"]
        G = self.prepare("1d", "non_ice_gen", "cand", "1", mods)
        rc = self.execute(self.cand_bin, "1d")
        why = self.problem()
        mol = os.path.join(G, "molecules.out")
        both_toml = self.is_toml("base") and self.is_toml("cand")      # no keyword run anywhere: no XDR file
        if self.via_toml and not both_toml:
            # the generating run is the candidate's TOML run: it writes state.h5 and no molecules.out;
            # the XDR file for the keyword runs comes from a keyword run of the baseline
            if run.completed(rc) and not why:
                G2 = self.prepare("1d", "non_ice_gen", "base", "1", mods)
                rc = self.execute(self.base_bin, "1d")
                why = self.problem()
                mol = os.path.join(G2, "molecules.out")
        if not run.completed(rc) or why or not (os.path.isfile(mol) or both_toml):
            self.record("FAIL", "1d/non_ice generating run", "rc=%d %s" % (rc, why or "no molecules.out"), [G])
            return
        pert = os.path.join(G, "molecules.perturbed")
        if not both_toml:
            perturb_molecules_out(mol, pert)
        pert_h5 = None
        if self.via_toml:
            # the TOML candidate reads the concentrations from state.h5 (Q-100)
            pert_h5 = os.path.join(G, "state.perturbed.h5")
            perturb_state_h5(os.path.join(G, "state.h5"), pert_h5)
        dirs = {}
        for label, bin_dir, fatal in (("base", self.base_bin, False), ("cand", self.cand_bin, True)):
            d = dirs[label] = self.prepare("1d", "non_ice", label, "1", mods + ["NON_ICE=TRUE"])
            if not both_toml:
                shutil.copy(pert, os.path.join(d, "molecules.out"))
            if pert_h5 and self.is_toml(label):
                shutil.copy(pert_h5, os.path.join(d, "state.h5"))
            rc = self.execute(bin_dir, "1d")
            why = self.problem()
            if not run.completed(rc) or why:
                if fatal:
                    self.record("FAIL", "1d/non_ice %s run" % label, "rc=%d %s" % (rc, why), [d])
                else:
                    self.record("SKIP", "1d/non_ice", "baseline run failed (rc=%d)" % rc)
                return
        ok, text = self.compare(dirs["base"], dirs["cand"], "1d", exact=self.exact)
        self.record("PASS" if ok else "FAIL", "1d/non_ice vs baseline", text, [dirs["base"], dirs["cand"]])
        self.compare_all("1d/non_ice", dirs["base"], dirs["cand"])
        if self.asan_bin:
            self.prepare("1d", "non_ice", "asan", "1", mods + ["NON_ICE=TRUE"])
            if not both_toml:
                shutil.copy(pert, os.path.join(self.rundir, "molecules.out"))
            if pert_h5:
                shutil.copy(pert_h5, os.path.join(self.rundir, "state.h5"))
            rc = self.execute(self.asan_bin, "1d")
            why = self.problem()
            if run.completed(rc) and not why:
                self.record("PASS", "1d/non_ice ASan N=1", "clean")
            else:
                self.record("FAIL", "1d/non_ice ASan N=1", "rc=%d %s" % (rc, why), [self.rundir])

    @staticmethod
    def make_tail_atmos(src, dst, geom, Nspect, value=1.0e-9):
        """A copy of the XDR atmosphere src with the boundary radiation after
        the atmosphere data (Q-74 c): the shipped atmospheres end there, with
        ZERO or THERMALIZED boundaries, so the continuation of the XDR stream
        that the boundary reader makes is not exercised by them. 2-D: FIXED
        horizontal boundaries and IRRADIATED top and bottom, the tail Itop,
        Ibottom (Nspect x Nx), Ileft, Iright (Nspect x Nz); 3-D: IRRADIATED
        top and bottom, Itop, Ibottom (Nspect x Nx*Ny). Each array has its own
        value, `value*(1+0.5*i)` for the i-th in file order.
        Returns the number of doubles of the tail."""
        with open(src, "rb") as f:
            data = bytearray(f.read())
        if geom == "2d":
            Nx, Nz, NHydr = struct.unpack(">3i", data[:12])
            Nspace = Nx * Nz
            end = 24 + 8 * (Nx + Nz + 5 * Nspace + NHydr * Nspace)
            data[12:24] = struct.pack(">3i", 0, 0, 0)           # FIXED, IRRADIATED, IRRADIATED
            Ntail = Nspect * (2 * Nx + 2 * Nz)
        else:
            Nx, Ny, Nz, NHydr = struct.unpack(">4i", data[:16])
            Nspace = Nx * Ny * Nz
            end = 24 + 16 + 8 * (Nz + 6 * Nspace + NHydr * Nspace)
            data[16:24] = struct.pack(">2i", 0, 0)              # IRRADIATED, IRRADIATED
            Ntail = Nspect * 2 * Nx * Ny
        if len(data) != end:
            raise OSError("%s: %d bytes, the atmosphere data of its header end at %d" % (src, len(data), end))
        # one value per boundary array, in file order (Itop, Ibottom, Ileft,
        # Iright), so that a swapped assignment changes the results
        if geom == "2d":
            sizes = [Nspect * Nx, Nspect * Nx, Nspect * Nz, Nspect * Nz]
        else:
            sizes = [Nspect * Nx * Ny] * 2
        for i, n in enumerate(sizes):
            data += struct.pack(">%dd" % n, *([value * (1 + 0.5 * i)] * n))
        with open(dst, "wb") as f:
            f.write(data)
        return Ntail

    def run_tail_case(self, geom):
        """An atmosphere with the boundary radiation in its file (2-D: FIXED
        horizontal boundaries, IRRADIATED top and bottom; 3-D: IRRADIATED top
        and bottom), made from the shipped one with the number of wavelengths
        of a generating run; baseline and candidate read it (Q-74 c: the
        program reads the tail from the file that the atmosphere left open),
        and must agree."""
        cid = "%s/boundary_tail" % geom
        if self.memory and geom == "3d":
            self.record("SKIP", cid, "--store memory: 3-D cases are not run (cost)")
            return
        mods = ["N_MAX_ITER=2"]
        G = self.prepare(geom, "tail_gen", "cand", "1", mods)
        rc = self.execute(self.cand_bin, geom)
        why = self.problem()
        spec = os.path.join(G, "spectrum.out")
        # (a TOML run, --via-toml and --store memory, writes result.h5 and no spectrum.out: Q-100)
        if not run.completed(rc) or why or not (os.path.isfile(spec) or os.path.isfile(os.path.join(G, "result.h5"))):
            self.record("FAIL", "%s generating run" % cid, "rc=%d %s" % (rc, why or "no spectrum.out"), [G])
            return
        if os.path.isfile(spec):
            with open(spec, "rb") as f:
                Nspect = struct.unpack(">i", f.read(4))[0]
        else:
            Nspect = result_h5_nspect(os.path.join(G, "result.h5"))
        with open(os.path.join(G, "keyword.input"), errors="replace") as f:
            m = re.search(r"^[ \t]*ATMOS_FILE[ \t]*=[ \t]*(\S+)", f.read(), re.M)
        if m is None:
            self.record("FAIL", "%s generating run" % cid, "no ATMOS_FILE in keyword.input", [G])
            return
        atmos = os.path.join(G, m.group(1))
        tail = os.path.join(self.work, "tail_%s.atmos" % geom)
        self.make_tail_atmos(atmos, tail, geom, Nspect)
        run.fix_mtime(tail)
        dirs = {}
        for label, bin_dir, fatal in (("base", self.base_bin, False), ("cand", self.cand_bin, True)):
            d = dirs[label] = self.prepare(geom, "tail", label, "1", mods + ["ATMOS_FILE=tail.atmos"])
            # the modification time is in the atmosphere ID (atmos.out, brs.out, pops.*.out)
            shutil.copy2(tail, os.path.join(d, "tail.atmos"))       # (the fixed time of tail)
            rc = self.execute(bin_dir, geom)
            why = self.problem()
            if not run.completed(rc) or why:
                if fatal:
                    self.record("FAIL", "%s %s run" % (cid, label), "rc=%d %s" % (rc, why), [d])
                else:
                    self.record("SKIP", cid, "baseline run failed (rc=%d)" % rc)
                return
        ok, text = self.compare(dirs["base"], dirs["cand"], geom, exact=self.exact)
        self.record("PASS" if ok else "FAIL", "%s vs baseline" % cid, text, [dirs["base"], dirs["cand"]])
        self.compare_all(cid, dirs["base"], dirs["cand"])

    def run_lte_nh_case(self):
        """A 1-D atmosphere without the rows of hydrogen populations (Q-74 c):
        the shipped one cut at its "Hydrogen populations" comment, so that
        the build computes the hydrostatic LTE populations from the
        abundances (the shipped file has the rows, which is why the other
        cases do not run that path). Baseline and candidate must agree."""
        cid = "1d/lte_nh"
        mods = ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none"]
        dirs = {}
        for label, bin_dir, fatal in (("base", self.base_bin, False), ("cand", self.cand_bin, True)):
            d = dirs[label] = self.prepare("1d", "lte_nh", label, "1", mods + ["ATMOS_FILE=nonh.atmos"])
            with open(os.path.join(d, "keyword.input"), errors="replace") as f:
                m = re.search(r"^[ \t]*ATMOS_FILE[ \t]*=[ \t]*(\S+)", f.read(), re.M)
            src = os.path.normpath(os.path.join(run.template(self.cand_src, GEOMDIR["1d"]), "..", "..",
                                                "Atmos", "FALC_82.atmos"))
            with open(src, errors="surrogateescape") as f:
                text = f.read()
            cut = text.find("* Hydrogen populations")
            if cut < 0 or m is None:
                self.record("FAIL", cid, "no Hydrogen populations comment in %s" % src, [d])
                return
            with open(os.path.join(d, "nonh.atmos"), "w", errors="surrogateescape") as f:
                f.write(text[:cut])
            run.fix_mtime(os.path.join(d, "nonh.atmos"))
            rc = self.execute(bin_dir, "1d")
            why = self.problem()
            if not run.completed(rc) or why:
                if fatal:
                    self.record("FAIL", "%s %s run" % (cid, label), "rc=%d %s" % (rc, why), [d])
                else:
                    self.record("SKIP", cid, "baseline run failed (rc=%d)" % rc)
                return
        ok, text = self.compare(dirs["base"], dirs["cand"], "1d", exact=self.exact)
        self.record("PASS" if ok else "FAIL", "%s vs baseline" % cid, text, [dirs["base"], dirs["cand"]])
        self.compare_all(cid, dirs["base"], dirs["cand"])

    def run_jgas_rerun_case(self):
        """Hybrid angle-dependent PRD (PRD_ANGLE_DEP = PRD_ANGLE_APPROX) with an active PRD
        line writes Jgas.dat at the end of a run (Q-76 layer 0); a second run in the same
        directory reads it ("Read spectrum.Jgas from file.", B-104: the programs do, a library
        solve does not). Both sides run twice in their directories; compared after the first
        run and after the second (spectra, all files with --exact-all), and the second run's
        log must say that it read Jgas.dat, the first's that the file is missing."""
        cid = "1d/jgas_rerun"
        mods = ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "NRAYS=3", "PRD_ANGLE_DEP=PRD_ANGLE_APPROX"]
        dirs = {}
        for label, bin_dir in (("base", self.base_bin), ("cand", self.cand_bin)):
            dirs[label] = self.prepare("1d", "jgas_rerun", label, "1", mods)
        for rerun in (False, True):
            what = "second run" if rerun else "first run"
            # the TOML twin names the file of the first run for the second (Q-77 c): its configuration
            # does not look for a Jgas.dat that merely is in the directory
            self.toml_extra = '\n[restart]\nstate_file = "state.h5"\njgas = true\n' if rerun else ""
            for label, bin_dir in (("base", self.base_bin), ("cand", self.cand_bin)):
                self.rundir = dirs[label]
                rc = self.execute(bin_dir, "1d")
                why = self.problem()
                if not run.completed(rc) or why:
                    status = "FAIL" if label == "cand" else "SKIP"
                    self.record(status, "%s %s %s" % (cid, label, what), "rc=%d %s" % (rc, why),
                                [dirs[label]])
                    return
                with open(os.path.join(dirs[label], "log.log"), errors="replace") as f:
                    log = f.read()
                if self.is_toml(label):
                    # a TOML run keeps Jgas in the state file (Q-100)
                    import h5py
                    with h5py.File(os.path.join(dirs[label], "state.h5")) as h:
                        has_file = "radiation/Jgas" in h
                else:
                    has_file = os.path.isfile(os.path.join(dirs[label], "Jgas.dat"))
                problems = []
                if ("Read spectrum.Jgas from file" in log) != rerun:
                    problems.append('log %s "Read spectrum.Jgas from file"' % ("lacks" if rerun else "has"))
                if not has_file:
                    problems.append("no Jgas written")
                if problems:
                    self.record("FAIL", "%s %s %s" % (cid, label, what), "; ".join(problems), [dirs[label]])
                    return
            ok, text = self.compare(dirs["base"], dirs["cand"], "1d", exact=self.exact)
            self.record("PASS" if ok else "FAIL", "%s %s vs baseline" % (cid, what), text,
                        [dirs["base"], dirs["cand"]])
            self.compare_all("%s %s" % (cid, what), dirs["base"], dirs["cand"])
        self.toml_extra = ""

    # Q-77 (layer a): restarts. The first run is a normal one (NEW_J); the second starts from
    # what it wrote (STARTING_J = OLD_J: J.dat, J20.out, Imu.dat, radrate.CA.out, and the populations
    # of the active atoms, which the legacy front end forces). The program reads these files, not the core.
    # Each case: (geometry, name, modifications of the first run, extra of the restart, need)
    RESTART_CASES = [
        ("1d", "restart", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none"], [], ""),
        ("1d", "restart_prdangledep", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "NRAYS=3",
                                       "PRD_ANGLE_DEP=PRD_ANGLE_DEP"], [], "imu"),
        ("1d", "restart_j20", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none",
                               "BACKGROUND_POLARIZATION=TRUE"], [], ""),
        ("1d", "restart_hybrid", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "NRAYS=3",
                                  "PRD_ANGLE_DEP=PRD_ANGLE_APPROX"], [], ""),
        ("2d", "restart", [], [], ""),
        ("1d", "restart_mol", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "KURUCZ_DATA=none",
                               "@CO_ACTIVE"], ["@CO_RESTART"], ""),
    ]

    @staticmethod
    def co_active(d, src):
        """CO ACTIVE (LTE start) with a small line list: the active molecule of tests/e2e/active_molecules.py"""
        with open(os.path.join(src, "Molecules", "CO_NLTE.molecule")) as f:
            co = [l for l in f.read().splitlines() if "Molecules/CO/" not in l]
        co.append("  ../../Molecules/CO/vmax=3_Jmax=49_dv=1_26")
        with open(os.path.join(d, "co_small.molecule"), "w") as f:
            f.write("\n".join(co) + "\n")
        path = os.path.join(d, "molecules.input")
        with open(path) as f:
            text = f.read()
        assert text.count("CO.molecule      PASSIVE    LTE_POPULATIONS") == 1, "no CO line in molecules.input"
        with open(path, "w") as f:
            f.write(text.replace("../../Molecules/CO.molecule      PASSIVE    LTE_POPULATIONS",
                                 "co_small.molecule   ACTIVE    LTE_POPULATIONS"))

    @staticmethod
    def co_restart(d, copy=True):
        """The restart starts the active CO from the populations of the first run, which it reads from
        a copy under another name (pops_mol_in.CO.out). A binary from before B-131 writes its result to
        that file (the molecule had one name for both), one from after it to pops_mol.CO.out. A TOML run
        (copy=False) reads them from state.h5, which it may rewrite itself (Q-100)"""
        if copy:
            shutil.copy(os.path.join(d, "pops_mol.CO.out"), os.path.join(d, "pops_mol_in.CO.out"))
        path = os.path.join(d, "molecules.input")
        with open(path) as f:
            text = f.read()
        assert text.count("co_small.molecule   ACTIVE    LTE_POPULATIONS") == 1
        with open(path, "w") as f:
            f.write(text.replace("co_small.molecule   ACTIVE    LTE_POPULATIONS",
                                 "co_small.molecule   ACTIVE    OLD_POPULATIONS  pops_mol_in.CO.out"))

    def expect_refused(self, cid, bin_dir, geom, d):
        """--via-xdr: the converter cannot convert the restart files of PRD_ANGLE_DEP (the Imu.dat, F-17): it
        converts the results only: status 0, the message names F-17, converted_result.h5 and no state file"""
        prog = self.program(bin_dir, geom)
        r = subprocess.run(cli.argv(os.path.abspath(prog), *getattr(prog, "prefix", ()), "--convert",
                                    "--to-state=converted_state.h5"), cwd=d, stdout=subprocess.PIPE,
                           stderr=subprocess.PIPE, universal_newlines=True)
        problems = []
        if r.returncode != 0:
            problems.append("status %d, not 0" % r.returncode)
        if "F-17" not in r.stderr:
            problems.append("the message does not name F-17")
        if os.path.exists(os.path.join(d, "converted_state.h5")):
            problems.append("a state file was written")
        if not os.path.exists(os.path.join(d, "converted_result.h5")):
            problems.append("no converted_result.h5")
        self.record("FAIL" if problems else "PASS", "%s restart --to-state: results only" % cid,
                    "; ".join(problems) or "converted the results only (status 0, names F-17, no state file)", [d])

    def run_restart_case(self, geom, name, mods, extra, need):
        cid = "%s/%s" % (geom, name)
        dirs = {}
        for label in ("base", "cand"):
            dirs[label] = self.prepare(geom, name, label, "1", [m for m in mods if m != "@CO_ACTIVE"])
            if "@CO_ACTIVE" in mods:
                self.co_active(dirs[label], self.cand_src)
        inputs = set(os.listdir(dirs["cand"]))
        for restart in (False, True):
            what = "restart" if restart else "first run"
            for label, bin_dir in (("base", self.base_bin), ("cand", self.cand_bin)):
                d = self.rundir = dirs[label]
                xdr_restart = self.via_xdr and label == "cand" and restart     # converted from the XDR files of the first run
                toml_run = self.is_toml(label) or xdr_restart
                imu_copied = None
                if restart:
                    keywords.edit_file(os.path.join(d, "keyword.input"), [("STARTING_J", "OLD_J")])
                    if self.memory and label == "cand" and os.path.exists(os.path.join(dirs["base"], "Imu.dat")):
                        # the memory store writes no Imu.dat: a restart needs the file of a first run
                        # with the file store (Q-77 b); the baseline's, from before its restart
                        imu_copied = os.path.join(d, "Imu.dat")
                        # (a TOML restart needs the header of its own files, Q-98)
                        scratch.add_imu_header(imu_first, imu_copied,
                                               scratch.read_brs(os.path.join(dirs["base"], "brs.out"))["Nspace"])
                    if "@CO_RESTART" in extra:
                        self.co_restart(d, copy=not self.is_toml(label))     # (--via-xdr: the converter reads the copy)
                    if xdr_restart and need == "imu":
                        self.expect_refused(cid, bin_dir, geom, d)
                        return
                first_pops = None
                if restart and "@CO_RESTART" in extra and not toml_run:
                    with open(os.path.join(d, "pops_mol.CO.out"), "rb") as f:
                        first_pops = f.read()
                self.xdr_phase = xdr_restart
                try:
                    rc = self.execute(bin_dir, geom)
                finally:
                    self.xdr_phase = False
                if xdr_restart and run.completed(rc) and getattr(self, "result_oracle", None):
                    ok, text = self.result_oracle
                    self.record("PASS" if ok else "FAIL", "%s converted_result.h5 vs the XDR results" % cid, text, [d])
                    self.result_oracle = None
                if self.via_xdr and label == "cand" and not restart:
                    self.first_outputs = sorted(set(os.listdir(d)) - inputs)
                if imu_copied:
                    os.remove(imu_copied)
                if restart and "@CO_RESTART" in extra and run.completed(rc) and not toml_run:
                    # A binary from before B-131 wrote the restart's populations to the file it read (the
                    # name in molecules.input) and left pops_mol.CO.out as the first run's: move them there,
                    # and give the input file back its first-run contents. Since B-131 the restart writes
                    # pops_mol.CO.out itself and leaves the input alone: nothing to do. Either way, in =
                    # first run, out = restart
                    with open(os.path.join(d, "pops_mol.CO.out"), "rb") as f:
                        wrote_out = f.read() != first_pops
                    if not wrote_out:
                        shutil.copy(os.path.join(d, "pops_mol_in.CO.out"), os.path.join(d, "pops_mol.CO.out"))
                        with open(os.path.join(d, "pops_mol_in.CO.out"), "wb") as f:
                            f.write(first_pops)
                why = self.problem()
                if not run.completed(rc) or why:
                    self.record("FAIL" if label == "cand" else "SKIP", "%s %s %s" % (cid, label, what),
                                "rc=%d %s" % (rc, why), [d])
                    return
                if label == "base" and not restart and os.path.exists(os.path.join(d, "Imu.dat")):
                    imu_first = d.rstrip("/") + ".Imu.first"
                    shutil.copy(os.path.join(d, "Imu.dat"), imu_first)
            ok, text = self.compare(dirs["base"], dirs["cand"], geom, exact=self.exact)
            self.record("PASS" if ok else "FAIL", "%s %s vs baseline" % (cid, what), text,
                        [dirs["base"], dirs["cand"]])
            # (a TOML restart reads state.h5: it has no pops_mol_in.CO.out, which the baseline's copy made)
            self.compare_all("%s %s" % (cid, what), dirs["base"], dirs["cand"],
                             missing_candidate=("pops_mol_in.CO.out",) if self.via_toml else ())

    def guarded(self, name, case, *args):
        """Run a case; an OSError fails it and keeps the runs it made."""
        self.casedirs = []
        self.toml_extra = ""
        try:
            case(*args)
        except OSError as e:
            self.record("FAIL", name, "error: %s" % e, self.casedirs)

    def selected(self, name):
        if self.via_xdr and name not in ("%s/%s" % (g, n) for g, n, _m, _e, _n in self.RESTART_CASES):
            return False        # --via-xdr: the restart cases only
        return (not self.o["only"] or self.o["only"] in name) and \
               (not self.o["skip"] or self.o["skip"] not in name)

    def cases(self):
        w = self.work
        return [
            ("1d", "nostokes", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none"]),
            ("1d", "fieldfree", ["STOKES_MODE=FIELD_FREE"]),
            ("1d", "fullstokes", ["STOKES_MODE=FULL_STOKES"]),
            ("1d", "crd", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "PRD_N_MAX_ITER=0"]),
            ("1d", "twoactive", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "@H6_ACTIVE"]),
            ("2d", "small", []),
            ("3d", "small", ["N_MAX_ITER=2"]),
            ("2d", "fieldfree", ["STOKES_INPUT=%s/field_2d.B" % w, "STOKES_MODE=FIELD_FREE"]),
            ("3d", "fieldfree", ["STOKES_INPUT=%s/field_3d.B" % w, "STOKES_MODE=FIELD_FREE",
                                 "N_MAX_ITER=2"]),
            ("2d", "lcbezier", ["STOKES_INPUT=%s/field_2d.B" % w, "STOKES_MODE=FIELD_FREE",
                                "S_INTERPOLATION_LONGCHAR=S_BEZIER3"]),
            ("2d", "fullstokes", ["STOKES_INPUT=%s/field_2d.B" % w, "STOKES_MODE=FULL_STOKES"]),
            # Q-76 (layer 0): the stores of the PRD weights and of Imu. Angle-dependent PRD (Imu.dat),
            # cross redistribution (PRD weight files with subordinate lines: Ca II 3-0 and 3-1 ...)
            ("1d", "prdangledep", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "NRAYS=3",
                                   "PRD_ANGLE_DEP=PRD_ANGLE_DEP"]),
            ("1d", "xrd", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "XRD=TRUE", "@CAII_XRD"]),
            # Q-95: SolveLinearEq (LU, partial pivoting) from the hydrostatic equilibrium (HYDROSTATIC,
            # which needs SOLVER = NG and active hydrogen) and from the Ng acceleration of the Ca II populations
            # (NG_ORDER = 2: the first Ng step is at the 4th iteration)
            ("1d", "hydrostatic", ["STOKES_MODE=NO_STOKES", "STOKES_INPUT=none", "@H6_ACTIVE",
                                   "SOLVER=NG", "HYDROSTATIC=TRUE", "NG_ORDER=2", "NG_DELAY=0", "NG_PERIOD=1"]),
        ]

    def main(self):
        o = self.o
        base = absdir(o["baseline"], "--baseline")
        cand = absdir(o["candidate"], "--candidate")
        asan = absdir(o["asan"], "--asan") if o["asan"] else ""
        self.base_bin, self.cand_bin = tree.tree_bin(base), tree.tree_bin(cand)
        self.asan_bin = ""
        if asan:
            self.asan_bin = tree.tree_bin(asan)
            if not tree.tree_sanitized(asan) and os.path.isfile(
                    os.path.join(self.asan_bin, "CMakeCache.txt")):
                fail("--asan %s: %s is not configured with -DRH_SANITIZE" % (asan, self.asan_bin))
        if o["exact_all"] and not os.path.isfile(os.path.join(self.base_bin, "CMakeCache.txt")):
            fail("--exact-all: the baseline %s is not a CMake build (upstream RH, built with its "
                 "makefiles?): its set of files differs from ours. Use a build of modernize or "
                 "chrysalis" % base)
        self.kind = {self.base_bin: tree.program_kind(self.base_bin, o["baseline_program"]),
                     self.cand_bin: tree.program_kind(self.cand_bin, o["candidate_program"])}
        if asan:
            self.kind[self.asan_bin] = tree.program_kind(self.asan_bin, o["candidate_program"])
        if o["reuse_baseline"]:
            self.reuse = absdir(o["reuse_baseline"], "--reuse-baseline")
            if os.path.realpath(self.reuse) == os.path.realpath(o["work"]):
                fail("--reuse-baseline %s is the --work directory: it must be an earlier one" % self.reuse)
            if not os.path.isfile(os.path.join(self.base_bin, "CMakeCache.txt")):
                fail("--reuse-baseline: the baseline %s is not a CMake build (upstream RH, built with its "
                     "makefiles?): the reuse is for CMake builds only" % base)
        self.cand_src = tree.tree_src(cand)
        self.wd = workdir.WorkDir(self.cand_src, o["work"], relink=True, announce=False)
        self.work = self.wd.path
        # Magnetic fields for the 2-D and 3-D Stokes cases. make_field.py is
        # the one of this checkout (as before), not the candidate's tree, which
        # may be an older one.
        try:
            for g, atm in (("2d", "FALC_03x82.atmos"), ("3d", "FALC_04x04x82.atmos")):
                run.make_field(os.path.dirname(HERE), g, os.path.join(self.cand_src, "Atmos", atm),
                               os.path.join(self.work, "field_%s.B" % g))
                run.fix_mtime(os.path.join(self.work, "field_%s.B" % g))
        except (OSError, subprocess.CalledProcessError):
            print("make_field.py failed: the 2d/3d fieldfree cases will fail")

        for t in (self.base_bin, self.cand_bin) + ((self.asan_bin,) if asan else ()):
            miss = tree.missing_programs(t, self.kind[t])
            if miss:
                fail("missing binary: " + miss[0])
        if self.via_toml:
            self.conv_kind = tree.converter_kind(self.cand_bin)
            if self.conv_kind == "none" or self.kind[self.cand_bin] != "rh":
                fail("--via-toml: the candidate %s has no converter (rh-convert, or an rh with --convert)" % self.cand_bin)
        if self.baseline_converted:
            if self.kind[self.base_bin] != "rh" or not tree.reads_toml(self.base_bin):
                fail("--baseline-converted: the baseline %s cannot read TOML (its rh is missing, or has no TOML "
                     "configuration): it keeps running the keyword files (leave the flag out)" % self.base_bin)

        if not run.have_time():
            print("warning: /usr/bin/time missing, memory case skipped")

        print("baseline : %s   (programs: %s)" % (self.base_bin, self.kind[self.base_bin]))
        print("candidate: %s   (programs: %s)%s" % (self.cand_bin, self.kind[self.cand_bin],
                                                   "   (ASan: %s)" % self.asan_bin if asan else ""))
        if self.via_toml:
            print("converter: %s of the candidate%s" % (self.conv_kind, ", for both sides (--baseline-converted)"
                                                       if self.baseline_converted else ""))
        print("mode     : %s, threads: %s" % (
            ("baseline and candidate from converted TOML (--baseline-converted%s), " % (", memory store" if self.memory else "")
             if self.baseline_converted else
             "candidate from converted TOML (--via-toml%s), " % (", memory store" if self.memory else "")
             if self.via_toml else "candidate restarts from converted_state.h5 of its first run's XDR files (--via-xdr), " if self.via_xdr else "") +
            ("byte-identical, all files" + (", by value where rhtest.quantities reads them" if self.by_value else "")
             if self.exact_all else
            "byte-identical" if self.exact else "tolerance " + (self.tol or "per geometry")),
            o["threads"]))
        if self.exact_all:
            print("--exact-all: every file of the 1-thread runs against the baseline's (excluding %s%s);\n"
                  "the thread-count comparisons (N > 1) are as for --exact, spectrum only"
                  % (", ".join(self.EXCLUDE_ALL),
                     "; may be one-sided: " + ", ".join(self.allow_missing) if self.allow_missing else ""))
        if self.reuse:
            print("reuse    : baseline runs from %s where it has them (%s; the caller guarantees that the "
                  "baseline and its inputs are unchanged)" % (self.reuse, "no saved calls there" if not
                  os.path.isdir(os.path.join(self.reuse, baseline.SAVED)) else "saved calls found"))
        print()

        # An OSError of a case (a directory that cannot be made, a program that
        # cannot be started, a file that cannot be read) fails that case; the
        # others run and the summary is printed
        for geom, name, mods in ([] if self.via_xdr else self.cases()):
            if self.selected("%s/%s" % (geom, name)):
                self.guarded("%s/%s" % (geom, name), self.run_case, geom, name, mods)
        for name, geom, mods, ray_input in ([] if self.via_xdr else self.RAY_CASES):
            if self.selected("%s/%s" % (geom, name)):
                self.guarded("%s/%s" % (geom, name), self.run_ray_case, name, geom, mods, ray_input)
        for geom, name, mods, extra, need in self.RESTART_CASES:
            if self.selected("%s/%s" % (geom, name)):
                self.guarded("%s/%s" % (geom, name), self.run_restart_case, geom, name, mods, extra, need)
        if self.selected("1d/jgas_rerun"):
            self.guarded("1d/jgas_rerun", self.run_jgas_rerun_case)
        if self.selected("1d/non_ice"):
            if self.base_is_upstream():
                # Q-127 (user, 2026-12-17): upstream segfaults with NON_ICE and SOLVE_NE = ITERATION, so the case
                # asks for something upstream cannot do and the comparison tests nothing: not run
                print("1d/non_ice: not run against an upstream baseline (upstream cannot run it; Q-127)")
            else:
                self.guarded("1d/non_ice", self.run_non_ice_case)
        if self.selected("1d/lte_nh"):
            self.guarded("1d/lte_nh", self.run_lte_nh_case)
        for geom in ("2d", "3d"):
            if self.selected("%s/boundary_tail" % geom):
                self.guarded("%s/boundary_tail" % geom, self.run_tail_case, geom)
        if self.selected("2d/mem"):
            self.guarded("2d/mem", self.run_mem_case)
        if self.selected("1d/kurucz_blank"):
            self.guarded("1d/kurucz_blank", self.run_kurucz_blank_case)

        print()
        print("baseline: %d reused, %d run" % (self.nreused, self.nran))
        print("passed %d, failed %d, skipped %d" % (self.npass, self.nfail, self.nskip))
        if self.nfail:
            for f in self.failed:
                print("FAILED: " + f)
            sys.exit(1)



def perturb_state_h5(path, out):
    """Write to out a copy of the state file path (state.h5) with every value the program applies
    from /molecules changed as perturb_molecules_out does it for molecules.out: n x 0.5 and nHmin x 2
    (Q-100: a TOML run reads the NON_ICE concentrations from the state file)."""
    import h5py
    shutil.copy(path, out)
    with h5py.File(out, "r+") as f:
        for name, g in f["molecules"].items():
            if name == "nHmin":
                g[...] = 2.0 * g[...]
            else:
                g["n"][...] = 0.5 * g["n"][...]

def main(argv):
    sys.stdout.reconfigure(line_buffering=True)
    Suite(parse_args(argv)).main()


if __name__ == "__main__":
    main(sys.argv[1:])
