#!/usr/bin/env python3
"""End-to-end test of the headed scratch files of TOML runs (Q-98).

usage: scratch_headed.py --rh PATH [--src DIR] [--work DIR] [-v]

The 1-D polarized case (Ca II, Kurucz-free, field-free Stokes with a field file: the wavelengths
with lines have more records, so the blocks have different lengths), TOML front end, the
background in a file store:

 1. background.dat of 1 and of 4 threads are byte for byte the same file (the offsets come
    from the flags, not from the order in which the workers finish), with a header that the
    reader of rhtest/scratch.py parses (record count = the records of the blocks);
 2. its records are those of the keyword twin's background.dat at 1 thread (the logical
    content: the keyword file has no header and no padding);
 3. reuse (storage.background.reuse): the run of the file made by itself works and gives the
    spectrum of the run that wrote it; the refusals name the cause: another atmosphere, an
    option that changes the background, a header with a record count of 0 (the run that wrote
    it did not finish), a file without header (a keyword run's);
 4. storage.dir: the scratch files go there, the output files stay in output.dir.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import struct
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import h5cmp, scratch, tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import EXIT_FATAL, RAN, copy_dir, execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)


def edit(*pairs):
    def apply(text):
        for old, new in pairs:
            assert text.count(old) == 1, old
            text = text.replace(old, new, 1)
        return text
    return dict(toml=apply)


def squash(text):
    return " ".join(text.split())


def run_case(name, *pairs):
    d = tomlcases.setup(work, name, "1d", "toml", variant=edit(*pairs) if pairs else None)
    r = execute(a.rhf1d, d, args=("-i", "run.toml"), timeout=600)
    ck.check(r.returncode in RAN, f"{name}: completes", f"(status {r.returncode})\n{r.tail(15)}")
    return d, r


def raw(d, f="background.dat"):
    with open(os.path.join(d, f), "rb") as x:
        return x.read()


def run_case2(name, case, threads):
    d = tomlcases.setup(work, name, case, "toml", variant=edit(("threads = 1", "threads = %d" % threads)))
    r = execute(a.rhf1d, d, args=("-i", "run.toml"), timeout=600)
    ck.check(r.returncode in RAN, f"{name}: completes", f"(status {r.returncode})\n{r.tail(15)}")
    return d


# --- 1. one thread and four: the same bytes
d1, r1 = run_case("t1")
d4, _ = run_case("t4", ("threads = 1", "threads = 4"))
h = scratch.read_header(os.path.join(d1, "background.dat"))
ck.check(h is not None and h["kind"] == "background", "background.dat has a header of a background file")
if h is not None:
    nrec = sum(n for _, n in scratch.blocks(h))
    ck.check(h["reccount"] == nrec > 0, "the record count of the header is the records of the blocks",
             f"({h['reccount']} vs {nrec})")
    ck.check(h["headersize"] % 4096 == 0, "the header is a whole number of pages")
    ck.check(h["Stokes"] and h["Nspect"] > 100, f"the case is polarized with {h['Nspect']} wavelengths")
ck.check(raw(d1) == raw(d4), "background.dat of 1 thread and of 4 threads are byte for byte the same")
for f in ("PRD_CA_3-0.dat", "PRD_CA_4-0.dat"):
    ck.check(raw(d1, f) == raw(d4, f), f"{f} of 1 thread and of 4 threads are byte for byte the same")
    ck.check(scratch.read_header(os.path.join(d1, f)) is not None, f"{f} has a header")

# --- 2. the records of the keyword twin
k = tomlcases.setup(work, "kw", "1d", "legacy")
rk = execute(a.rhf1d, k, args=("keyword.input",), timeout=600)
ck.check(rk.returncode in RAN, "the keyword twin completes", f"(status {rk.returncode})\n{rk.tail(15)}")
for f in ("background.dat", "PRD_CA_3-0.dat", "PRD_CA_4-0.dat"):
    ok, why = scratch.same_content(os.path.join(d1, f), os.path.join(k, f))
    ck.check(ok, f"{f}: the records are those of the keyword run", why)

# the same, by the keyword run's own index (brs.out) at 4 threads: its blocks are in the order the workers finished
k4 = tomlcases.setup(work, "kw4", "1d", "legacy")
with open(os.path.join(k4, "keyword.input")) as f:
    text = f.read()
assert text.count("N_THREADS = 1") == 1
with open(os.path.join(k4, "keyword.input"), "w") as f:
    f.write(text.replace("N_THREADS = 1", "N_THREADS = 4"))
rk4 = execute(a.rhf1d, k4, args=("keyword.input",), timeout=600)
ck.check(rk4.returncode in RAN, "the keyword twin at 4 threads completes", f"(status {rk4.returncode})\n{rk4.tail(15)}")
ok, why = scratch.same_by_index(os.path.join(d1, "background.dat"), os.path.join(k4, "background.dat"))
ck.check(ok, "background.dat: every record by the offsets of scratch.py is the record the keyword run's index (4 threads) "
         "gives for it", why)
ok, why = scratch.identical(os.path.join(d4, "background.dat"), os.path.join(k4, "background.dat"))
ck.check(ok, "the harness comparison (scratch.identical) pairs a headed file with the keyword twin by its index", why)

# --- 3. reuse
REUSE = ('file = "background.dat"\n', 'file = "background.dat"\nreuse = true\n')


def reuse(name, *pairs, mutate=None, src=None):
    d = copy_dir(work, name, src or d1)
    for f in os.listdir(d):
        if f in ("result.h5", "state.h5", "diagnostics.h5", "stats.toml"):
            os.remove(os.path.join(d, f))
    text = open(os.path.join(d, "run.toml")).read()
    for old, new in (REUSE,) + pairs:
        assert text.count(old) == 1, old
        text = text.replace(old, new, 1)
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text)
    if mutate:
        mutate(d)
    return d, execute(a.rhf1d, d, args=("-i", "run.toml"), timeout=600)


def refused(label, d, r, needle):
    out = squash(r.stdout)
    ck.check(r.returncode == EXIT_FATAL and needle in out and not os.path.exists(os.path.join(d, "result.h5")),
             f"reuse {label}: status 70 and {needle!r}", f"(status {r.returncode})\n{r.tail(8)}")


before = raw(d1)
d, r = reuse("reuse_same")
ck.check(r.returncode in RAN and os.path.exists(os.path.join(d, "result.h5")), "reuse of its own file: the run works",
         f"(status {r.returncode})\n{r.tail(10)}")
ck.check(raw(d) == before, "reuse of its own file: background.dat is not rewritten")
ck.check(h5cmp.same(os.path.join(d, "result.h5"), os.path.join(d1, "result.h5")), "reuse of its own file: the spectrum is that of the run before")


src_atmos = os.path.join(work.src, "Atmos", "FALC_82.atmos")
with open(src_atmos) as f:
    atm = f.read()
assert atm.count("9.560000E+04") == 1


def changed_atmosphere(d):
    with open(os.path.join(d, "other.atmos"), "w") as f:
        f.write(atm.replace("9.560000E+04", "9.570000E+04"))


d, r = reuse("reuse_atmos", ('"../../Atmos/FALC_82.atmos"', '"other.atmos"'), mutate=changed_atmosphere)
refused("changed atmosphere", d, r, "differs in the atmosphere")
d, r = reuse("reuse_option", ("[data]", "[background]\nallow_passive_bb = false\n\n[data]"))
refused("changed option", d, r, "options that change the background")


# the terms of the key: an atom that is passive now was active in the run before; another set of rays with the same Nrays
d, r = reuse("reuse_passive", ('{ file = "../../Atoms/CaII.atom", active = true, initial = "zero_radiation" }',
                               '{ file = "../../Atoms/CaII.atom" }'))
refused("an atom active before, passive now", d, r, "atom, molecule, abundance, Kurucz or table files")
d3g, _ = run_case("rays_gl3", ("n_rays = 5", "n_rays = 3"))
h3 = scratch.read_header(os.path.join(d3g, "background.dat"))
ck.check(h3 is not None and h3["Nrays"] == 3 and h3["Stokes"], "the run with 3 Gauss-Legendre rays is polarized with Nrays 3")
d, r = reuse("reuse_rays", ("[angles]\nn_rays = 3", '[angles]\nset = "gauss_lobatto"\nn_rays = 3'), src=d3g)
refused("another set of rays with the same Nrays (polarized)", d, r, "differs in the atmosphere")


def count_zero(d):
    with open(os.path.join(d, "background.dat"), "r+b") as f:
        f.seek(48)
        f.write(bytes(8))


d, r = reuse("reuse_count0", mutate=count_zero)
refused("record count 0", d, r, "has a record count of 0 in its header")


def headerless(d):
    # the records of the file as a keyword run holds them
    data = scratch.logical_bytes(os.path.join(d, "background.dat"))
    with open(os.path.join(d, "background.dat"), "wb") as f:
        f.write(data)


d, r = reuse("reuse_headerless", mutate=headerless)
refused("headerless file", d, r, "has no header")

# --- 4. storage.dir
sd = tomlcases.setup(work, "storage_dir", "1d", "toml",
                     variant=edit(("[storage.background]\n", '[storage]\ndir = "scr"\n\n[storage.background]\n')))
os.mkdir(os.path.join(sd, "scr"))
r = execute(a.rhf1d, sd, args=("-i", "run.toml"), timeout=600)
ck.check(r.returncode in RAN, "storage.dir: completes", f"(status {r.returncode})\n{r.tail(15)}")
inside = set(os.listdir(os.path.join(sd, "scr")))
ck.check({"background.dat", "PRD_CA_3-0.dat"} <= inside and not ({"background.dat", "PRD_CA_3-0.dat"} & set(os.listdir(sd))),
         "storage.dir: the scratch files are in it and not in the working directory", f"({sorted(inside)})")
ck.check(raw(sd, "scr/background.dat") == raw(d1), "storage.dir: the same background.dat")
nd = tomlcases.setup(work, "storage_nodir", "1d", "toml",
                     variant=edit(("[storage.background]\n", '[storage]\ndir = "nodir"\n\n[storage.background]\n')))
r = execute(a.rhf1d, nd, args=("-i", "run.toml"), timeout=120)
ck.check(r.returncode == EXIT_FATAL and 'storage.dir "nodir" does not exist' in squash(r.stdout) and
         not os.path.exists(os.path.join(nd, "background.dat")), "storage.dir that does not exist stops the run before anything is computed",
         f"(status {r.returncode})\n{r.tail(8)}")

# an absolute name of a scratch file is used as it is, whatever storage.dir says
ab = tomlcases.setup(work, "storage_abs", "1d", "toml", variant=edit(
    ("[storage.background]\nstore = \"file\"\nfile = \"background.dat\"\n", "[storage]\ndir = \"scr\"\n\n[storage.background]\nstore = \"file\"\nfile = \"ABS/background.dat\"\n")))
os.mkdir(os.path.join(ab, "scr"))
os.mkdir(os.path.join(ab, "elsewhere"))
with open(os.path.join(ab, "run.toml")) as f:
    text = f.read()
with open(os.path.join(ab, "run.toml"), "w") as f:
    f.write(text.replace("ABS", os.path.join(ab, "elsewhere")))
r = execute(a.rhf1d, ab, args=("-i", "run.toml"), timeout=600)
ck.check(r.returncode in RAN and os.path.exists(os.path.join(ab, "elsewhere", "background.dat")) and
         not os.path.exists(os.path.join(ab, "scr", "background.dat")) and
         os.path.exists(os.path.join(ab, "scr", "PRD_CA_3-0.dat")),
         "an absolute storage.background.file is used as given, the PRD files are in storage.dir",
         f"(status {r.returncode})\n{r.tail(8)}")

# --- 5. the Imu: a new file is made whatever lies at the path (nothing is reused there)
# --- 5. the same bytes at any number of threads on a static unpolarized atmosphere, and with molecular lines
nf = [run_case2("nf1", "1d_nofield", 1), run_case2("nf4", "1d_nofield", 4)]
for f in ("background.dat", "PRD_CA_3-0.dat"):
    ck.check(raw(nf[0], f) == raw(nf[1], f), f"static, unpolarized: {f} of 1 thread and of 4 threads are the same")
LINES = ("  302.5739 -7.645  3.5   266.800  4.5 -33306.951 106X00E2   A04E2   12 B P 0.5 B D 0.5\n"
         "  302.5808 -7.645  3.5   267.550  4.5 -33306.951 106X00F2   A04F2   12 B P 0.5 B D 0.5\n")


def molecular(name, threads):
    d = tomlcases.setup(work, name, "1d_nofield", "toml", variant=edit(
        ("[wavelengths]\n", '[wavelengths]\ntable_file = "wave.tab"\n'), ("threads = 1", "threads = %d" % threads)))
    with open(os.path.join(d, "run.toml")) as f:
        text = f.read()
    assert text.count("../../Molecules/CH.molecule") == 1      # (the species are added after the variant is applied)
    with open(os.path.join(d, "run.toml"), "w") as f:
        f.write(text.replace("../../Molecules/CH.molecule", "CH_zee.molecule"))
    with open(os.path.join(work.src, "Molecules", "CH.molecule")) as f:
        text = f.read()
    old = "## ../../Molecules/CH/CH_X-A_12.asc"
    assert text.count(old) == 1
    with open(os.path.join(d, "CH_zee.molecule"), "w") as f:
        f.write(text.replace(old, "  CH_zee.asc"))
    with open(os.path.join(d, "CH_zee.asc"), "w") as f:
        f.write(" 2 MOLECULAR_ELECTRONIC   KURUCZ_NEW\n  21    3.25\n" + LINES)
    with open(os.path.join(d, "wave.tab"), "wb") as f:
        f.write(struct.pack(">i7d", 7, *[302.64 + 0.01 * i for i in range(7)]))
    r = execute(a.rhf1d, d, args=("-i", "run.toml"), timeout=600)
    ck.check(r.returncode in RAN, f"{name}: molecular lines, completes", f"(status {r.returncode})\n{r.tail(15)}")
    return d


m1, m4 = molecular("mol1", 1), molecular("mol4", 4)
hm = scratch.read_header(os.path.join(m1, "background.dat"))
ck.check(hm is not None and any(hm["hasline"]), "the molecular line is in a wavelength of the table (hasline set)")
ck.check(raw(m1) == raw(m4), "molecular lines: background.dat of 1 thread and of 4 threads are the same")

ck.finish("scratch_headed", work)
