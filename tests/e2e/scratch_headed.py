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
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import scratch, tomlcases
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

# --- 3. reuse
REUSE = ('file = "background.dat"\n', 'file = "background.dat"\nreuse = true\n')


def reuse(name, *pairs, mutate=None):
    d = copy_dir(work, name, d1)
    for f in os.listdir(d):
        if f.startswith("spectrum") or f in ("J.dat", "stats.toml"):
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
    ck.check(r.returncode == EXIT_FATAL and needle in out and not os.path.exists(os.path.join(d, "spectrum.out")),
             f"reuse {label}: status 70 and {needle!r}", f"(status {r.returncode})\n{r.tail(8)}")


before = raw(d1)
d, r = reuse("reuse_same")
ck.check(r.returncode in RAN and os.path.exists(os.path.join(d, "spectrum.out")), "reuse of its own file: the run works",
         f"(status {r.returncode})\n{r.tail(10)}")
ck.check(raw(d) == before, "reuse of its own file: background.dat is not rewritten")
ck.check(raw(d, "spectrum.out") == raw(d1, "spectrum.out"), "reuse of its own file: the spectrum is that of the run before")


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

ck.finish("scratch_headed", work)
