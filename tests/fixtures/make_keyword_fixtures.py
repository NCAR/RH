#!/usr/bin/env python3
"""Make the fixtures tests/fixtures/keyword_runs (Q-122): the XDR output files of keyword runs of rh.

usage: make_keyword_fixtures.py --legacy PATH [--src DIR] [--work DIR] [--out DIR]

PATH is an `rh` that still reads keyword files and writes XDR files (a build of the tag keyword-final or earlier,
or the build of the Q-122 branch run WITHOUT RH_REFUSE_KEYWORD in the environment: this script removes it from the
environment of the runs). For each fixture of rhtest.fixtures.FIXTURES the run directory of tomlcases.setup(...,
"legacy") is run (rh --geometry=... -i keyword.input), and the files the fixture holds are copied to
<out>/<name>/; for the ray fixtures (RAYS) the main run's populations are restarted (atoms.input: OLD_POPULATIONS
pops.CA.out) and each ray.input is run with --mode=ray; the ray files go to <out>/<name>_rays/. Only outputs are
kept: the inputs are what tomlcases.setup writes again.

Python 3 standard library only."""
import argparse
import os
import shutil
import subprocess
import sys

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import fixtures, tomlcases
from rhtest.workdir import WorkDir

p = argparse.ArgumentParser()
p.add_argument("--legacy", required=True, help="an rh that reads keyword files")
p.add_argument("--src", default=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
p.add_argument("--work", help="scratch directory (default: a temporary one under $TMPDIR, removed at the end)")
p.add_argument("--out", help="default: <src>/tests/fixtures/keyword_runs")
a = p.parse_args()
legacy = os.path.abspath(a.legacy)
out = os.path.abspath(a.out or os.path.join(a.src, "tests", "fixtures", "keyword_runs"))
work = WorkDir(a.src, a.work)
env = {k: v for k, v in os.environ.items() if k != "RH_REFUSE_KEYWORD"}


def rh(d, geometry, *args):
    r = subprocess.run([legacy, "--geometry=" + geometry, *args, "-i", "keyword.input"], cwd=d, env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, timeout=1800)
    if r.returncode not in (0, 1):
        sys.exit("rh %s failed in %s (status %d):\n%s" % (" ".join(args), d, r.returncode, r.stdout[-1500:]))
    return r


def keep(name, d, names):
    dst = os.path.join(out, name)
    if os.path.isdir(dst):
        shutil.rmtree(dst)
    os.makedirs(dst)
    for f in names:
        shutil.copy2(os.path.join(d, f), dst)
    print("%-16s %s  %d bytes" % (name, " ".join(names), sum(os.path.getsize(os.path.join(dst, f)) for f in names)))


for name, f in fixtures.FIXTURES.items():
    d = tomlcases.setup(work, name, f["case"], "legacy", variant=fixtures.variant(name))
    geometry = tomlcases.geometry(f["case"])
    rh(d, geometry)
    keep(name, d, fixtures.files(name))
    if name in fixtures.RAYS:
        path = os.path.join(d, "atoms.input")
        with open(path) as fh:
            text = fh.read()
        assert text.count("ZERO_RADIATION") == 1
        with open(path, "w") as fh:
            fh.write(text.replace("ZERO_RADIATION", "OLD_POPULATIONS  pops.CA.out"))
        for ray, g in fixtures.RAYS[name]:
            with open(os.path.join(d, "ray.input"), "w") as fh:
                fh.write(ray)
            rh(d, geometry, "--mode=ray")
            if not os.path.exists(os.path.join(d, g)):
                sys.exit("the ray run of %s did not write %s" % (name, g))
        keep(name + "_rays", d, fixtures.files(name + "_rays"))

work.finish(True)
