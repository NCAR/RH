#!/usr/bin/env python3
"""End-to-end test of the stop requests of the program: signals and the stop
file (Q-79 b).

usage: signals.py --rh PATH [--src DIR] [--work DIR] [-v]

 ("legacy" below: the TOML converted from a keyword file with rh-convert.)
 - a run that does not converge (N_MAX_ITER = 100000, ITER_LIMIT = 1e-30) that
   receives SIGTERM (or SIGINT, or SIGUSR1) once its first iteration has
   begun stops at the end of an iteration: status 1 (not converged), every
   output written, and the log says "Stopped on request (SIGTERM)";
 - a second SIGTERM, right after the first, kills it (wait status -15): the
   handler is for one signal;
 - the stop file: a keyword file converted by rh-convert polls STOP_RH
   (the converter writes run.stop_file); a hand-written TOML run polls none unless run.stop_file names one: a STOP_RH that is there is ignored
   without it, stops the run with it ("Stopped on request (STOP_RH)"), and
   another name stops it with that name.

Python 3 standard library only. Exit status 0 = pass.
"""
import os
import signal
import subprocess
import sys
import threading
import time

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import tomlcases
from rhtest import cli
from rhtest.check import Checker
from rhtest import run
from rhtest.cli import parse
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)

# "legacy": the TOML that rh-convert makes of a keyword file; a TOML run writes no XDR file (Q-100)
OUTPUTS = {"legacy": {"result.h5", "state.h5", "diagnostics.h5"},
           "toml": {"result.h5", "state.h5", "diagnostics.h5"}}


def rep(old, new):
    def f(text):
        assert text.count(old) == 1, old
        return text.replace(old, new, 1)
    return f


def forever_legacy(t):
    assert "\nN_MAX_ITER = 3\n" in t and "\nITER_LIMIT = 1.0E-2\n" in t
    return t.replace("\nN_MAX_ITER = 3\n", "\nN_MAX_ITER = 100000\n").replace("\nITER_LIMIT = 1.0E-2\n", "\nITER_LIMIT = 1.0E-30\n")


FOREVER_TOML = [rep("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", "[solver]\nn_max_iter = 100000\niter_limit = 1.0e-30")]


def signalled(name, front, signals, trigger="-- Iteration   1", timeout=300, edits=()):
    """Run until the line trigger appears, send the first signal, and each
    further one only after the handler has said that it handled the one before
    ("rh: SIGTERM received: ..." on stderr; two signals sent back to back
    coalesce), within the timeout. Returns (wait status, output, directory,
    trigger seen)."""
    if front == "legacy":
        d = tomlcases.setup(work, name, "1d_nofield", "legacy", variant=dict(legacy=forever_legacy))
        run.convert_keywords(a.rhf1d, d)
        args = ["-i", "run.toml"]
    else:
        d = tomlcases.setup(work, name, "1d_nofield", "toml", edits=list(FOREVER_TOML) + list(edits))
        args = ["-i", "run.toml"]
    p = subprocess.Popen(cli.argv(a.rhf1d, *args), cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    timer = threading.Timer(timeout, p.kill)
    timer.start()
    lines, sent, pending = [], False, list(signals)
    try:
        for line in p.stdout:
            lines.append(line)
            if not sent and line.strip() == trigger:
                sent = True
                p.send_signal(pending.pop(0))
            elif sent and pending and line.startswith("rh: SIG") and " received: " in line:
                p.send_signal(pending.pop(0))
        rc = p.wait()
    finally:
        timer.cancel()
        if p.poll() is None:
            p.kill()
    return rc, "".join(lines), d, sent


for front in ("legacy", "toml"):
    for sig in (signal.SIGTERM, signal.SIGINT, signal.SIGUSR1):
        rc, out, d, sent = signalled(f"{front}_{sig.name}", front, [sig])
        ck.check(sent and rc == 1 and f"Stopped on request ({sig.name}) after" in out,
                 f"{front}: {sig.name} stops the run at the end of an iteration (status 1, \"Stopped on request ({sig.name})\")",
                 f"(status {rc}, trigger seen {sent})\n{out[-600:]}")
        ck.check(f"rh: {sig.name} received: stopping at the next iteration boundary (send again to stop now)" in out,
                 f"{front}: {sig.name}: the handler says so on stderr at once")
        ck.check(f"Stopping iterations because {sig.name} was received" in out,
                 f"{front}: {sig.name}: the warning names the signal")
        missing = OUTPUTS[front] - set(os.listdir(d))
        ck.check(not missing, f"{front}: {sig.name}: the outputs are written", "missing: " + ", ".join(sorted(missing)))
        ck.check("-- Work" in out and "    Time: wall" in out, f"{front}: {sig.name}: the summary is printed")

rc, out, d, sent = signalled("second_sigterm", "legacy", [signal.SIGTERM, signal.SIGTERM])
ck.check(sent and rc == -signal.SIGTERM and "rh: SIGTERM received: stopping at the next iteration boundary" in out,
         "a second SIGTERM kills the run (wait status -15), after the message of the first",
         f"(status {rc})\n{out[-300:]}")
rc, out, d, sent = signalled("second_sigint", "toml", [signal.SIGINT, signal.SIGINT])
ck.check(sent and rc == -signal.SIGINT, "a second SIGINT kills the run (wait status -2)", f"(status {rc})\n{out[-300:]}")
rc, out, d, sent = signalled("sigint_sigterm", "legacy", [signal.SIGINT, signal.SIGTERM])
ck.check(sent and rc == -signal.SIGTERM, "SIGINT, then SIGTERM: the second signal of another kind kills it (wait status -15)",
         f"(status {rc})\n{out[-300:]}")
rc, out, d, sent = signalled("sigusr1_sigint", "toml", [signal.SIGUSR1, signal.SIGINT])
ck.check(sent and rc == -signal.SIGINT, "SIGUSR1, then SIGINT: kills (wait status -2)", f"(status {rc})\n{out[-300:]}")


# --- the stop file
def short(name, front, edits=(), stop_file_present="STOP_RH"):
    if front == "legacy":
        d = tomlcases.setup(work, name, "1d_nofield", "legacy")
        args = []
    else:
        d = tomlcases.setup(work, name, "1d_nofield", "toml", edits=list(edits))
        args = ["-i", "run.toml"]
    if stop_file_present:
        open(os.path.join(d, stop_file_present), "w").close()
    r = run.execute(a.rhf1d, d, args)
    return r


r = short("file_legacy", "legacy")
ck.check(r.returncode == 1 and "Stopped on request (STOP_RH) after 0 iterations" in r.stdout,
         "converted keyword file run: STOP_RH present stops the run", f"(status {r.returncode})\n{r.stdout[-400:]}")
r = short("file_toml_none", "toml", [rep('threads = 1\nstop_file = "STOP_RH"', "threads = 1")])
ck.check(r.ran and "Stopped on request" not in r.stdout and "STOP_RH" not in r.stdout,
         "TOML run without run.stop_file: a STOP_RH that is there is ignored", f"(status {r.returncode})\n{r.stdout[-400:]}")
r = short("file_toml_named", "toml")
ck.check(r.returncode == 1 and "Stopped on request (STOP_RH) after 0 iterations" in r.stdout,
         'TOML run with stop_file = "STOP_RH": it stops', f"(status {r.returncode})\n{r.stdout[-400:]}")
r = short("file_toml_other", "toml", [rep('stop_file = "STOP_RH"', 'stop_file = "halt.now"')], stop_file_present="halt.now")
ck.check(r.returncode == 1 and "Stopped on request (halt.now) after 0 iterations" in r.stdout,
         'TOML run with stop_file = "halt.now": it stops, and says so', f"(status {r.returncode})\n{r.stdout[-400:]}")
r = short("file_toml_other_absent", "toml", [rep('stop_file = "STOP_RH"', 'stop_file = "halt.now"')], stop_file_present="STOP_RH")
ck.check(r.ran and "Stopped on request" not in r.stdout, "TOML run with stop_file = \"halt.now\": STOP_RH is not it, no stop")

ck.finish("signals", work)
