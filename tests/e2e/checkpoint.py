#!/usr/bin/env python3
"""End-to-end test of the checkpoints of the program: [checkpoint] and rh --restart (Q-113, layer 3 of Q-93).

usage: checkpoint.py --rh PATH [--src DIR] [--work DIR] [-v]

A small 1-D Ca II case (FALC, 5 rays), for each of the three solvers that have checkpoints (Anderson, fixed point,
Newton-Krylov):

 a. a straight run A (no [checkpoint]); a run with [checkpoint] every_iterations = k that is never stopped: its
    result.h5, state.h5 and diagnostics.h5 equal A's bit for bit outside /provenance, the status is A's (0), the log
    says "Checkpoint after N iterations" and no "Stopped on request", the checkpoint file is there and no .tmp;
 b. a run with every_iterations = k, killed with SIGKILL once the checkpoint of iteration 2k is written, then
    rh --restart: status 0, the log numbering goes on from the checkpoint ("Restart from checkpoint", the next
    iteration), and the outputs equal A's bit for bit; /provenance/segments has two segments, the second
    started "exact", and /provenance/run@exact is 1;
 c. (Anderson) the other expectations of a restart: --restart=FILE; n_max_iter is the total (a run that
    stopped at its limit of 10 iterations, restarted with a limit of 30, equals A); a restart with another thread
    count warns, goes on, agrees with A to rounding and says exact = 0 with the two thread counts in the segments; a
    stale checkpoint.h5.tmp is no harm;
 d. refusals, each with status 70, a clear message and no output written: another atmosphere file, another solver
    setting (a configuration key), another solver, a truncated checkpoint, a damaged one (a byte of the state changed),
    a file that is not a checkpoint, and none at all;
 e. refusals at the reading of the configuration (status 70): [checkpoint] with solver.method = "ng" or with
    atmosphere.hydrostatic, with prd.angle_dependence = "full", in ray and gcheck mode, a negative
    every_iterations, a file name with a '/' or one of the names of [output]; --restart with a keyword file, with a
    mode other than run, and with --convert; --show-config prints [checkpoint] only when the file has it.
 g. the compact level (Q-115), for the three solvers: periodic compact checkpoints that are never stopped leave the run
    equal to the straight run, the blob is smaller and @level = "compact"; SIGKILL, then rh --restart: status 0, the log
    says compact restart and one scattering pass, the iterations count from 1, populations and J agree with the
    straight run to 10 x iter_limit, the second segment starts "compact" and exact = 0; level_on_stop = "compact" with
    level = "exact" (a SIGTERM writes a compact checkpoint), the reverse (an exact one, restart bit for bit), and
    level alone; a bad value is refused, --show-config prints the keys.
 f. a stop request in a run with [checkpoint] (Q-114): SIGTERM (soon after an iteration begins, and right at its start),
    SIGINT, the stop file, and a stop file that is there from the start: status 75, checkpoint.h5 with
    @reason = "stop" and no result, state, diagnostics or stats file, and rh --restart converges and equals the
    straight run bit for bit (three solvers for SIGTERM); a stop whose checkpoint cannot be written: warning, outputs,
    status 1; without [checkpoint] a signal stops as before (outputs, status 1).

Needs h5py and numpy (exit status 77, ctest: skipped, without). Exit status 0 = pass."""
import hashlib
import os
import shutil
import signal
import subprocess
import sys
import threading

try:
    import h5py
    import numpy as np
except ImportError:
    print("numpy or h5py is not installed: skipped")
    sys.exit(77)

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest import cli, h5cmp, tomlcases
from rhtest.check import Checker
from rhtest.cli import parse
from rhtest.run import execute
from rhtest.workdir import WorkDir

a = parse(required=("rhf1d",), verbose=True)
work = WorkDir(a.src, a.work)
ck = Checker(a.verbose)
OUT = ("result.h5", "state.h5", "diagnostics.h5")
EXIT_FATAL = 70
RH = a.rhf1d


def rep(old, new):
    def f(text):
        assert text.count(old) == 1, old
        return text.replace(old, new, 1)
    return f


# the three solvers: (extra solver lines, n_max_iter, iter_limit, every_iterations, the iteration of the checkpoint to kill after)
SOLVERS = {"anderson": ("", 30, "1.0e-5", 4, 8),
           "fixed_point": ('method = "fixed_point"\n', 40, "1.0e-2", 6, 12),
           "newton_krylov": ('method = "newton_krylov"\n', 30, "1.0e-3", 2, 4)}


def case(name, solver="anderson", every=None, n_max=None, extra="", edits=()):
    method, nmax, limit, k, _ = SOLVERS[solver]
    nmax = n_max or nmax
    text = [rep("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", "[solver]\n%sn_max_iter = %d\niter_limit = %s" % (method, nmax, limit))]
    if every is not None or extra:
        text.append(lambda t: t + "\n[checkpoint]\n" + ("every_iterations = %d\n" % every if every else "") + extra)
    return tomlcases.setup(work, name, "1d_nofield", "toml", edits=text + list(edits))


def run(d, *args, timeout=600):
    return execute(RH, d, args=list(args) or ["run.toml"], timeout=timeout)


def kill_after(d, marker, *args, timeout=600):
    """Run rh in d and kill it with SIGKILL when the line marker is in the log; (status, log)."""
    p = subprocess.Popen(cli.argv(RH, *(args or ("run.toml",))), cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    timer = threading.Timer(timeout, p.kill)
    timer.start()
    lines = []
    try:
        for line in p.stdout:
            lines.append(line)
            if marker in line:
                p.send_signal(signal.SIGKILL)
                break
        p.stdout.read()
        rc = p.wait()
    finally:
        timer.cancel()
        if p.poll() is None:
            p.kill()
    out = "".join(lines)
    with open(os.path.join(d, "killed.log"), "w") as f:
        f.write(out)
    return rc, out


def same(x, y):
    return {f: h5cmp.diff(os.path.join(x, f), os.path.join(y, f)) for f in OUT}


def all_same(x, y):
    d = same(x, y)
    return not any(d.values()), d


def segments(d, name="state.h5"):
    with h5py.File(os.path.join(d, name), "r") as f:
        text = f["provenance/segments"].attrs["table"].decode()
        exact = int(f["provenance/run"].attrs["exact"])
        n = int(f["provenance/segments"].attrs["count"])
    rows = [line.split("\t") for line in text.strip().split("\n")[1:]]
    return n, rows, exact


def clean_outputs(d):
    for f in OUT:
        if os.path.exists(os.path.join(d, f)):
            os.remove(os.path.join(d, f))


STRAIGHT = {}


# ----- a, b: the three solvers ------------------------------------------------------------------------------------

for solver, (_, nmax, limit, k, kill_at) in SOLVERS.items():
    A = case("A_" + solver, solver)
    STRAIGHT[solver] = A
    ra = run(A)
    ck.check(ra.returncode == 0, f"{solver}: the straight run converges (status 0)", f"(status {ra.returncode})\n{ra.tail()}")
    ck.check(not os.path.exists(os.path.join(A, "checkpoint.h5")), f"{solver}: a run without [checkpoint] writes no checkpoint")
    for fname in ("result.h5", "state.h5"):  # every output has the table: one fresh segment, exact (Q-113, decision of 2026-12-16)
        n, rows, exact = segments(A, fname)
        ck.check(n == 1 and len(rows) == 1 and rows[0][-1] == "fresh" and rows[0][0] == "1" and int(rows[0][1]) > 1 and exact == 1,
                 f"{solver}: a run without [checkpoint]: {fname} has one fresh segment from iteration 1, exact = 1", str((n, rows, exact)))

    # a. periodic, never stopped
    P = case("P_" + solver, solver, every=k)
    rp = run(P)
    ck.check(rp.returncode == ra.returncode, f"{solver}: the run with checkpoints has the status of the straight run", f"({rp.returncode} against {ra.returncode})")
    same_ok, d = all_same(A, P)
    ck.check(same_ok, f"{solver}: every {k} iterations, never stopped: result.h5, state.h5, diagnostics.h5 equal the straight run's bit for bit", str(d))
    ck.check("-- Checkpoint after " in rp.stdout, f"{solver}: the log says Checkpoint after N iterations", rp.stdout[-300:])
    ck.check("Stopped on request" not in rp.stdout and "NOT CONVERGED" not in rp.stdout, f"{solver}: a checkpoint is not a stop (no warning)")
    ck.check(os.path.isfile(os.path.join(P, "checkpoint.h5")) and not os.path.exists(os.path.join(P, "checkpoint.h5.tmp")),
             f"{solver}: checkpoint.h5 is there and no .tmp")
    n, rows, exact = segments(P)
    ck.check(n == 1 and len(rows) == 1 and rows[0][-1] == "fresh" and rows[0][0] == "1" and exact == 1,
             f"{solver}: one segment, fresh, from iteration 1; exact = 1", str((n, rows, exact)))
    with h5py.File(os.path.join(P, "checkpoint.h5"), "r") as f:
        ck.check(f["checkpoint"].attrs["reason"].decode() == "periodic" and int(f["checkpoint"].attrs["iteration"]) % k == 0
                 and f["checkpoint/blob"].dtype == np.uint8 and f["checkpoint/blob"].shape[0] > 1000 and f.attrs["rh_file"].decode() == "checkpoint",
                 f"{solver}: checkpoint.h5 has the blob, @iteration (a multiple of {k}) and @reason = periodic")

    # b. killed after the checkpoint of iteration kill_at, restarted
    K = case("K_" + solver, solver, every=k)
    rc, out = kill_after(K, f"Checkpoint checkpoint.h5: iteration {kill_at},")
    ck.check(rc == -signal.SIGKILL and not os.path.exists(os.path.join(K, "state.h5")), f"{solver}: killed after the checkpoint of iteration {kill_at}, no state.h5", f"(status {rc})")
    ck.check(os.path.isfile(os.path.join(K, "checkpoint.h5")), f"{solver}: the checkpoint is on disk")
    rr = run(K, "--restart", "run.toml")
    ck.check(rr.returncode == 0, f"{solver}: rh --restart converges, status 0", f"(status {rr.returncode})\n{rr.tail()}")
    ck.check(f"Restart from checkpoint checkpoint.h5: iteration {kill_at}" in rr.stdout, f"{solver}: the log has the restart line", rr.stdout[-300:])
    nxt = kill_at + 1
    ck.check((f"-- Iteration {nxt:3d}" in rr.stdout) or solver == "newton_krylov", f"{solver}: the iteration numbering goes on", "")
    ck.check("-- Iteration   1\n" not in rr.stdout, f"{solver}: the restart does not start from iteration 1")
    same_ok, d = all_same(A, K)
    ck.check(same_ok, f"{solver}: killed and restarted: result.h5, state.h5, diagnostics.h5 equal the straight run's bit for bit", str(d))
    n, rows, exact = segments(K)
    ck.check(n == 2 and rows[0][-1] == "fresh" and rows[1][-1] == "exact" and int(rows[1][0]) == kill_at + 1 and exact == 1,
             f"{solver}: two segments, the second exact from iteration {kill_at + 1}; exact = 1", str((n, rows, exact)))

# ----- c: the other expectations of a restart (Anderson) ------------------------------------------------------------

_, nmax, limit, k, kill_at = SOLVERS["anderson"]
A = STRAIGHT["anderson"]
K = os.path.join(work.path, "runs", "K_anderson")

# --restart=FILE and a stale .tmp
F = case("F_file", every=k)
rc, out = kill_after(F, f"Checkpoint checkpoint.h5: iteration {kill_at},")
shutil.copy(os.path.join(F, "checkpoint.h5"), os.path.join(F, "other.h5"))
with open(os.path.join(F, "checkpoint.h5.tmp"), "w") as f:
    f.write("a stale temporary file")
os.remove(os.path.join(F, "checkpoint.h5"))
r = run(F, "--restart=other.h5", "run.toml")
ck.check(r.returncode == 0 and all_same(A, F)[0], "--restart=FILE restarts from FILE (with a stale checkpoint.h5.tmp in the directory), equal to the straight run", f"(status {r.returncode})\n{r.tail(5)}")

# n_max_iter is the total
L = case("L_limit", every=k, n_max=10)
rl = run(L)
ck.check(rl.returncode == 1 and "NOT CONVERGED after 10 iterations" in rl.stdout, "a run with n_max_iter = 10 ends at its limit (status 1)", f"(status {rl.returncode})")
with h5py.File(os.path.join(L, "checkpoint.h5"), "r") as f:
    it = int(f["checkpoint"].attrs["iteration"])
ck.check(it == 8, "its last checkpoint is that of iteration 8", f"({it})")
clean_outputs(L)
with open(os.path.join(L, "run.toml")) as f:
    text = f.read()
with open(os.path.join(L, "run.toml"), "w") as f:
    f.write(text.replace("n_max_iter = 10", "n_max_iter = 30"))
r = run(L, "--restart", "run.toml")
ck.check(r.returncode == 0 and all_same(A, L)[0], "restarted with n_max_iter = 30 (the total): converges at A's iteration, equal to A, status 0", f"(status {r.returncode})\n{r.tail(5)}")

# another thread count: a warning, a restart that is not exact
T = case("T_threads", every=k)
rc, out = kill_after(T, f"Checkpoint checkpoint.h5: iteration {kill_at},")
with open(os.path.join(T, "run.toml")) as f:
    text = f.read()
assert "threads = 1" in text
with open(os.path.join(T, "run.toml"), "w") as f:
    f.write(text.replace("threads = 1", "threads = 2"))
r = run(T, "--restart", "run.toml")
ck.check(r.returncode == 0 and "was saved with 1 threads, this solver has 2" in r.stdout, "another thread count: warns, goes on, status 0", f"(status {r.returncode})\n{r.tail(8)}")
n, rows, exact = segments(T)
ck.check(exact == 0 and n >= 2 and rows[-1][2] == "2" and rows[0][2] == "1", "another thread count: exact = 0, the segments have the thread counts", str((n, rows, exact)))
worst = 0.0
with h5py.File(os.path.join(A, "state.h5"), "r") as fa, h5py.File(os.path.join(T, "state.h5"), "r") as ft:
    for name in [p for p in fa["atoms"]]:
        x, y = fa["atoms/%s/n" % name][()], ft["atoms/%s/n" % name][()]
        worst = max(worst, float(np.max(np.abs(x - y) / np.abs(x).clip(1e-300))))
ck.value("another thread count: the populations agree with the straight run to rounding (relative)", worst, 1e-6)

# ----- d: refusals of a restart ---------------------------------------------------------------------------------

def restart_refused(name, label, mutate, *args, expect=("",)):
    d = case(name, every=k)
    rc, out = kill_after(d, f"Checkpoint checkpoint.h5: iteration {kill_at},")
    clean_outputs(d)
    mutate(d)
    r = run(d, "--restart", *(args or ("run.toml",)))
    ck.check(r.returncode == EXIT_FATAL and all(e in r.stdout for e in expect), f"restart refused: {label} (status 70, message)", f"(status {r.returncode})\n{r.tail(8)}")
    ck.check(not any(os.path.exists(os.path.join(d, f)) for f in OUT), f"restart refused: {label}: nothing written")
    return d


def atmosphere(d):
    with open(os.path.join(a.src, "Atmos", "FALC_82.atmos")) as f:
        text = f.read()
    assert text.count("1.251891E+10") == 1
    with open(os.path.join(d, "atm2.atmos"), "w") as f:
        f.write(text.replace("1.251891E+10", "1.251892E+10"))
    t = open(os.path.join(d, "run.toml")).read()
    assert t.count('file = "../../Atmos/FALC_82.atmos"') == 1
    open(os.path.join(d, "run.toml"), "w").write(t.replace('file = "../../Atmos/FALC_82.atmos"', 'file = "atm2.atmos"'))


def edit_toml(old, new):
    def f(d):
        t = open(os.path.join(d, "run.toml")).read()
        assert t.count(old) == 1, old
        open(os.path.join(d, "run.toml"), "w").write(t.replace(old, new))
    return f


restart_refused("R_atmos", "another atmosphere file", atmosphere, expect=("is not of this run", "atmosphere"))
restart_refused("R_isum", "another solver setting (i_sum)", edit_toml("iter_limit = 1.0e-5", "iter_limit = 1.0e-5\ni_sum = 5"),
                expect=("is not of this run", "solver.i_sum"))
restart_refused("R_solver", "another solver", edit_toml("[solver]\nn_max_iter", '[solver]\nmethod = "fixed_point"\nn_max_iter'), expect=("is not of this run", "solver.method"))
restart_refused("R_limit", "another iter_limit", edit_toml("iter_limit = 1.0e-5", "iter_limit = 1.0e-6"), expect=("is not of this run", "iter_limit"))


def truncate(d):
    p = os.path.join(d, "checkpoint.h5")
    size = os.path.getsize(p)
    with open(p, "r+b") as f:
        f.truncate(size // 2)


def damage(d):
    p = os.path.join(d, "checkpoint.h5")
    with h5py.File(p, "r") as f:
        off = f["checkpoint/blob"].id.get_offset()
        n = f["checkpoint/blob"].shape[0]
    with open(p, "r+b") as f:
        f.seek(off + n // 2)
        b = f.read(1)
        f.seek(off + n // 2)
        f.write(bytes([b[0] ^ 0x10]))


restart_refused("R_trunc", "a truncated checkpoint", truncate, expect=("checkpoint",))
restart_refused("R_damage", "a damaged checkpoint (a byte of the state)", damage, expect=("damaged", "checksum"))
restart_refused("R_foreign", "a file that is not a checkpoint", lambda d: shutil.copy(os.path.join(A, "result.h5"), os.path.join(d, "checkpoint.h5")),
                expect=("not a checkpoint",))


def remove_checkpoint(d):
    os.remove(os.path.join(d, "checkpoint.h5"))


restart_refused("R_none", "no checkpoint", remove_checkpoint, expect=("no checkpoint",))

# ----- c2: [checkpoint] together with restart.* (a run that starts from an earlier state.h5) -----------------------------------

R0 = case("RS_first", n_max=6)
ck.check(run(R0).returncode in (0, 1) and os.path.isfile(os.path.join(R0, "state.h5")), "restart.*: the earlier short run wrote state.h5")


def rcase(name, every=None):
    method, nmax, limit, k, _ = SOLVERS["anderson"]
    edits = [rep("[solver]\nn_max_iter = 3\niter_limit = 1.0e-2", "[solver]\nn_max_iter = %d\niter_limit = %s" % (nmax, limit))]
    if every:
        edits.append(lambda t: t + "\n[checkpoint]\nevery_iterations = %d\n" % every)
    return tomlcases.setup(work, name, "1d_nofield", "toml", variant=tomlcases.restart("toml"), edits=edits, copy_from=R0, copy_names=("state.h5",))


RS = rcase("RS_straight")
rs = run(RS)
ck.check(rs.returncode == 0, "restart.*: the straight run from the earlier state.h5 converges", f"(status {rs.returncode})\n{rs.tail()}")
RP = rcase("RS_periodic", every=k)
rp = run(RP)
ck.check(rp.returncode == 0 and "-- Checkpoint after " in rp.stdout and all_same(RS, RP)[0],
         "restart.* with every_iterations is accepted; never stopped it equals the straight run bit for bit", f"(status {rp.returncode})\n{rp.tail()}")
RK = rcase("RS_killed", every=k)
rc, out = kill_after(RK, "Checkpoint checkpoint.h5: iteration %d," % kill_at)
ck.check(rc == -signal.SIGKILL and os.path.isfile(os.path.join(RK, "checkpoint.h5")), "restart.*: killed after a checkpoint", f"(status {rc})")
os.remove(os.path.join(RK, "state.h5"))  # the restart source: the checkpoint supersedes it, so --restart must not open it
rr = run(RK, "--restart", "run.toml")
ck.check(rr.returncode == 0 and "Restart from checkpoint" in rr.stdout, "restart.*: --restart without the restart file, status 0", f"(status {rr.returncode})\n{rr.tail()}")
ck.check(all_same(RS, RK)[0], "restart.*: the killed and restarted run equals the straight restarted run bit for bit", str(same(RS, RK)))
n, rows, exact = segments(RK)
ck.check(n == 2 and rows[1][-1] == "exact" and exact == 1, "restart.*: two segments, exact = 1", str((n, rows, exact)))

# ----- c3: the restart file as an input, and its identity as /provenance/restart_source (Q-117) ---------------------------------

def sha256(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def source_of(d, name):
    with h5py.File(os.path.join(d, name), "r") as f:
        g = f["provenance/restart_source"].attrs if "provenance/restart_source" in f else {}
        i = f["provenance/input"].attrs
        return {k: (v.decode() if isinstance(v, bytes) else v) for k, v in g.items()}, {k: (v.decode() if isinstance(v, bytes) else v) for k, v in i.items()}


with h5py.File(os.path.join(R0, "state.h5"), "r") as f:  # the source: the earlier short run
    src_cfg = f["provenance"].attrs["config_sha256"]
    src_cfg = src_cfg.decode() if isinstance(src_cfg, bytes) else src_cfg
    src_table = f["provenance/segments"].attrs["table"]
    src_table = src_table.decode() if isinstance(src_table, bytes) else src_table
    src_count = int(f["provenance/segments"].attrs["count"])
    src_exact = int(f["provenance/run"].attrs["exact"])
    src_git = f["provenance/build"].attrs["git_describe"]
    src_git = src_git.decode() if isinstance(src_git, bytes) else src_git
src_hash = sha256(os.path.join(R0, "state.h5"))
for d, label in ((RS, "straight run"), (RP, "run with checkpoints")):
    for fname in ("result.h5", "state.h5", "checkpoint.h5"):
        if not os.path.exists(os.path.join(d, fname)):
            continue
        g, i = source_of(d, fname)
        ck.check(i.get("restart_state") == src_hash and i.get("restart_state_path") == "state.h5", f"restart source: {label}: {fname} has restart_state = the hash of the source file", str(i.get("restart_state")))
        ck.check(g.get("config_sha256") == src_cfg and g.get("segments_table") == src_table and g.get("segments_count") == src_count and g.get("exact") == src_exact and g.get("git_describe") == src_git
                 and g.get("sha256") == src_hash and g.get("identity") == "rh", f"restart source: {label}: {fname} has the config_sha256, git_describe, segments and exact of the source", str(g))
g, i = source_of(RK, "result.h5")  # restarted without the source file: carried from the checkpoint
ck.check(g.get("config_sha256") == src_cfg and g.get("segments_table") == src_table and g.get("sha256") == src_hash and "restart_state" not in i,
         "restart source: restarted from the checkpoint with the source file gone: restart_source carried, no restart_state input", str((g, i)))
g, i = source_of(A, "result.h5")
ck.check("restart_state" not in i and not any(k.startswith("restart_") for k in i) and not g, "restart source: a run without restart.* has neither", str((g, i)))

# a restart file that changed between the segments: refused; one that is gone: success (c2 above)
RM = rcase("RS_modified", every=k)
rc, out = kill_after(RM, "Checkpoint checkpoint.h5: iteration %d," % kill_at)
ck.check(rc == -signal.SIGKILL and os.path.isfile(os.path.join(RM, "checkpoint.h5")), "restart source: killed after a checkpoint", f"(status {rc})")
with open(os.path.join(RM, "state.h5"), "ab") as f:
    f.write(b"\0")
rr = run(RM, "--restart", "run.toml")
ck.check(rr.returncode == EXIT_FATAL and "is not of this run" in rr.stdout and "restart_state" in rr.stdout, "restart source: --restart after the restart file changed is refused (status 70, restart_state)", f"(status {rr.returncode})\n{rr.tail(6)}")

# ----- e: refusals at the reading of the configuration ------------------------------------------------------------------

def config_refused(name, label, edits, expect, args=("run.toml",), solver="anderson", table=True):
    d = case(name, solver, every=k if table else None, edits=edits)
    r = run(d, *args)
    ck.check(r.returncode == EXIT_FATAL and all(e in r.stdout for e in expect), f"[checkpoint]: {label} refused at the reading of the configuration (status 70)", f"(status {r.returncode})\n{r.tail(8)}")
    ck.check(not any(os.path.exists(os.path.join(d, f)) for f in OUT + ("checkpoint.h5",)), f"[checkpoint]: {label}: nothing written")


config_refused("E_ng", "solver.method = ng", [rep("[solver]\n", '[solver]\nmethod = "ng"\n')], ("[checkpoint]", "ng"))
config_refused("E_hse", "atmosphere.hydrostatic", [rep("[atmosphere]\n", "[atmosphere]\nhydrostatic = true\n")], ("[checkpoint]", "hydrostatic"))
config_refused("E_prd", "prd.angle_dependence = full", [rep('angle_dependence = "averaged"', 'angle_dependence = "full"')], ("[checkpoint]", "prd.angle_dependence"))
config_refused("E_ray", "run mode ray", [rep("[run]\n", '[run]\nmode = "ray"\n')], ("[checkpoint]",))
config_refused("E_gcheck", "run mode gcheck", [rep("[run]\n", '[run]\nmode = "gcheck"\n')], ("[checkpoint]",))
config_refused("E_neg", "a negative every_iterations", [lambda t: t.replace("every_iterations = 4", "every_iterations = -1")], ("every_iterations = -1",))
config_refused("E_slash", "a file name with a slash", [lambda t: t + 'file = "sub/ck.h5"\n'], ("checkpoint.file", "/"))
config_refused("E_clash", "the name of state.h5", [lambda t: t + 'file = "state.h5"\n'], ("checkpoint.file", "state.h5"))
config_refused("E_restart_ng", "--restart with solver.method = ng", [rep("[solver]\n", '[solver]\nmethod = "ng"\n')], ("--restart", "ng"), args=("--restart", "run.toml"), table=False)

# --restart, in the other places
d = case("E_cmd", every=k)
r = run(d, "--convert", "--restart", "run.toml")
ck.check(r.returncode == 64, "--restart with --convert is a usage error (status 64)", f"(status {r.returncode})")
r = run(d, "--mode=gcheck", "--restart", "run.toml")
ck.check(r.returncode == EXIT_FATAL and "--restart" in r.stdout, "--restart in gcheck mode refused", f"(status {r.returncode})\n{r.tail(3)}")
leg = tomlcases.setup(work, "E_keyword", "1d_nofield", "legacy")
r = execute(RH, leg, args=["--restart", "keyword.input"])
ck.check(r.returncode == EXIT_FATAL and "--restart reads a TOML configuration" in r.stdout, "--restart with a keyword file refused (no checkpoints there)", f"(status {r.returncode})\n{r.tail(3)}")

# --show-config prints the table only when the file has it
d = case("S_cfg", every=k)
r = run(d, "--show-config", "run.toml")
ck.check("[checkpoint]" in r.stdout and "every_iterations = 4" in r.stdout and "# file = \"checkpoint.h5\"  # default" in r.stdout,
         "--show-config prints [checkpoint] (every_iterations set, file the default)", r.stdout[-300:])
d = tomlcases.setup(work, "S_none", "1d_nofield", "toml")
r = run(d, "--show-config", "run.toml")
ck.check("[checkpoint]" not in r.stdout, "--show-config of a file without the table does not print it")

# ----- f: a stop request with [checkpoint] (Q-114): checkpoint, no outputs, status 75 ----------------------------------

def stop_run(d, how, trigger, delay=0.0, timeout=600):
    """Run rh in d; when the line trigger appears, wait delay s and send the signal how (a signal number) or create the
    file how (a name); returns (status, output)."""
    import time
    p = subprocess.Popen(cli.argv(RH, "run.toml"), cwd=d, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    timer = threading.Timer(timeout, p.kill)
    timer.start()
    lines, sent = [], False
    try:
        for line in p.stdout:
            lines.append(line)
            if not sent and trigger in line:
                sent = True
                time.sleep(delay)
                if isinstance(how, str):
                    open(os.path.join(d, how), "w").close()
                else:
                    p.send_signal(how)
        rc = p.wait()
    finally:
        timer.cancel()
        if p.poll() is None:
            p.kill()
    out = "".join(lines)
    with open(os.path.join(d, "stopped.log"), "w") as f:
        f.write(out)
    return rc, out


def stop_checks(label, d, rc, out):
    ck.check(rc == 75, f"{label}: status 75", f"(status {rc})\n{out[-500:]}")
    ck.check(not any(os.path.exists(os.path.join(d, f)) for f in OUT + ("stats.toml",)), f"{label}: no output file (result, state, diagnostics, stats)")
    ck.check(os.path.isfile(os.path.join(d, "checkpoint.h5")) and not os.path.exists(os.path.join(d, "checkpoint.h5.tmp")), f"{label}: checkpoint.h5 is there")
    with h5py.File(os.path.join(d, "checkpoint.h5"), "r") as f:
        ck.check(f["checkpoint"].attrs["reason"].decode() == "stop", f"{label}: @reason = stop")
    ck.check("Stopped on request" in out and "checkpoint checkpoint.h5 written" in out, f"{label}: the log says so")


for solver, (_, nmax, limit, k, kill_at) in SOLVERS.items():
    A = STRAIGHT[solver]
    trigger = "-- Iteration   3" if solver != "newton_krylov" else "-- Iteration"
    for name, delay in (("mid", 0.05), ("edge", 0.0)):
        d = case(f"S_{solver}_{name}", solver, every=None, extra="", edits=[lambda t: t + "\n[checkpoint]\n"])
        rc, out = stop_run(d, signal.SIGTERM, trigger, delay)
        stop_checks(f"{solver}: SIGTERM {name}", d, rc, out)
        r = run(d, "--restart", "run.toml")
        ck.check(r.returncode == 0 and all_same(A, d)[0], f"{solver}: SIGTERM {name}: rh --restart converges, outputs equal the straight run's bit for bit", f"(status {r.returncode})\n{r.tail(5)}")

# the stop file (the case has run.stop_file = "STOP_RH"), and SIGINT
A = STRAIGHT["anderson"]
d = case("S_file", edits=[lambda t: t + "\n[checkpoint]\n"])
rc, out = stop_run(d, "STOP_RH", "-- Iteration   5", 0.05)
stop_checks("stop file", d, rc, out)
os.remove(os.path.join(d, "STOP_RH"))
r = run(d, "--restart", "run.toml")
ck.check(r.returncode == 0 and all_same(A, d)[0], "stop file: rh --restart equals the straight run", f"(status {r.returncode})")
d = case("S_int", edits=[lambda t: t + "\n[checkpoint]\n"])
rc, out = stop_run(d, signal.SIGINT, "-- Iteration   4", 0.05)
stop_checks("SIGINT", d, rc, out)

# a stop file that is there from the start: a checkpoint of iteration 0, and the restart equals the straight run
d = case("S_zero", edits=[lambda t: t + "\n[checkpoint]\n"])
open(os.path.join(d, "STOP_RH"), "w").close()
r = run(d)
stop_checks("stop file at the start", d, r.returncode, r.stdout)
with h5py.File(os.path.join(d, "checkpoint.h5"), "r") as f:
    ck.check(int(f["checkpoint"].attrs["iteration"]) == 0, "stop file at the start: the checkpoint is of iteration 0")
os.remove(os.path.join(d, "STOP_RH"))
r = run(d, "--restart", "run.toml")
ck.check(r.returncode == 0 and all_same(A, d)[0], "stop file at the start: rh --restart equals the straight run", f"(status {r.returncode})")

# a stop whose checkpoint cannot be written: a warning and today's stopped run (final solution of the last boundary, outputs, status 1)
d = case("S_nowrite", edits=[lambda t: t + "\n[checkpoint]\n"])
os.mkdir(os.path.join(d, "checkpoint.h5.tmp"))
rc, out = stop_run(d, signal.SIGTERM, "-- Iteration   4", 0.05)
ck.check(rc == 1 and "cannot be written" in out and all(os.path.exists(os.path.join(d, f)) for f in OUT) and not os.path.exists(os.path.join(d, "checkpoint.h5")),
         "a stop whose checkpoint cannot be written: warning, outputs written, status 1, no checkpoint", f"(status {rc})\n{out[-600:]}")

# without [checkpoint] a stop is what it was: the outputs are written and the status is 1 (tests/e2e/signals.py has the rest)
d = case("S_plain")
rc, out = stop_run(d, signal.SIGTERM, "-- Iteration   4", 0.05)
ck.check(rc == 1 and all(os.path.exists(os.path.join(d, f)) for f in OUT) and not os.path.exists(os.path.join(d, "checkpoint.h5")) and "Stopped on request (SIGTERM)" in out,
         "without [checkpoint] a signal stops the run as before (outputs, status 1, no checkpoint)", f"(status {rc})")

# ----- g: the compact level (Q-115) -----------------------------------------------------------------------------------

def blob_size(d):
    with h5py.File(os.path.join(d, "checkpoint.h5"), "r") as f:
        return f["checkpoint/blob"].shape[0], f["checkpoint"].attrs["level"].decode(), f["checkpoint"].attrs["reason"].decode()


def close(a, b, tol):
    """Largest relative difference of the populations and J of state.h5 of two runs (the converged solutions)."""
    worst = 0.0
    with h5py.File(os.path.join(a, "state.h5"), "r") as fa, h5py.File(os.path.join(b, "state.h5"), "r") as fb:
        for name in ("atoms/CA/n", "radiation/J"):
            x, y = fa[name][()], fb[name][()]
            worst = max(worst, float(np.max(np.abs(x - y) / np.abs(x))))
    return worst <= tol, worst


for solver, (_, nmax, limit, k, kill_at) in SOLVERS.items():
    A = STRAIGHT[solver]
    tol = 10 * float(limit)
    # a periodic compact checkpoint never stopped: the run is the straight run (the checkpoint does not touch the solver)
    P = case("CP_" + solver, solver, every=k, extra='level = "compact"\n')
    rp = run(P)
    same_ok, d = all_same(A, P)
    ck.check(rp.returncode == 0 and same_ok, f"{solver}: compact periodic checkpoints, never stopped: the run equals the straight run bit for bit", f"(status {rp.returncode}) {d}")
    size, lvl, why = blob_size(P)
    E = case("CE_" + solver, solver, every=k)
    run(E)
    esize = blob_size(E)[0]
    ck.check(lvl == "compact" and why == "periodic" and size < esize, f"{solver}: the checkpoint is @level compact ({size} bytes, the exact one {esize})")
    ck.check("(compact level)" in rp.stdout, f"{solver}: the log names the level")

    # killed after the checkpoint of iteration kill_at, restarted: a fresh solve to the same solution
    K = case("CK_" + solver, solver, every=k, extra='level = "compact"\n')
    rc, out = kill_after(K, f"Checkpoint checkpoint.h5: iteration {kill_at},")
    ck.check(rc == -signal.SIGKILL and os.path.isfile(os.path.join(K, "checkpoint.h5")), f"{solver}: compact: killed after the checkpoint of iteration {kill_at}", f"(status {rc})")
    rr = run(K, "--restart", "run.toml")
    ck.check(rr.returncode == 0, f"{solver}: compact: rh --restart converges, status 0", f"(status {rr.returncode})\n{rr.tail()}")
    ck.check("Restart from the compact checkpoint" in rr.stdout and "one scattering pass" in rr.stdout and "-- Iteration   1\n" in rr.stdout,
             f"{solver}: compact: the log says compact restart, one scattering pass, and the iterations count from 1")
    ok, worst = close(A, K, tol)
    ck.check(ok, f"{solver}: compact: the populations and J agree with the straight run to {worst:.1e} (tolerance 10 x iter_limit = {tol:.0e})")
    n, rows, exact = segments(K)
    ck.check(n == 2 and rows[1][-1] == "compact" and int(rows[1][0]) == 1 and exact == 0, f"{solver}: compact: two segments, the second compact; exact = 0", str((n, rows, exact)))

# level_on_stop = "compact" with level = "exact": a SIGTERM writes a compact checkpoint, the periodic ones are exact
A = STRAIGHT["anderson"]
tol = 10 * float(SOLVERS["anderson"][2])
d = case("CS_stop", every=4, extra='level_on_stop = "compact"\n')
rc, out = stop_run(d, signal.SIGTERM, "-- Iteration   6", 0.05)
stop_checks("level_on_stop = compact", d, rc, out)
size, lvl, why = blob_size(d)
ck.check(lvl == "compact" and why == "stop", "level_on_stop = compact: the stop checkpoint is @level compact, @reason stop")
r = run(d, "--restart", "run.toml")
ok, worst = close(A, d, tol)
n, rows, exact = segments(d)
ck.check(r.returncode == 0 and ok and exact == 0 and rows[-1][-1] == "compact", f"level_on_stop = compact: rh --restart converges to the straight run's solution ({worst:.1e}); exact = 0", f"(status {r.returncode})")
# the other way round: level = "compact" (periodic) and level_on_stop = "exact": the stop checkpoint is exact, the restart is bit for bit
d = case("CS_exact", every=4, extra='level = "compact"\nlevel_on_stop = "exact"\n')
rc, out = stop_run(d, signal.SIGTERM, "-- Iteration   6", 0.05)
stop_checks("level_on_stop = exact", d, rc, out)
size, lvl, why = blob_size(d)
ck.check(lvl == "exact" and why == "stop", "level = compact, level_on_stop = exact: the stop checkpoint is exact")
r = run(d, "--restart", "run.toml")
ck.check(r.returncode == 0 and all_same(A, d)[0] and segments(d)[2] == 1, "...and its restart equals the straight run bit for bit (exact = 1)", f"(status {r.returncode})")
# only level: the stop checkpoint has the level of the others
d = case("CS_level", every=4, extra='level = "compact"\n')
rc, out = stop_run(d, signal.SIGTERM, "-- Iteration   6", 0.05)
stop_checks("level = compact", d, rc, out)
ck.check(blob_size(d)[1] == "compact", "level = compact alone: the stop checkpoint is compact too (level_on_stop defaults to level)")

# the keys: values, --show-config
for key in ("level", "level_on_stop"):
    d = case("CF_" + key, extra='%s = "tiny"\n' % key)
    r = run(d)
    ck.check(r.returncode == EXIT_FATAL and f"checkpoint.{key}" in r.stdout and "exact" in r.stdout and "compact" in r.stdout, f"[checkpoint] {key} = \"tiny\" is refused (status 70) naming the values", f"(status {r.returncode})")
d = case("CF_show", every=4, extra='level = "compact"\n')
r = run(d, "--show-config", "run.toml")
ck.check('level = "compact"' in r.stdout and '# level_on_stop = "compact"  # default' in r.stdout, "--show-config prints level (set) and level_on_stop (default: the level)", r.stdout[-400:])

ck.finish("checkpoint", work)
