#!/usr/bin/env python3
"""Ctrl-C and the stop request during Solver.solve (Q-90).

usage: test_interrupt.py [--src DIR]    (child: --child)

 1. A child process solves a column that never converges (iter_limit 1e-300) and prints "solving"; the parent sends
    SIGINT 1 s later. The child must raise KeyboardInterrupt from solve within 2 s, with `.info.outcome` STOPPED and
    the populations of the last iteration in `.results`; init("cold") and a solve with the options' limits work after
    it. The child installs the default SIGINT handler (a background parent leaves SIGINT ignored).
 2. In this process: Env.request_stop(now=True) from a timer ends the solve: with rh.Stopped and `.info` filled when it
    lands in a sweep, or with a normal return and outcome STOPPED when the solver sees it between two iterations (as
    RH_STOP_NOW in C; B-144); after clear_stop() and init a solve works.
 3. A SIGINT during a solve (here at 20 ms, with the stop that the first press asks for) is a KeyboardInterrupt with
    `.info`, whatever the solve was doing.
 4. A SIGINT inside Thread.start() of the solve's worker thread, raised there on purpose, before and after the thread
    is launched: a KeyboardInterrupt with `.info` (outcome STOPPED), and no rh-solve thread left running (B-146).
 5. Thread.join() of the worker returns at once, as it does up to Python 3.12 after a KeyboardInterrupt inside it
    (B-161): solve() still waits for the solve, and a SIGINT gives outcome STOPPED.

Exit status 0 = pass, 77 = skipped."""
import os
import signal
import subprocess
import sys
import threading
import time

import _common as common

CHILD = "--child" in sys.argv
if CHILD:
    sys.argv.remove("--child")
a = common.arguments()
rh = common.import_rh()
import numpy as np  # noqa: E402


def child():
    signal.signal(signal.SIGINT, signal.default_int_handler)
    col = common.falc(a.src)
    opt, env, tables, model = common.setup(rh, a.src, env=rh.Env(nthreads=1, logger=False))
    s = rh.Solver(model, env)
    s.set_atmos(rh.Atmosphere(**col["atmosphere"]))
    s.init("cold")
    print("solving", flush=True)
    t0 = time.time()
    try:
        s.solve(n_max_iter=100000, iter_limit=1e-300)
    except KeyboardInterrupt as e:
        dt = time.time() - t0
        info = e.info
        print(f"KeyboardInterrupt after {dt:.2f} s: outcome {info.outcome.name}, niter {info.niter}", flush=True)
        print(f"stopped at {time.time():.6f}", flush=True)
        assert info.outcome == rh.Outcome.STOPPED, info
        assert e.results["populations"][0].shape == (6, 82), e.results.keys()
    else:
        print("FAIL: solve returned", flush=True)
        sys.exit(2)
    try:
        s.solve()
    except rh.StateError:
        pass
    else:
        print("FAIL: a solve after the stop without init", flush=True)
        sys.exit(3)
    s.init("cold")
    info = s.solve()
    assert info.converged, info
    print(f"after init: converged in {info.niter} iterations", flush=True)


if CHILD:
    child()
    sys.exit(0)

fails = []
env_vars = dict(os.environ)
p = subprocess.Popen([sys.executable, os.path.abspath(__file__), "--child", "--src", a.src], stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT, text=True, env=env_vars)
lines = []
for line in p.stdout:
    lines.append(line.rstrip())
    if line.startswith("solving"):
        break
else:
    print("FAIL: the child never said solving:\n" + "\n".join(lines))
    sys.exit(1)
time.sleep(1.0)
t0 = time.time()
p.send_signal(signal.SIGINT)
try:
    rest, _ = p.communicate(timeout=30)
except subprocess.TimeoutExpired:
    p.kill()
    rest, _ = p.communicate()
    fails.append("the child did not end in 30 s after SIGINT")
lines += rest.splitlines()
# --- the time from the signal to the KeyboardInterrupt in the child (the stop at the next iteration boundary), not
#     to the end of the child, which also does a second, full solve and so depends on the load of the machine
stopped = [float(l.split()[2]) for l in lines if l.startswith("stopped at ")]
dt = stopped[0] - t0 if stopped else float("inf")
print("\n".join(l for l in lines if l.startswith(("solving", "KeyboardInterrupt", "after init", "FAIL"))))
print(f"the child stopped {dt:.2f} s after the signal")
if p.returncode != 0:
    fails.append(f"the child's exit status is {p.returncode}:\n" + "\n".join(lines[-15:]))
if dt > 2.0:
    fails.append(f"{dt:.2f} s from SIGINT to the KeyboardInterrupt in the child (more than 2 s)")
if not any(l.startswith("KeyboardInterrupt after") for l in lines):
    fails.append("no KeyboardInterrupt in the child")

# 2. a stop request now, from another thread
col = common.falc(a.src)
opt, env, tables, model = common.setup(rh, a.src, env=rh.Env(nthreads=1, logger=False))
s = rh.Solver(model, env)
s.set_atmos(rh.Atmosphere(**col["atmosphere"]))
s.init()
timer = threading.Timer(0.4, lambda: env.request_stop(now=True))
timer.start()
try:
    info = s.solve(n_max_iter=100000, iter_limit=1e-300)
except rh.Stopped as e:
    if e.info is None or e.info.outcome not in (rh.Outcome.STOPPED, rh.Outcome.FAILED):
        fails.append(f"Stopped without a filled info: {e.info}")
    print(f"STOP_NOW: {type(e).__name__}, outcome {e.info.outcome.name if e.info else None}, niter {e.info.niter if e.info else None}")
else:
    # seen between two iterations: no sweep in flight, the solve ends there as at a boundary (B-144)
    if info.outcome != rh.Outcome.STOPPED:
        fails.append(f"request_stop(now=True) did not stop the solve: {info}")
    print(f"STOP_NOW: between iterations, outcome {info.outcome.name}, niter {info.niter}")
timer.join()
env.clear_stop()
s.init("cold")
info = s.solve()
if not info.converged:
    fails.append(f"no convergence after clear_stop and init: {info}")

# a boundary stop from another thread: the solve returns STOPPED without an exception
s.init("cold")
timer = threading.Timer(0.4, lambda: env.request_stop())
timer.start()
info = s.solve(n_max_iter=100000, iter_limit=1e-300)
timer.join()
env.clear_stop()
if info.outcome != rh.Outcome.STOPPED:
    fails.append(f"boundary stop: outcome {info.outcome}")
print(f"STOP_AT_BOUNDARY: outcome {info.outcome.name}, niter {info.niter}")

# 3. a SIGINT at the start of a solve, from a thread: a KeyboardInterrupt with the info
s.init("cold")
signal.signal(signal.SIGINT, signal.default_int_handler)
timer = threading.Timer(0.02, lambda: os.kill(os.getpid(), signal.SIGINT))
timer.start()
try:
    info = s.solve()
except KeyboardInterrupt as e:
    print(f"a press during a solve: KeyboardInterrupt, outcome {e.info.outcome.name}")
else:
    fails.append("a SIGINT during the solve was swallowed")
timer.join()

# 4. a SIGINT inside the worker thread's start(), before and after the launch (B-146)
real_start = threading.Thread.start
for when in ("before", "after"):
    def start(self, when=when):
        if self.name != "rh-solve":
            return real_start(self)
        if when == "before":
            signal.raise_signal(signal.SIGINT)
            real_start(self)
        else:
            real_start(self)
            signal.raise_signal(signal.SIGINT)
    s.init("cold")
    threading.Thread.start = start
    try:
        info = s.solve(n_max_iter=100000, iter_limit=1e-300)
    except KeyboardInterrupt as e:
        einfo = getattr(e, "info", None)
        if einfo is None:
            fails.append(f"a SIGINT {when} the launch in start(): KeyboardInterrupt without .info")
        elif einfo.outcome != rh.Outcome.STOPPED:
            fails.append(f"a SIGINT {when} the launch in start(): outcome {einfo.outcome}")
        print(f"a press {when} the launch in start(): KeyboardInterrupt, "
              f"outcome {einfo.outcome.name if einfo else None}")
    else:
        fails.append(f"a SIGINT {when} the launch in start() was swallowed: {info}")
    finally:
        threading.Thread.start = real_start
    left = [t for t in threading.enumerate() if t.name == "rh-solve"]
    if left:
        for t in left:  # give a stray solve its stop, so that the process can end
            env.request_stop(now=True)
            t.join()
        fails.append(f"a SIGINT {when} the launch in start() left the solve thread running")
    env.clear_stop()

# 5. a join() that returns before the thread has ended (Python <= 3.12 after a KeyboardInterrupt in join, B-161)
real_join = threading.Thread.join


def quick_join(self, timeout=None):
    if self.name == "rh-solve":
        return None
    return real_join(self, timeout)


s.init("cold")
threading.Thread.join = quick_join
timer = threading.Timer(0.3, lambda: os.kill(os.getpid(), signal.SIGINT))
timer.start()
try:
    info = s.solve(n_max_iter=100000, iter_limit=1e-300)
except KeyboardInterrupt as e:
    if e.info.outcome != rh.Outcome.STOPPED:
        fails.append(f"a join() that returns at once: outcome {e.info.outcome.name}, the solve was not waited for")
    print(f"a press with a join() that returns at once: KeyboardInterrupt, outcome {e.info.outcome.name}")
except Exception as e:  # the old code: solve() returned at once, with no status from the worker
    fails.append(f"a join() that returns at once: {type(e).__name__}: {e}")
else:
    fails.append(f"a join() that returns at once: the SIGINT was swallowed: {info}")
finally:
    threading.Thread.join = real_join
    timer.cancel()  # the old code returned before the timer fired
try:
    timer.join()
except KeyboardInterrupt:
    pass
left = [t for t in threading.enumerate() if t.name == "rh-solve"]
if left:
    for t in left:
        env.request_stop(now=True)
        t.join()
    fails.append("a join() that returns at once left the solve thread running")
env.clear_stop()

if fails:
    print("\n".join("FAIL: " + f for f in fails))
    sys.exit(1)
print("interrupt: pass")
