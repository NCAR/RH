#!/usr/bin/env python3
"""The log of the library on logging (Q-90).

 1. The assembly of fragments (the callback of rh/_log.py called as the library calls it): fragments without a newline
    wait for it, several lines in one fragment come out as several records, a partial line is flushed at the end of a
    call, two threads do not mix their lines, levels 1 and 2 are WARNING and ERROR records with `rh_where`, an exception
    in a handler does not escape, a KeyboardInterrupt is held back and raised after the call.
 2. A real run (FAL-C, Ca II): every INFO record is one line without a newline, the convergence line is there, the
    library's warnings arrive as WARNING records with `rh_where`, a solve that stops at its iteration limit gives a
    WARNING of the bindings and no exception; logger=False is silent, and a logger of one's own gets everything.

Exit status 0 = pass, 77 = skipped."""
import logging
import sys
import threading

import _common as common

a = common.arguments()
rh = common.import_rh()
from rh import _log  # noqa: E402

fails = []


def check(cond, what):
    if not cond:
        fails.append(what)
        print("FAIL:", what)


class Collect(logging.Handler):
    def __init__(self):
        super().__init__(logging.DEBUG)
        self.records = []

    def emit(self, record):
        self.records.append(record)


def fresh(name):
    lg = logging.getLogger(name)
    lg.setLevel(logging.DEBUG)
    lg.propagate = False
    for h in list(lg.handlers):
        lg.removeHandler(h)
    h = Collect()
    lg.addHandler(h)
    return lg, h


# 1. the assembly
lg, h = fresh("rh.test.unit")
key = _log.register(lg)
cb = _log.CALLBACK
call = _log._callback
call(key, 0, None, b"abc")
check(h.records == [], "a fragment without a newline waits")
call(key, 0, None, b"def\nghi")
check([r.getMessage() for r in h.records] == ["abcdef"], f"the line is assembled: {[r.getMessage() for r in h.records]}")
call(key, 0, None, b"\nj\nk\n")
check([r.getMessage() for r in h.records] == ["abcdef", "ghi", "j", "k"], "several lines in a fragment")
call(key, 0, None, b"tail")
_log.flush()
check(h.records[-1].getMessage() == "tail", "a partial line is flushed at the end of a call")
check(all(r.levelno == logging.INFO for r in h.records), "level 0 is INFO")
call(key, 1, b"somewhere", b"watch out")
call(key, 2, b"elsewhere", b"it broke")
check((h.records[-2].levelno, h.records[-2].rh_where, h.records[-2].getMessage()) == (logging.WARNING, "somewhere", "watch out"),
      "level 1 is WARNING with rh_where")
check((h.records[-1].levelno, h.records[-1].rh_where) == (logging.ERROR, "elsewhere"), "level 2 is ERROR with rh_where")
check(cb is _log.CALLBACK, "one callback object")

# two threads with partial lines
h.records.clear()
barrier = threading.Barrier(2)


def writer(tag):
    call(key, 0, None, (tag * 3).encode())
    barrier.wait()
    call(key, 0, None, (tag * 3 + "\n").encode())


ts = [threading.Thread(target=writer, args=(c,)) for c in "AB"]
[t.start() for t in ts]
[t.join() for t in ts]
check(sorted(r.getMessage() for r in h.records) == ["AAAAAA", "BBBBBB"], f"threads do not mix lines: {[r.getMessage() for r in h.records]}")

# a handler that raises, and a KeyboardInterrupt in it
class Bad(logging.Handler):
    def emit(self, record):
        raise RuntimeError("handler")


lg2 = logging.getLogger("rh.test.bad")
lg2.propagate = False
lg2.setLevel(logging.INFO)
lg2.addHandler(Bad())
lg2.raiseExceptions = False
k2 = _log.register(lg2)
logging.raiseExceptions = False
call(k2, 0, None, b"x\n")  # logging swallows handler errors; the callback must not raise either


class Interrupting(logging.Handler):
    def emit(self, record):
        raise KeyboardInterrupt


lg3 = logging.getLogger("rh.test.kbd")
lg3.propagate = False
lg3.setLevel(logging.INFO)
lg3.addHandler(Interrupting())
k3 = _log.register(lg3)
call(k3, 0, None, b"x\n")  # must not escape (ctypes would print it and go on)
try:
    _log.raise_pending()
except KeyboardInterrupt:
    pass
else:
    check(False, "the KeyboardInterrupt seen in the callback was lost")
_log.raise_pending()  # and is raised once
for k in (key, k2, k3):
    _log.unregister(k)

# 2. a real run
lg, h = fresh("rh.test.run")
col = common.falc(a.src)
env = rh.Env(nthreads=1, logger=lg)
opt, env, tables, model = common.setup(rh, a.src, env=env)
s = rh.Solver(model, env)
s.set_atmos(rh.Atmosphere(**col["atmosphere"]))
s.init()
info = s.solve()
msgs = [r.getMessage() for r in h.records if r.levelno == logging.INFO]
check(len(msgs) > 20, f"{len(msgs)} INFO lines")
check(all("\n" not in m for m in msgs), "no newline inside a record")
check(any(m.lstrip().startswith("-- Converged in") for m in msgs), "the convergence line is in the log")
warn = [r for r in h.records if r.levelno == logging.WARNING]
check(len(warn) > 0 and all(hasattr(r, "rh_where") for r in warn), f"library warnings as WARNING records with rh_where ({len(warn)})")
print(f"{len(msgs)} INFO lines, {len(warn)} warnings, first warning from {warn[0].rh_where if warn else None}")

# not converging: no exception, a warning of the bindings
glog, gh = fresh("rh")
s.set_atmos(rh.Atmosphere(**col["atmosphere"]))
s.init()
info = s.solve(n_max_iter=2)
check(info.outcome == rh.Outcome.LIMIT and not info.converged, f"outcome at the limit: {info}")
check(any(r.levelno == logging.WARNING and "did not converge" in r.getMessage() for r in gh.records), "WARNING for not converged")

# the default logger is "rh"; logger=False is silent
e2 = rh.Env(nthreads=1)
opt2, _, tab2, model2 = common.setup(rh, a.src, env=e2)
check(len(gh.records) >= 1, "the default env logs to 'rh'")
gh.records.clear()
silent = rh.Env(nthreads=1, logger=False)
common.setup(rh, a.src, env=silent)
check(gh.records == [], "logger=False is silent")

if fails:
    print(f"{len(fails)} failed")
    sys.exit(1)
print("logging: pass")
