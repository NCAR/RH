#!/usr/bin/env python3
"""The Python bindings against the C API (Q-90).

usage: test_api.py --dump DIR [--rtol X] [--src DIR]      (RH_LIBRARY names librh; DIR has falc.dump of make_reference.py)

 1. FAL-C with Ca II from Python equals `api_test dump` (the same librh.so, the same options, the same column) bit for
    bit: wavelengths, intensity and the populations of Ca II. With the Intel compiler the C client (compiled and linked
    by icx) gives results that differ from every other process that loads the same library (Python, a gcc client) at
    the 1e-13 level, so CMake passes --rtol 1e-10 there (the tolerance of tests/e2e/api_vs_rh.py);
 2. results are copies (own memory, writable; not changed by the next call on the solver);
 3. the warm start: set_atmos(keep=True) on every column of a chain; without it the warm init is a StateError;
 4. the errors: a bad key, a bad shape, a missing required option, the wrong call order;
 5. close() is idempotent, a closed object is a StateError, a second thread on a busy solver is a StateError;
 6. model, tables, env and options can be released before the solver.

Exit status 0 = pass, 77 = skipped (no numpy, no library)."""
import os
import sys
import threading

import _common as common

a = common.arguments("--dump", "--rtol")
rtol = float(a.rtol or 0.0)  # 0: bit for bit (gcc); the CMakeLists passes 1e-10 for icx, see below
rh = common.import_rh()
import numpy as np  # noqa: E402

fails = []


def check(cond, what):
    if not cond:
        fails.append(what)
        print("FAIL:", what)


def raises(exc, what, f, *args, **kw):
    try:
        f(*args, **kw)
    except exc as e:
        return e
    except Exception as e:
        check(False, f"{what}: raised {type(e).__name__}: {e}, wanted {exc.__name__}")
        return None
    check(False, f"{what}: no exception, wanted {exc.__name__}")
    return None


col = common.falc(a.src)
opt, env, tables, model = common.setup(rh, a.src)
check(model.nspect == 287 and model.nrays == 5 and model.nactive == 1, f"model shape {model.nspect} {model.nrays} {model.nactive}")
check(np.allclose(model.wmu.sum(), 1.0), f"wmu sums to {model.wmu.sum()}")
mu0 = model.mu
mu0[0] = 99.0
check(model.mu[0] != 99.0, "model.mu is a copy")

atm = rh.Atmosphere(**col["atmosphere"])
check(atm.ndep == 82, "ndep")
s = rh.Solver(model, env)
s.set_atmos(atm)
check(s.ne.shape == (82,), "ne shape")
check(np.allclose(s.ne, col["atmosphere"]["ne"]), "ne equals the input")
s.init("cold")
J0 = s.J
info = s.solve()
check(info.outcome == rh.Outcome.CONVERGED and info.converged, f"converged: {info}")
st = s.stats()  # Q-131, before the synthesis (which adds to the work counts)
spec = s.synthesize()
n = s.populations(0)
check(st["niter"] == info.niter and st["n_sweeps"] == info.n_sweeps and st["n_formal"] == info.n_formal, f"stats counts {st}")
check(len(st["stages"]) > 0 and all(g["count"] > 0 and g["wall"] >= 0 and g["cpu"] >= 0 for g in st["stages"]), "stats stages")
check(any(g["name"] == "Iteration Total" for g in st["stages"]), "stats: the Iteration Total stage")

# 1. bit for bit against the C client
lam, st, nref, nl, nd, nr = common.read_dump(a.src, os.path.join(a.dump, "falc.dump"))
dl = float(np.max(np.abs(spec.lambda_ - np.array(lam))))
dI = float(np.max(np.abs(spec.I.ravel() - np.array(st[0]))))
dn = float(np.max(np.abs(n.ravel() - np.array(nref))))
print(f"python against api_test dump: max |d lambda| {dl:g}, max |d I| {dI:g}, max |d n| {dn:g}")
check(spec.I.shape == (model.nspect, nr), "I shape")
check(n.shape == (nl, nd), "population shape")
if rtol == 0.0:
    check(dl == 0.0 and dI == 0.0 and dn == 0.0, "bit for bit")
else:
    rel = lambda x, y: float(np.max(np.abs(x - y) / np.maximum(np.abs(y), 1e-300)))
    r = max(rel(spec.I.ravel(), np.array(st[0])), rel(n.ravel(), np.array(nref)))
    print(f"relative difference {r:g} (limit {rtol:g})")
    check(dl == 0.0 and r <= rtol, "agreement with the C client within rtol")
check(spec.Q is None and spec.U is None and spec.V is None, "no Stokes without a field")

# 2. copies
for name, arr in (("I", spec.I), ("n", n), ("J", s.J), ("lambda", spec.lambda_), ("wavelength", s.wavelength)):
    check(arr.flags.owndata or arr.base is not None, name)
    check(arr.flags.writeable, f"{name} is writable")
I_before, n_before = spec.I.copy(), n.copy()
s.set_atmos(rh.Atmosphere(**{**col["atmosphere"], "T": col["atmosphere"]["T"] * 1.02}))
raises(rh.StateError, "populations after set_atmos, before init", s.populations, 0)
check(np.array_equal(spec.I, I_before) and np.array_equal(n, n_before), "the arrays are not changed by the next calls on the solver")

# 3. warm start
s.set_atmos(atm, keep=True)
s.init("cold")
cold = s.solve()
s.set_atmos(rh.Atmosphere(**{**col["atmosphere"], "T": col["atmosphere"]["T"] * 1.01}), keep=True)
s.init("warm")
warm = s.solve()
check(warm.converged, f"the warm solve converges: {warm}")
print(f"cold {cold.niter} iterations, warm {warm.niter}")
s.set_atmos(atm)  # no keep: the b of the last solve is dropped
e = raises(rh.StateError, "warm without kept data", s.init, "warm")
check(e is not None and e.status == 7 and isinstance(e, rh.RHError), "StateError carries the status")

# 4. errors
o2 = rh.Options()
raises(rh.InputError, "unknown key", o2.__setitem__, "no.such.key", 1)
raises(rh.InputError, "None value", o2.__setitem__, "solver.n_max_iter", None)
check(issubclass(rh.InputError, ValueError) and issubclass(rh.NoMemory, MemoryError), "exception bases")
raises(rh.InputError, "refused key", o2.__setitem__, "atmosphere.file", "x")
raises(rh.RHError, "a model without the required options", lambda: rh.Model(o2, rh.Tables(o2)))
raises(rh.InputError, "nH shape", rh.Atmosphere, **{**col["atmosphere"], "nH": col["atmosphere"]["nH"][:5]})
raises(rh.InputError, "T shape", rh.Atmosphere, **{**col["atmosphere"], "T": col["atmosphere"]["T"][:-1]})
raises(rh.InputError, "field of two", rh.Atmosphere, **{**col["atmosphere"], "B": np.zeros(82), "gamma": np.zeros(82)})
raises(rh.InputError, "scale", rh.Atmosphere, **{**col["atmosphere"], "scale": "bogus"})
raises(rh.InputError, "T not positive", rh.Atmosphere, **{**col["atmosphere"], "T": -col["atmosphere"]["T"]})
raises(rh.InputError, "itop not 2-D", rh.Atmosphere, **{**col["atmosphere"], "itop": np.zeros(3)})
raises(rh.InputError, "init start", s.init, "tepid")
s2 = rh.Solver(model, env)
raises(rh.StateError, "init without atmosphere", s2.init)
raises(rh.StateError, "solve without atmosphere", s2.solve)
s2.set_atmos(atm)
raises(rh.StateError, "solve without init", s2.solve)
s2.init()
s2.solve()
e = raises(rh.StateError, "second solve per init", s2.solve)
bad = rh.Atmosphere(**{**col["atmosphere"], "itop": np.zeros((3, 2))})
raises(rh.InputError, "itop of the wrong size", s2.set_atmos, bad)
s2.close()

# 5. closing and threads
t = rh.Tables(opt, env)
t.close()
t.close()
check(t.closed, "closed")
raises(rh.StateError, "use of a closed Tables", rh.Model, opt, t)
at2 = rh.Atmosphere(**col["atmosphere"])
at2.close()
raises(rh.StateError, "closed atmosphere", s.set_atmos, at2)
s3 = rh.Solver(model, env)
s3.close()
s3.close()
raises(rh.StateError, "closed solver", s3.init)
with rh.Options.from_toml("[run]\nthreads = 1\n") as oo:
    pass
check(oo.closed, "with closes")
s.set_atmos(atm)
s._lock.acquire()
res = []
th = threading.Thread(target=lambda: res.append(raises(rh.StateError, "busy solver", s.init)))
th.start()
th.join()
s._lock.release()
check(res and res[0] is not None, "a second thread on a busy solver is a StateError")
check(raises(rh.StateError, "close of a busy solver", (lambda: (s._lock.acquire(), s.close())[1])) is not None, "close while busy")
s._lock.release()

# 6. release everything but the solver, then use it
opt.close()
tables.close()
model.close()
env.close()
s.set_atmos(atm)
s.init()
info2 = s.solve()
check(info2.converged, "the solver outlives model, tables, env and options (the library holds its own references)")
spec2 = s.synthesize()
check(np.array_equal(spec2.I, spec.I), "the same intensity after the releases")
s.close()

if fails:
    print(f"{len(fails)} failed")
    sys.exit(1)
print("api: all pass")
