#!/usr/bin/env python3
"""Solver.synthesize(mu=...) (Q-126): the synthesis at a client's directions through rh_solver_synthesize (Q-125).

 1. shape [nspect, n_mu], lambda as without mu, a list, a tuple and a float32 array are accepted (converted);
 2. at the mu of a model's ray the column equals that of mu=None within iter_limit (K = 1; the library measures 1e-11 at
    iter_limit 1e-6), and the difference shrinks with iter_limit;
 3. one call with several mu equals separate calls bit for bit, in any order; a repeated call too;
 4. mu=None is unchanged (the shape of the model's rays);
 5. refusals: an empty sequence, a 2-D array (InputError from Python, nothing called), mu = 0, 1.5, nan (InputError
    from the library, with its message); the solver is usable afterwards;
 6. stokes=True on a model without a field: Q, U, V are None (the library solves unpolarized, stokes = 0), also at a mu.

Exit status 0 = pass, 77 = skipped."""
import sys

import _common as common

a = common.arguments()
rh = common.import_rh()
import numpy as np  # noqa: E402

fails = []


def check(ok, what):
    print(("ok   " if ok else "FAIL ") + what)
    if not ok:
        fails.append(what)


col = common.falc(a.src)
atm = rh.Atmosphere(**col["atmosphere"])
env = rh.Env(nthreads=1, logger=False)
results = {}
for lim in ("1e-4", "1e-8"):
    opt, _, tables, model = common.setup(rh, a.src, iter_limit=lim, nrays=3, iters=200, env=env)
    s = rh.Solver(model, env)
    s.set_atmos(atm)
    s.init("cold")
    check(s.solve().converged, f"converged at iter_limit {lim}")
    main = s.synthesize()
    node = model.mu
    sp = s.synthesize(mu=node)
    check(sp.I.shape == (model.nspect, 3) and sp.I.flags.c_contiguous, f"shape {sp.I.shape}")
    check(np.array_equal(sp.lambda_, main.lambda_), "lambda_ as without mu")
    err = float(np.max(np.abs(sp.I - main.I) / np.abs(main.I)))
    results[lim] = err
    check(err <= float(lim), f"at the model's mu: max relative difference {err:g} <= iter_limit {lim}")
    check(sp.Q is None and sp.U is None and sp.V is None, "no Q, U, V without stokes")
check(results["1e-8"] < results["1e-4"], "the difference shrinks with iter_limit")

# the last solver (iter_limit 1e-8)
base = s.synthesize()
check(base.I.shape == (model.nspect, model.nrays), "mu=None: shape of the model's rays")
mus = [0.9, 0.3, 0.62, 0.05, 1.0]
many = s.synthesize(mu=mus)
check(many.I.shape == (model.nspect, 5), f"five mu: shape {many.I.shape}")
for k, m in enumerate(mus):
    one = s.synthesize(mu=[m])
    check(np.array_equal(one.I[:, 0], many.I[:, k]), f"mu {m}: one call equals the column of the call with five")
rev = s.synthesize(mu=mus[::-1])
check(np.array_equal(rev.I, many.I[:, ::-1]), "reversed order: the same columns")
check(np.array_equal(s.synthesize(mu=mus).I, many.I), "repeated call: bit for bit")
for conv in (tuple(mus), np.array(mus, dtype=np.float32), np.array(mus)[::-1][::-1]):
    got = s.synthesize(mu=conv).I
    check(got.shape == (model.nspect, 5), f"input {type(conv).__name__} accepted")
check(np.array_equal(s.synthesize(mu=np.array(mus)[::-1][::-1]).I, many.I), "a strided array is read as its values")
check(np.array_equal(s.synthesize(mu=0.5 * np.ones(1)).I, s.synthesize(mu=[0.5]).I), "array of one value")
# the synthesis at the model's rays runs once per solver state (B-147): a repeated mu=None call, also after client-mu
# calls, gives the same numbers bit for bit
again = s.synthesize()
check(np.array_equal(again.I, base.I), "the model's rays after client-mu calls: bit for bit (B-147)")
check(np.array_equal(s.synthesize().I, base.I), "mu=None repeated: bit for bit (B-147)")
many = s.synthesize(mu=mus)  # the reference of the bit-for-bit checks below, after the last mu=None call
rev = s.synthesize(mu=mus[::-1])
ref = many.I.copy()
many.I[:] = 0.0
check(np.array_equal(s.synthesize(mu=mus).I, ref), "results are the caller's own arrays (zeroing one changes nothing)")

# refusals
for bad, what in (([], "empty list"), (np.zeros((0,)), "empty array"), (np.ones((2, 2)) * 0.5, "2-D")):
    try:
        s.synthesize(mu=bad)
        check(False, f"{what}: refused")
    except rh.InputError as e:
        check(True, f"{what}: InputError ({e})")
for bad in ([0.0], [0.5, 1.5], [float("nan")], [-0.3]):
    try:
        s.synthesize(mu=bad)
        check(False, f"mu {bad}: refused")
    except rh.InputError as e:
        check("mu" in str(e), f"mu {bad}: InputError from the library: {e}")
check(np.array_equal(s.synthesize(mu=mus).I, ref), "the solver is usable after the refusals")

# Stokes on a model without a field
sp = s.synthesize(stokes=True, mu=mus)
check(sp.Q is None and sp.U is None and sp.V is None, "stokes=True without a field: Q, U, V None (client mu)")
check(float(np.max(np.abs(sp.I - ref) / ref)) < 1e-9, "and I the same to 1e-9 (the synthesis of the rays reran)")
sp = s.synthesize(stokes=True)
check(sp.Q is None, "stokes=True without a field: Q None (model's rays, as before)")

if fails:
    print(f"synthmu: {len(fails)} FAILED")
    sys.exit(1)
print("synthmu: pass")
