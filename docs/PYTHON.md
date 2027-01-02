# Python bindings of the RH library

`import rh` gives Python the public C API of `librh` (`include/rh/rh.h`): build options, tables and a model, give an
atmosphere as numpy arrays in SI units, solve (cold or warm), synthesize, and read the populations, J, n_e and the
spectrum back as numpy arrays. The package is pure Python over `ctypes`; numpy is its only dependency (Python >= 3.10).
There is no build step and no compiler. The bindings are `python/rh/`; `python/rhanalyze/` is a separate package.

## Install and find the library

```
pip install -e python/          # or: PYTHONPATH=<RH>/python
```

The shared library is opened when the first object is made, from the first of these that works:

1. the environment variable `RH_LIBRARY`, a path to `librh.so.3` (`librh.3.dylib` on macOS);
2. `librh.so.3` (`librh.3.dylib`) on the dynamic linker's search path (`LD_LIBRARY_PATH`, the rpath, a system folder);
3. `ctypes.util.find_library("rh")`.

The `OSError` names all three. `rh.version()` is the library's version string ("3.0.0 (<git describe>)") and `rh.version_number()` its `RH_VERSION`
(`MAJOR * 10000 + MINOR * 100 + PATCH`, the same for the program and the library; the SONAME carries the major
number, so a new major version is a new `librh.so.N`; `py_version`). The `size` field that every descriptor starts with is
the handshake with the C structs, and the test `py_layout` compares the ctypes mirror (`python/rh/_capi.py`) with the
C compiler's layout of `rh.h`.

## An example

```python
import numpy as np, rh

opt = rh.Options.from_file("run.toml")          # or rh.Options.from_toml(text)
opt["solver.iter_limit"] = 1e-3                 # a TOML literal is made from the Python value
env = rh.Env()                                  # optional; the log goes to logging.getLogger("rh")
tables = rh.Tables(opt, env)
model = rh.Model(opt, tables, env, moving=False, polarized=False)
model.nspect, model.nrays, model.nactive, model.mu, model.wmu

atm = rh.Atmosphere(depth=cmass, scale="column_mass", gravity=274.0, T=T, ne=ne, vel=v, vturb=vt, nH=nH)  # SI
solver = rh.Solver(model, env)
solver.set_atmos(atm)
solver.init("cold")                             # or "warm"
info = solver.solve()                           # SolveInfo: outcome, converged, niter, last_change, seconds, ...
spec = solver.synthesize()                      # Spectrum: lambda_ [nm], I [nspect, nrays], Q, U, V or None
spec = solver.synthesize(mu=[0.2, 0.5, 1.0])    # at those directions: I [nspect, 3] (below)
n = solver.populations(0)                       # [nlevel, ndep] of active atom 0; also lte_populations(0)
J, ne_out, lam = solver.J, solver.ne, solver.wavelength
```

`tests/python/test_api.py` is a complete FAL-C Ca II run (the options are those of `tests/api/api_test.c`).

### Timing and work of a solve

`solver.stats()` (`rh_solver_stats`, Q-131) is a dict for the last `solve()` and the synthesis after it: `niter`,
`n_sweeps`, `n_formal` (those of the `SolveInfo`), `n_rates`, `n_rates_lu`, `n_background`, `background_seconds`, and
`stages`, a list of `{name, level, count, wall, cpu}` in seconds, the stages the library times (the same entries as the
`[[stage]]` tables of `rh`'s `stats.toml`; `cpu` is of the process, summed over the threads; a stage of level L lies
inside the one of level L - 1, so do not add across levels). The stages start from the `solve()` call: the time of
`set_atmos` and `init` before it is not in them. It is empty (zeros, `stages == []`) before the first solve and after
`init`. The list is by level, the outermost first; at most 32 stages are reported (there is one finest-level stage per PRD line, so a model with many such lines can have more: `n_stage_dropped` counts what did not fit, always from the finest level).

### Synthesis at a client's mu

`solver.synthesize(stokes=False, mu=None)`. With `mu=None` the intensity is that of the model's rays (`[nspect,
model.nrays]`). With `mu` a non-empty 1-D sequence or array of cosines in (0, 1] (any order, converted to float64) the
`Spectrum` has one column per mu, in the order given: `I` of shape `[nspect, len(mu)]`, in arrays of Python's own
(`rh_solver_synthesize` with `n_mu > 0`, Q-125, whose rules apply: 1-D models only, the incident radiation at the top
interpolated in mu, hydrostatic models refused; `prd.angle_dependence = "full"` works since Q-152). An empty or non-1-D `mu` is an
`InputError` raised before the library is called; a value outside (0, 1] or not finite is the library's `InputError`.
`Q`, `U`, `V` are arrays of the same shape only when the call was made with `stokes=True` and the library solved the
full Stokes equations (the atmosphere has a field); otherwise they are `None`, as for `mu=None`. At a mu of one of the
model's rays the column equals that ray's within `iter_limit`, not bit for bit; one call with several mu equals separate
calls bit for bit, and so does a repeated call, with or without `mu` (the synthesis at the model's rays runs once after
each solve, `init`, restore or `set_atmos`, and again only for another `stokes`; B-147).

## Options

`Options` is a TOML document in memory. `Options.from_toml(text)` and `from_file(path)` load one, `opt.load_toml(text)`
merges one, `opt["a.b"] = value` sets one key (`rh_options_set`). A Python value becomes a TOML literal: `bool` (and
`numpy.bool_`) gives `true`/`false`, integers (`int`, numpy integers) and floats (`float`, numpy floats, with `nan`,
`inf`, `-inf`) give their digits, `str` a basic string (a `pathlib.Path` the string of its path), `list`, `tuple` and
numpy arrays arrays, `dict` an inline table (keys quoted unless bare), e.g. for `species.atoms`:
`opt["species.atoms"] = [{"file": "Atoms/H_6.atom"}, {"file": "Atoms/CaII.atom", "active": True, "initial": "zero_radiation"}]`.
Anything else is an `InputError`. There is no read-back (`opt[key]`): the C API has no getter.

- Relative file names inside the options resolve against the **working directory of the process**, also for
  `from_file` (it reads the text; it does not tell the library where the file was). Give absolute paths when in doubt.
- The library opens no file: the files the options name are asked for from the **loader** of the `Env` (Q-146).
  `rh.Env()` reads them from disk; `rh.Env(loader=f)` takes a callable `f(name: str) -> bytes` (any buffer) that is
  called with the name as the options give it, from the thread of the `Tables(...)` or `Model(...)` call. It serves
  a name from memory, an archive or a database, e.g. an atom file made in memory, under a name that exists on no disk:
  `opt["species.atoms"] = [{"file": "mem/H.atom"}, ...]` and `f` returns the bytes of "mem/H.atom". It raises
  `OSError` (`FileNotFoundError` for a name it does not have) when it cannot: the library then reports a missing file
  (`DataError`, with the name). `Tables` and `Model` made without an `Env` use a private one that reads files.
- A solve needs `abundances.file`, `lines.vmicro_kms`, `solver.n_max_iter` and a non-empty `species.atoms`; the data
  tables are named by `data.dir` (the tests set it explicitly). The atom, molecule and abundance **files** are not
  installed with the library: the options point at a source tree or your own copies. They cannot be given as arrays.
- The library takes no file output and one column at a time. `atmosphere.file`, `atmosphere.itop_file`,
  `polarization.field_file`, `run.stop_file` and `storage.dir` are refused by `opt[...] =` (`InputError`); the
  `output.*`, `restart.*` and `ray.*` settings (except "no output"), file stores, geometries other than `plane_1d`
  and modes other than `run` are refused by `rh.Model(...)` (see `rh.h` and CONFIG.md).

## Atmosphere

All arguments are SI: m, m s^-1 (positive up), m^-3, kg m^-2, K, T, rad. `scale` is `"column_mass"` (depth in
kg m^-2, increasing), `"tau500"` (increasing) or `"height"` (m, decreasing); depth point 0 is the top. `nH` is `None`
(hydrogen in LTE from the pressure, column-mass scale only) or an array of shape `[6, ndep]`. `B`, `gamma`, `chi` are all
given or none; `itop` is `None` or `[nspect, nrays]`. `id` defaults to `"python"`. The Python side checks shapes and
dtypes only; the library checks the values (finite, `T > 0`, monotonic depth, ...). A bad shape or value is an
`InputError`. `rh.Atmosphere` copies the arrays into the library.

## Results are copies

Every array that comes out is a copy with its own memory. A view into the library is valid only until the next call on
the solver, and a live numpy array on it would dangle after `set_atmos` or `solve`, so the bindings do not offer one.

## Warm starts

`solver.set_atmos(atm, keep=True)` keeps the departure coefficients of the solve it replaces. A warm start is
`set_atmos(col2, keep=True)` followed by `init("warm")`, on every column of a chain; without `keep=True` on the step
before, `init("warm")` is a `StateError`.

The columns of a chain may have different depth grids (another number of points, or other depth points): `init("warm")` then
moves the kept departure coefficients, PRD rho and J onto the column mass of the new atmosphere (PCHIP in log10 of it, the
end values outside the old range). Column masses that are not finite, above 0 and strictly increasing give an error.

## Objects and lifetimes

Each of `Options`, `Env`, `Tables`, `Model`, `Atmosphere`, `Solver` owns one C handle, freed by `close()` (idempotent;
also by `with` and by the garbage collector). Using a closed object is a `StateError`. The library's own reference counts
keep tables, model and env alive for what uses them, so these can be closed before the solver; the Python objects also
keep references to what they were made from.

## Threads

Solvers on one `Model`, each used by one Python thread (e.g. `concurrent.futures.ThreadPoolExecutor`), run in parallel:
the GIL is released during every call (`ctypes.CDLL`; `PyDLL` would deadlock with the library's threads). One `Solver`
must not be used by two threads at once: a second call raises `StateError` instead of corrupting it (`py_threads`).
`Env(nthreads=0)` is the default, so `run.threads` of the options decides; a value above 0 overrides it.

Results depend on the thread count only in the last digits: at a fixed thread count a run is bit for bit repeatable, but
another count sums in another order (in the tests up to about 4e-13 relative in the spectra, 1 thread against 4 or 8).
Neither is closer to the truth; this is intended. For bit-for-bit comparisons, use the same thread count.

## Ctrl-C

Only `Solver.solve` is interrupted. On the main thread it runs the C call on a worker thread while the main thread waits
in `join()`. The first Ctrl-C asks the env for a stop at the end of the iteration (`STOP_AT_BOUNDARY`), the second drops
the sweep in flight (`STOP_NOW`), later ones only print that the solve is still running (`solve` never returns while the
worker is inside the library). If any Ctrl-C was seen, `solve` raises `KeyboardInterrupt` with `.info` (the `SolveInfo`)
and `.results` (copies of the populations, J and n_e of the last completed iteration), also when the solve had finished
in the meantime. The stop that the call asked for is cleared when it ends. **After a stop the solver is not
resumable**: `init("cold")` before the next solve (`synthesize` of the stopped state is allowed).

On another thread `solve` is a direct call without signal handling, and a Ctrl-C does not stop a solve in a thread pool.
For that, `env.request_stop(now=False)` (any thread) asks every solver of the env to stop, and `env.clear_stop()` takes
the request back (it stays until then, so later solves stop at once). A stop at the boundary returns with
`info.outcome == Outcome.STOPPED`. `request_stop(now=True)` drops the sweep in flight and raises `rh.Stopped` with
`.info`; a request that the solver sees between two iterations finds no sweep in flight, and the solve ends there as at a
boundary (`Outcome.STOPPED`, no exception), as `RH_STOP_NOW` does in C (`rh.h`). Code that stops solves this way
catches `rh.Stopped` and also checks `info.outcome` of a normal return.

## Errors

A non-OK status of the library raises a subclass of `rh.RHError(status, where, message)`: `InputError` (also a
`ValueError`; the bindings' own checks too), `DataError`, `NumericError`, `NoMemory` (also a `MemoryError`), `Stopped`,
`StateError`, `InternalError`. A failed solve has the filled `SolveInfo` as `.info`. A solve that reaches its iteration
limit is **not** an exception: `info.converged` is False, `info.outcome == Outcome.LIMIT`, and a warning goes to the log.

Out of memory for anything sized by the model or the atmosphere raises `NoMemory`, and the object can be used again as
after any failure of that call (`rh.h`, Q-134). The core still **aborts the process** when a small, fixed-size
allocation fails and when an internal assertion fails (a bug in RH): Python cannot catch that.

## Logging

The library's messages go to `logging.getLogger("rh")` (or the `logger` of `Env(logger=...)`; `logger=False` is silent).
The library hands over fragments of lines: they are assembled into whole lines, each one record at INFO. Its warnings
and errors are WARNING and ERROR records with the routine in `record.rh_where`. A partial line left at the end of a call
is flushed. The default level of the `rh` logger is that of the root logger (WARNING); set `logging.getLogger("rh").setLevel(logging.INFO)`
to see the iteration log.

## Tests

`ctest -L python` (needs `numpy` and the shared library; they skip, exit status 77, without): `py_layout` (the ctypes
mirror against the compiler, no numpy), `py_options` (the TOML encoder), `py_version` (`rh.version()` against `rh.h` and `pyproject.toml`), `py_reference` and `py_api` (the FAL-C Ca II run
from Python against `api_test_so dump`, the same `librh.so`: intensity, wavelengths and populations equal bit for bit),
`py_loader` (`Env(loader=...)`: an atom from memory, a loader that fails), `py_synthmu` (`synthesize(mu=...)`), `py_threads` (four solvers in a thread pool equal one solver in sequence),
`py_interrupt` (SIGINT in a child process, a stop request from a thread), `py_logging`.

## What the bindings do not do

Atoms, molecules and abundances from arrays (the API reads the formats of the files, from bytes the loader gives); the RH output
files (`rhanalyze`); a Python stop-poll callback; packaging of `rhanalyze`; wheels.
