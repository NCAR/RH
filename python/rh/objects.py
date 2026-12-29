"""The objects of the bindings: Env, Tables, Model, Atmosphere, Solver (Q-90).

Each owns one C handle, freed by close() (idempotent; also by `with`, and by the garbage collector as a last resort).
The objects keep references to the Python objects they were made from, so that the callback of an Env outlives every
solver that uses it. Everything that comes out of the library is a copy: a view of the library is valid only until the
next call on the solver, and a numpy array on it would dangle.
"""
import contextlib
import dataclasses
import enum
import logging
import signal
import sys
import threading

import numpy as np

from . import _capi, _loader, _log
from .errors import RHError, input_error, state_error
from .options import Options


class Outcome(enum.IntEnum):
    """rh_outcome: how the last solve ended."""
    NOT_RUN = _capi.RH_OUTCOME_NOT_RUN
    CONVERGED = _capi.RH_OUTCOME_CONVERGED
    LIMIT = _capi.RH_OUTCOME_LIMIT
    STOPPED = _capi.RH_OUTCOME_STOPPED
    FAILED = _capi.RH_OUTCOME_FAILED


@dataclasses.dataclass
class SolveInfo:
    outcome: Outcome
    converged: bool
    niter: int
    last_change: float
    seconds: float
    n_sweeps: int
    n_formal: int


@dataclasses.dataclass
class Spectrum:
    """The emergent radiation: lambda_ [nm] (nspect), I (and Q, U, V or None) [nspect, nrays], or [nspect, len(mu)] after synthesize(mu=...)."""
    lambda_: np.ndarray
    I: np.ndarray
    Q: np.ndarray = None
    U: np.ndarray = None
    V: np.ndarray = None


def _call(f, *args):
    """A call into the library with its error record: flush the log, raise what the log callback saw."""
    err = _capi.Error()
    try:
        st = f(*args, _capi.byref(err))
    finally:
        _log.flush()
    _log.raise_pending()
    _loader.raise_pending()
    _capi.check(st, err)


class _Handle:
    """A C handle with a state: closed or not."""
    _h = None
    _what = "object"

    def _handle(self):
        if not self._h:
            raise state_error(f"the {self._what} is closed")
        return self._h

    @property
    def closed(self):
        return not self._h

    def _free(self, h):  # pragma: no cover
        raise NotImplementedError

    def close(self):
        """Release the C object; safe to call more than once."""
        h, self._h = self._h, None
        if h:
            self._free(h)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def __del__(self):
        try:
            if self._h and _capi is not None:
                self.close()
        except Exception:
            pass


class Env(_Handle):
    """How the library runs: the number of threads of a solve, the log, the stop request.

    nthreads=0 (the default) takes run.threads of the options; a value above 0 overrides it. The log of the library
    goes to `logger` (default logging.getLogger("rh")): complete lines at INFO, library warnings and errors at WARNING
    and ERROR, with the routine in the record's `rh_where`. logger=False drops the log.

    The library opens no file: the files that the options name (atoms, molecules, abundances, tables, ...) are asked
    for from the loader of the Env. loader=None (the default) reads them from disk, by the name the options give
    (relative to the working directory); loader=f is a callable f(name: str) -> bytes (or any buffer) that gives the
    bytes of the name, from memory, a database, an archive; it raises OSError (FileNotFoundError for a name that does
    not exist: the library then reports a missing file) when it cannot. It is called from the thread of the Tables(...)
    or Model(...) call that needs the file.

    A Ctrl-C reaches only a Solver.solve that runs on the main thread. A solve in a thread pool is stopped with
    request_stop().
    """
    _what = "Env"

    def __init__(self, nthreads=0, logger=None, loader=None):
        self._key = None
        self._lkey = None
        if loader is not None and not callable(loader):
            raise input_error(f"loader must be a callable name -> bytes, not {type(loader).__name__}")
        L = _capi.lib()
        if logger is None:
            logger = logging.getLogger("rh")
        elif logger is False:
            logger = None
        self._key = _log.register(logger)
        d = _capi.EnvDesc()
        d.nthreads = int(nthreads)
        d.log = _log.CALLBACK
        d.log_data = self._key
        h = _capi.handle()
        self._lkey = _loader.register(loader if loader is not None else _loader.file_loader)
        try:
            _call(L.rh_env_create, _capi.byref(d), _capi.byref(h))
            status = L.rh_env_set_loader(h, _loader.LOAD, _loader.RELEASE, self._lkey)
            if status != _capi.RH_OK:
                L.rh_env_release(h)
                raise input_error("rh_env_set_loader failed")
        except BaseException:
            _log.unregister(self._key)
            _loader.unregister(self._lkey)
            raise
        self._h = h

    def _free(self, h):
        _capi.lib().rh_env_release(h)
        _log.unregister(self._key)
        _loader.unregister(self._lkey)

    def request_stop(self, now=False):
        """Ask every solver of this env to stop: at the next iteration boundary, or now (the sweep in flight is
        dropped, and solve raises Stopped; a request seen between two iterations ends the solve there, with
        outcome STOPPED and no exception, as in C). The request stays until clear_stop()."""
        req = _capi.RH_STOP_NOW if now else _capi.RH_STOP_AT_BOUNDARY
        _call(_capi.lib().rh_env_request_stop, self._handle(), req)

    def clear_stop(self):
        _call(_capi.lib().rh_env_clear_stop, self._handle())


def _opt_handle(opt):
    if not isinstance(opt, Options):
        raise input_error(f"expected an rh.Options, got {type(opt).__name__}")
    return opt._handle()


@contextlib.contextmanager
def _create_env(env):
    """The env of a create call: the one given, or (the library has no loader without an env) a private one that reads
    files and does not log, closed after the call."""
    if env is not None:
        yield env
        return
    tmp = Env(logger=False)
    try:
        yield tmp
    finally:
        tmp.close()


def _env_handle(env):
    if env is None:
        return None
    if not isinstance(env, Env):
        raise input_error(f"expected an rh.Env or None, got {type(env).__name__}")
    return env._handle()


class Tables(_Handle):
    """The physics tables (partition functions, Barklem, H-minus, Gaunt) that the options name (data.*), read once
    and shared by models."""
    _what = "Tables"

    def __init__(self, opt, env=None):
        L = _capi.lib()
        h = _capi.handle()
        with _create_env(env) as e:  # no env: one that reads files and logs nothing, for this call
            _call(L.rh_tables_create_from_files, _opt_handle(opt), _env_handle(e), _capi.byref(h))
        self._h = h
        self._env = env

    def _free(self, h):
        _capi.lib().rh_tables_release(h)


class Model(_Handle):
    """Atoms, molecules, wavelength grid, rays and abundances, built from the options and the tables.

    moving: the atmospheres have velocities; polarized: they have a magnetic field (the options then need
    polarization.mode and polarization.b_char_tesla).
    """
    _what = "Model"

    def __init__(self, opt, tables, env=None, moving=False, polarized=False):
        L = _capi.lib()
        if not isinstance(tables, Tables):
            raise input_error(f"expected an rh.Tables, got {type(tables).__name__}")
        flags = (_capi.RH_MODEL_MOVING if moving else 0) | (_capi.RH_MODEL_POLARIZED if polarized else 0)
        h = _capi.handle()
        with _create_env(env) as e:
            _call(L.rh_model_create, _opt_handle(opt), tables._handle(), _env_handle(e), flags, _capi.byref(h))
        self._h = h
        self._tables, self._env = tables, env
        info = _capi.ModelInfo()
        try:
            _call(L.rh_model_info_get, h, _capi.byref(info))
            self._nspect, self._nrays, self._nactive = info.nspect, info.nrays, info.nactive
            self._flags = info.flags
            self._mu = _capi.copy_doubles(info.mu, (info.nrays,))
            self._wmu = _capi.copy_doubles(info.wmu, (info.nrays,))
        except BaseException:
            self.close()
            raise

    def _free(self, h):
        _capi.lib().rh_model_release(h)

    @property
    def nspect(self):
        return self._nspect

    @property
    def nrays(self):
        return self._nrays

    @property
    def nactive(self):
        return self._nactive

    @property
    def moving(self):
        return bool(self._flags & _capi.RH_MODEL_MOVING)

    @property
    def polarized(self):
        return bool(self._flags & _capi.RH_MODEL_POLARIZED)

    @property
    def mu(self):
        """The cosines of the ray angles [nrays] (a copy)."""
        return self._mu.copy()

    @property
    def wmu(self):
        """Their quadrature weights [nrays] (a copy)."""
        return self._wmu.copy()


_SCALES = {"column_mass": _capi.RH_SCALE_COLUMN_MASS, "tau500": _capi.RH_SCALE_TAU500,
           "height": _capi.RH_SCALE_HEIGHT}


def _vec(name, a, ndep=None):
    try:
        x = np.ascontiguousarray(a, dtype=np.float64)
    except (TypeError, ValueError) as e:
        raise input_error(f"{name}: cannot make a float64 array ({e})") from e
    if x.ndim != 1:
        raise input_error(f"{name}: expected a 1-D array, shape is {x.shape}")
    if ndep is not None and x.shape[0] != ndep:
        raise input_error(f"{name}: {x.shape[0]} values, but depth has {ndep}")
    return x


class Atmosphere(_Handle):
    """A 1-D column in SI units (m, m/s, m^-3, kg m^-2, K, T, rad); depth point 0 is the top.

    scale is "column_mass" (depth in kg m^-2, increasing), "tau500" (increasing) or "height" (m, decreasing).
    nH is None (hydrogen in LTE from the pressure; column mass only) or [6, ndep], the populations of the six levels
    of hydrogen. B, gamma and chi (the field strength, its inclination and azimuth) are all given or none. itop is
    the radiation incident at the top [nspect, nrays] or None. Shapes are checked here, values (finite, T > 0,
    monotonic depth, ...) by the library; a bad one is an InputError. The library copies the arrays.
    """
    _what = "Atmosphere"

    def __init__(self, depth, scale, gravity, T, ne, vel, vturb, nH=None, B=None, gamma=None, chi=None, itop=None,
                 id="python"):
        L = _capi.lib()
        if scale not in _SCALES:
            raise input_error(f"scale must be one of {sorted(_SCALES)}, not {scale!r}")
        depth = _vec("depth", depth)
        n = depth.shape[0]
        T, ne, vel, vturb = (_vec(nm, a, n) for nm, a in (("T", T), ("ne", ne), ("vel", vel), ("vturb", vturb)))
        field = [B, gamma, chi]
        if any(f is not None for f in field) and any(f is None for f in field):
            raise input_error("B, gamma and chi must be given all together or not at all")
        if B is not None:
            B, gamma, chi = (_vec(nm, a, n) for nm, a in (("B", B), ("gamma", gamma), ("chi", chi)))
        if nH is not None:
            try:
                nH = np.ascontiguousarray(nH, dtype=np.float64)
            except (TypeError, ValueError) as e:
                raise input_error(f"nH: cannot make a float64 array ({e})") from e
            if nH.shape != (6, n):
                raise input_error(f"nH: shape {nH.shape}, expected (6, {n})")
        if itop is not None:
            itop = np.ascontiguousarray(itop, dtype=np.float64)
            if itop.ndim != 2:
                raise input_error(f"itop: expected a 2-D array [nspect, nrays], shape is {itop.shape}")
        ident = str(id).encode("utf-8")
        if len(ident) >= _capi.RH_ID_SIZE:
            raise input_error(f"id: {len(ident)} bytes, at most {_capi.RH_ID_SIZE - 1}")
        d = _capi.AtmosDesc()
        d.ndep = n
        d.id = ident
        d.scale = _SCALES[scale]
        d.gravity = float(gravity)
        d.depth, d.T, d.ne, d.vel, d.vturb = (_capi.double_ptr(a) for a in (depth, T, ne, vel, vturb))
        if nH is not None:
            d.nH = _capi.double_ptr(nH)
        if B is not None:
            d.B, d.gamma, d.chi = (_capi.double_ptr(a) for a in (B, gamma, chi))
        if itop is not None:
            d.itop = _capi.double_ptr(itop)
            d.itop_nspect, d.itop_nrays = itop.shape
        h = _capi.handle()
        _call(L.rh_atmos_create, _capi.byref(d), _capi.byref(h))  # the arrays are alive until here
        self._h = h
        self._ndep = n

    def _free(self, h):
        _capi.lib().rh_atmos_destroy(h)

    @property
    def ndep(self):
        return self._ndep


_QUANTITIES = {"wavelength": _capi.RH_Q_WAVELENGTH, "intensity": _capi.RH_Q_INTENSITY, "J": _capi.RH_Q_J,
               "population": _capi.RH_Q_POPULATION, "population_lte": _capi.RH_Q_POPULATION_LTE,
               "ne": _capi.RH_Q_ELECTRON_DENSITY}


class Solver(_Handle):
    """One atmosphere at a time on a model: set_atmos, init, solve, synthesize, and the results.

    The order is the library's: set_atmos, then init("cold") (or "warm"), then solve; a stopped or failed solve needs
    init again. A Solver belongs to one thread at a time (a call from a second thread while one is running is a
    StateError); several Solvers on one Model run in parallel. A Solver made without an env gets a private one.
    """
    _what = "Solver"

    def __init__(self, model, env=None):
        L = _capi.lib()
        if not isinstance(model, Model):
            raise input_error(f"expected an rh.Model, got {type(model).__name__}")
        owns = env is None
        if owns:
            env = Env()
        h = _capi.handle()
        try:
            _call(L.rh_solver_create, model._handle(), _env_handle(env), _capi.byref(h))
        except BaseException:
            if owns:
                env.close()
            raise
        self._h = h
        self._model, self._env = model, env
        self._lock = threading.Lock()
        self._worker_done = None  # the Event of the last solve's worker thread (_solve_main)
        self._nactive = model.nactive

    def _free(self, h):
        _capi.lib().rh_solver_destroy(h)

    @property
    def env(self):
        return self._env

    @property
    def model(self):
        return self._model

    @contextlib.contextmanager
    def _use(self):
        """Exclusive use of the solver: a second thread gets a StateError instead of corrupting it."""
        if not self._lock.acquire(blocking=False):
            raise state_error("the solver is in use by another thread")
        if self._worker_done is not None and not self._worker_done.is_set():
            self._lock.release()  # never enter the library beside a solve that is still running (B-161)
            raise state_error("a solve of this solver is still running on its worker thread")
        try:
            yield
        finally:
            self._lock.release()

    def close(self):
        if not self._h:
            return
        with self._use():
            super().close()

    def set_atmos(self, atmosphere, keep=False):
        """Give the solver an atmosphere (the library converts a copy). keep=True keeps the departure coefficients of
        the solve that this replaces, for init("warm"): set it on every column of a chain, the warm start is a
        StateError otherwise."""
        if not isinstance(atmosphere, Atmosphere):
            raise input_error(f"expected an rh.Atmosphere, got {type(atmosphere).__name__}")
        with self._use():
            _call(_capi.lib().rh_solver_set_atmos, self._handle(), atmosphere._handle(),
                  _capi.RH_KEEP_FOR_WARM if keep else 0)

    def init(self, start="cold"):
        """The starting solution: "cold" (LTE populations, J = 0) or "warm" (the kept b of the previous solve)."""
        if start not in ("cold", "warm"):
            raise input_error(f"start must be 'cold' or 'warm', not {start!r}")
        with self._use():
            _call(_capi.lib().rh_solver_init, self._handle(),
                  _capi.RH_START_COLD if start == "cold" else _capi.RH_START_WARM)

    def solve(self, n_max_iter=None, iter_limit=None):
        """Iterate the populations to the limit; None takes solver.n_max_iter and solver.iter_limit of the options.

        Returns a SolveInfo. Not converging in the limit is not an exception: info.converged is False and a warning
        goes to the log. On the main thread a Ctrl-C stops the solve: the first press at the end of the iteration, the
        second at once, later ones only say that the solve is still running; solve() then raises KeyboardInterrupt with
        the SolveInfo as `.info` and the results of the last completed iteration as `.results`, even if the solve had
        finished in the meantime. The solver then needs init() again.
        """
        p = _capi.SolveParams()
        p.n_max_iter = 0 if n_max_iter is None else int(n_max_iter)
        p.iter_limit = 0.0 if iter_limit is None else float(iter_limit)
        if p.n_max_iter < 0 or not p.iter_limit >= 0.0:
            raise input_error("n_max_iter and iter_limit must be >= 0")
        with self._use():
            h = self._handle()
            L = _capi.lib()
            info = _capi.SolveInfo()
            err = _capi.Error()
            presses = 0
            try:
                if threading.current_thread() is threading.main_thread():
                    st, presses = self._solve_main(L, h, p, info, err)
                else:
                    st = self._solve_here(L, h, p, info, err)
            finally:
                # a stop that this call asked for ends with it (a request made by the client stays)
                if presses:
                    try:
                        self._env.clear_stop()
                    except RHError:
                        pass
            result = self._info(info)
            if presses:
                e = KeyboardInterrupt("RH solve interrupted")
                e.info = result
                e.results = self._results()
                raise e
            try:
                _capi.check(st, err)
            except RHError as e:
                e.info = result
                raise
            if result.outcome == Outcome.LIMIT:
                logging.getLogger("rh").warning("the solve did not converge in %d iterations (last change %.3g)",
                                                result.niter, result.last_change)
            return result

    @staticmethod
    def _solve_here(L, h, p, info, err):
        try:
            st = L.rh_solver_solve(h, _capi.byref(p), _capi.byref(info), _capi.byref(err))
        finally:
            _log.flush()
        _log.raise_pending()
        return st

    def _solve_main(self, L, h, p, info, err):
        """The solve on a worker thread, while the main thread waits in join() and so can take a KeyboardInterrupt.
        Returns the status and the number of Ctrl-C presses seen.

        The wait is not t.join(): up to Python 3.12, a KeyboardInterrupt inside join() of a thread that is still
        running marks it as stopped (Thread._wait_for_tstate_lock releases the lock that the running thread holds),
        so the next join() returns at once with the solve still in C (B-161). The worker sets `done` and then releases
        `finished` when the solve has returned; the main thread waits on `finished` and trusts only `done`: an
        interrupted acquire() takes no lock, and one that took it before the KeyboardInterrupt finds `done` set."""
        res = {}
        done = threading.Event()
        finished = threading.Lock()
        finished.acquire()

        def work():
            try:
                res["st"] = self._solve_here(L, h, p, info, err)
            except BaseException as e:  # a KeyboardInterrupt recorded by the log callback
                res["exc"] = e
            finally:
                done.set()
                finished.release()

        t = threading.Thread(target=work, name="rh-solve")  # not a daemon: never leave it in C
        presses = self._start_quietly(t)
        self._worker_done = done  # only once started: a start() that raised leaves no worker
        if presses:
            try:
                self._env.request_stop(now=False)
            except RHError:
                pass
        while not done.is_set():
            try:
                finished.acquire()
            except KeyboardInterrupt:
                presses += 1
                try:
                    if presses == 1:
                        self._env.request_stop(now=False)
                    elif presses == 2:
                        self._env.request_stop(now=True)
                    else:
                        print("rh: the solve is still running; waiting for it to return", file=sys.stderr)
                except RHError:
                    pass
        try:
            t.join()  # the solve has returned; only the end of the Python thread is left
        except KeyboardInterrupt:
            presses += 1
        exc = res.get("exc")
        if isinstance(exc, KeyboardInterrupt):
            presses = max(presses, 1)
        elif exc is not None:
            raise exc
        return res.get("st", _capi.RH_E_INTERNAL), presses

    @staticmethod
    def _start_quietly(t):
        """Start t with a Ctrl-C held back: a KeyboardInterrupt inside Thread.start() could leave the thread running
        in C with no stop requested, or never started (B-146). Returns the number of presses held back (0 or 1).
        Only the default handler is swapped; another handler (or SIG_IGN) stays and acts as it would."""
        if signal.getsignal(signal.SIGINT) is not signal.default_int_handler:
            t.start()
            return 0
        held = []
        signal.signal(signal.SIGINT, lambda signum, frame: held.append(signum))
        try:
            t.start()
        finally:
            signal.signal(signal.SIGINT, signal.default_int_handler)
        return 1 if held else 0

    @staticmethod
    def _info(i):
        return SolveInfo(outcome=Outcome(i.outcome), converged=bool(i.converged), niter=i.niter,
                         last_change=i.last_change, seconds=i.seconds, n_sweeps=i.n_sweeps, n_formal=i.n_formal)

    def _results(self):
        """What the solver holds after a stop, as far as the views are there: copies."""
        out = {}
        try:
            out["populations"] = [self._raw_view(_capi.RH_Q_POPULATION, i) for i in range(self._nactive)]
            out["J"] = self._raw_view(_capi.RH_Q_J)
            out["ne"] = self._raw_view(_capi.RH_Q_ELECTRON_DENSITY)
        except RHError:
            pass
        return out

    def synthesize(self, stokes=False, mu=None):
        """The final formal solutions: a Spectrum (arrays of its own). mu=None: at the model's rays, I of shape
        [nspect, nrays]. mu a non-empty 1-D sequence of cosines in (0, 1] (Q-125): at those directions, one column per
        mu, in the order given ([nspect, len(mu)]); a mu outside (0, 1] is refused by the library (InputError).
        stokes=True solves the full Stokes equations if the atmosphere has a field; Q, U, V are None when Stokes was
        not solved (also at a client mu, where the library zero-fills the buffers that Python gives it)."""
        import numpy as np
        req = _capi.SynthRequest()
        req.stokes_full = 1 if stokes else 0
        sp = _capi.Spectrum()
        if mu is not None:
            mu_a = np.ascontiguousarray(mu, dtype=np.float64)
            if mu_a.ndim != 1 or mu_a.size == 0:
                raise input_error(f"mu: expected a non-empty 1-D sequence of cosines, shape is {mu_a.shape}")
            n_mu = int(mu_a.size)
            req.mu, req.n_mu = _capi.double_ptr(mu_a), n_mu
            nspect = self._model.nspect
            bufs = {k: np.zeros((nspect, n_mu)) for k in (("I", "Q", "U", "V") if stokes else ("I",))}
            for k, b in bufs.items():  # mu_a and bufs stay referenced until after the call
                setattr(req, k, _capi.double_ptr(b))
        with self._use():
            _call(_capi.lib().rh_solver_synthesize, self._handle(), _capi.byref(req), _capi.byref(sp))
        if mu is None:
            shape = (sp.nspect, sp.nrays)
            return Spectrum(lambda_=_capi.copy_doubles(sp.lambda_, (sp.nspect,)), I=_capi.copy_doubles(sp.I, shape),
                            Q=_capi.copy_doubles(sp.Q, shape) if sp.Q else None,
                            U=_capi.copy_doubles(sp.U, shape) if sp.U else None,
                            V=_capi.copy_doubles(sp.V, shape) if sp.V else None)
        full = bool(sp.stokes)
        return Spectrum(lambda_=_capi.copy_doubles(sp.lambda_, (sp.nspect,)), I=bufs["I"],
                        Q=bufs.get("Q") if full else None, U=bufs.get("U") if full else None,
                        V=bufs.get("V") if full else None)

    def stats(self):
        """The timing and the work of the last solve (and the synthesis after it), as a dict (Q-131): niter, n_sweeps,
        n_formal (as in the SolveInfo), n_rates, n_rates_lu, n_background, background_seconds, and stages, a list of
        {name, level, count, wall, cpu} (seconds; cpu of the process, all threads; a stage of level L is inside the
        one of level L - 1, so do not add across levels), plus n_stage_dropped if the library had more stages than it
        reports. Empty (zeros, stages == []) before the first solve and after init."""
        st = _capi.SolverStats()
        with self._use():
            _call(_capi.lib().rh_solver_stats, self._handle(), _capi.byref(st))
        out = {k: getattr(st, k) for k in ("niter", "n_sweeps", "n_formal", "n_rates", "n_rates_lu", "n_background",
                                           "background_seconds", "n_stage_dropped")}
        out["stages"] = [{"name": g.name.decode("utf-8", "replace"), "level": g.level, "count": g.count,
                          "wall": g.wall, "cpu": g.cpu} for g in st.stage[:st.n_stage]]
        return out

    def _raw_view(self, q, index=0):
        """A copy of a view of the library (the caller holds the solver)."""
        a = _capi.Array()
        _call(_capi.lib().rh_solver_view, self._handle(), q, int(index), _capi.byref(a))
        return _capi.copy_doubles(a.data, a.shape[:a.ndim])

    def _view(self, q, index=0):
        with self._use():
            return self._raw_view(q, index)

    def populations(self, i=0):
        """The populations of active atom i, [nlevel, ndep] in m^-3 (after init)."""
        return self._view(_capi.RH_Q_POPULATION, i)

    def lte_populations(self, i=0):
        """The same in LTE."""
        return self._view(_capi.RH_Q_POPULATION_LTE, i)

    @property
    def J(self):
        """The mean intensity [nspect, ndep] (after init)."""
        return self._view(_capi.RH_Q_J)

    @property
    def ne(self):
        """The electron density [ndep] in m^-3 (after set_atmos)."""
        return self._view(_capi.RH_Q_ELECTRON_DENSITY)

    @property
    def wavelength(self):
        """The wavelengths of the model [nspect] in nm."""
        return self._view(_capi.RH_Q_WAVELENGTH)
