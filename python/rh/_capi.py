"""The ctypes layer of the Python bindings (Q-90): the public C API of librh (include/rh/rh.h) and nothing else.

Nothing outside this module imports ctypes. It holds the nine structs of the header (field by field; the layout is
checked against the C compiler by tests/python/test_layout.py), the status codes and enumerations, the types of the two
callbacks, the 25 prototypes, and the lookup of the shared library. The library is loaded on the first call of lib(),
not on import, so that the structs can be used (and tested) without it.

CDLL is used, never PyDLL: the GIL is released during a call, which the library's own threads need (their log
callbacks take it).
"""
import ctypes as C
import ctypes.util
import os
import sys

# --- Status codes, enumerations and constants (rh.h) ----------------------------------------------------------------

RH_OK, RH_E_INPUT, RH_E_DATA, RH_E_NUMERIC, RH_E_TRIAL, RH_E_NOMEM, RH_E_STOPPED, RH_E_STATE, RH_E_INTERNAL = range(9)
STATUS_NAMES = {
    RH_OK: "RH_OK", RH_E_INPUT: "RH_E_INPUT", RH_E_DATA: "RH_E_DATA", RH_E_NUMERIC: "RH_E_NUMERIC",
    RH_E_TRIAL: "RH_E_TRIAL", RH_E_NOMEM: "RH_E_NOMEM", RH_E_STOPPED: "RH_E_STOPPED", RH_E_STATE: "RH_E_STATE",
    RH_E_INTERNAL: "RH_E_INTERNAL",
}

# rh_stop_point (the second argument of the poll) and rh_stop_request
RH_STOP_BOUNDARY, RH_STOP_BETWEEN_G, RH_STOP_IN_SWEEP = range(3)
RH_RUN, RH_STOP_AT_BOUNDARY, RH_STOP_NOW = range(3)

RH_LOG_MESSAGE, RH_LOG_WARNING, RH_LOG_ERROR = 0, 1, 2

RH_MODEL_MOVING = 1
RH_MODEL_POLARIZED = 2

RH_SCALE_COLUMN_MASS, RH_SCALE_TAU500, RH_SCALE_HEIGHT = 1, 2, 3
RH_ID_SIZE = 200

RH_KEEP_FOR_WARM = 1

RH_START_COLD, RH_START_WARM = 0, 1
RH_STAGE_NAME_LENGTH = 64
RH_STATS_MAX_STAGES = 32

(RH_OUTCOME_NOT_RUN, RH_OUTCOME_CONVERGED, RH_OUTCOME_LIMIT, RH_OUTCOME_STOPPED, RH_OUTCOME_FAILED) = range(5)

(RH_Q_WAVELENGTH, RH_Q_INTENSITY, RH_Q_STOKES_Q, RH_Q_STOKES_U, RH_Q_STOKES_V, RH_Q_J, RH_Q_POPULATION,
 RH_Q_POPULATION_LTE, RH_Q_ELECTRON_DENSITY) = range(9)

# --- Callback types: void log(void *data, int level, const char *tag, const char *fragment); the poll is declared for
# the layout of rh_env_desc, the bindings never install one (Ctrl-C goes through rh_env_request_stop) -----------------

LOG_FN = C.CFUNCTYPE(None, C.c_void_p, C.c_int, C.c_char_p, C.c_char_p)
STOP_POLL = C.CFUNCTYPE(C.c_int, C.c_void_p, C.c_int)
# int load(void *user, const char *name, const void **data, size_t *size) and void release(void *user, const void *data,
# size_t size) of the loader (Q-146)
LOAD_FN = C.CFUNCTYPE(C.c_int, C.c_void_p, C.c_char_p, C.POINTER(C.c_void_p), C.POINTER(C.c_size_t))
RELEASE_FN = C.CFUNCTYPE(None, C.c_void_p, C.c_void_p, C.c_size_t)
# int write(void *user, const void *buf, size_t n) and int read(void *user, void *buf, size_t n) of the checkpoint (Q-112):
# declared for the prototypes, the bindings do not use them yet
CK_WRITE_FN = C.CFUNCTYPE(C.c_int, C.c_void_p, C.c_void_p, C.c_size_t)
CK_READ_FN = C.CFUNCTYPE(C.c_int, C.c_void_p, C.c_void_p, C.c_size_t)

# --- The structs. Every descriptor starts with its size, which the constructor sets to sizeof ------------------------

_dp = C.POINTER(C.c_double)


class _Sized(C.Structure):
    """A struct whose first member is `size`, set to the size of the struct by the constructor."""

    def __init__(self, *args, **kw):
        super().__init__(*args, **kw)
        self.size = C.sizeof(type(self))


class Error(C.Structure):  # rh_error
    _fields_ = [("code", C.c_int), ("where", C.c_char * 64), ("message", C.c_char * 960)]


class EnvDesc(_Sized):  # rh_env_desc
    _fields_ = [("size", C.c_size_t), ("nthreads", C.c_int), ("log", LOG_FN), ("log_data", C.c_void_p),
                ("stop", STOP_POLL), ("stop_data", C.c_void_p)]


class ModelInfo(_Sized):  # rh_model_info
    _fields_ = [("size", C.c_size_t), ("nspect", C.c_int), ("nrays", C.c_int), ("nactive", C.c_int),
                ("flags", C.c_uint), ("mu", _dp), ("wmu", _dp)]


class AtmosDesc(_Sized):  # rh_atmos_desc
    _fields_ = [("size", C.c_size_t), ("ndep", C.c_int), ("id", C.c_char * RH_ID_SIZE), ("scale", C.c_int),
                ("depth", _dp), ("gravity", C.c_double), ("T", _dp), ("ne", _dp), ("vel", _dp), ("vturb", _dp),
                ("nH", _dp), ("B", _dp), ("gamma", _dp), ("chi", _dp), ("itop", _dp),
                ("itop_nspect", C.c_int), ("itop_nrays", C.c_int)]


class SolveParams(_Sized):  # rh_solve_params
    _fields_ = [("size", C.c_size_t), ("n_max_iter", C.c_int), ("iter_limit", C.c_double)]


class SolveInfo(_Sized):  # rh_solve_info
    _fields_ = [("size", C.c_size_t), ("outcome", C.c_int), ("converged", C.c_int), ("niter", C.c_int),
                ("last_change", C.c_double), ("seconds", C.c_double), ("n_sweeps", C.c_long),
                ("n_formal", C.c_long)]


class StageTime(C.Structure):  # rh_stage_time
    _fields_ = [("name", C.c_char * RH_STAGE_NAME_LENGTH), ("level", C.c_int), ("count", C.c_long),
                ("wall", C.c_double), ("cpu", C.c_double)]


class SolverStats(_Sized):  # rh_solve_stats
    _fields_ = [("size", C.c_size_t), ("n_stage", C.c_int), ("n_stage_dropped", C.c_int), ("niter", C.c_int),
                ("n_sweeps", C.c_long), ("n_formal", C.c_long), ("n_rates", C.c_long), ("n_rates_lu", C.c_long),
                ("n_background", C.c_long), ("background_seconds", C.c_double),
                ("stage", StageTime * RH_STATS_MAX_STAGES)]


class SynthRequest(_Sized):  # rh_synth_request
    _fields_ = [("size", C.c_size_t), ("stokes_full", C.c_int), ("mu", _dp), ("n_mu", C.c_int), ("I", _dp),
                ("Q", _dp), ("U", _dp), ("V", _dp)]


class Spectrum(_Sized):  # rh_spectrum; `lambda` is a Python keyword
    _fields_ = [("size", C.c_size_t), ("nspect", C.c_int), ("nrays", C.c_int), ("lambda_", _dp), ("I", _dp),
                ("Q", _dp), ("U", _dp), ("V", _dp), ("stokes", C.c_int)]


class Array(C.Structure):  # rh_array: size is filled by the library
    _fields_ = [("size", C.c_size_t), ("data", _dp), ("ndim", C.c_int), ("shape", C.c_size_t * 2)]


# C struct name -> class, for the layout test; the C member `lambda` is `lambda_` here
STRUCTS = {"rh_error": Error, "rh_env_desc": EnvDesc, "rh_model_info": ModelInfo, "rh_atmos_desc": AtmosDesc,
           "rh_solve_params": SolveParams, "rh_solve_info": SolveInfo, "rh_synth_request": SynthRequest,
           "rh_spectrum": Spectrum, "rh_array": Array, "rh_stage_time": StageTime, "rh_solve_stats": SolverStats}
RENAMED_MEMBERS = {("rh_spectrum", "lambda"): "lambda_"}

# --- The library ----------------------------------------------------------------------------------------------------

_SONAMES = ("librh.3.dylib",) if sys.platform == "darwin" else ("librh.so.3",)
_lib = None


def _open():
    """Find and open librh: RH_LIBRARY (a path), then the dlopen search path, then ctypes.util.find_library."""
    tried = []
    path = os.environ.get("RH_LIBRARY")
    if path:
        try:
            return C.CDLL(path)
        except OSError as e:
            tried.append(f"RH_LIBRARY={path}: {e}")
    else:
        tried.append("RH_LIBRARY is not set")
    for name in _SONAMES:
        try:
            return C.CDLL(name)
        except OSError as e:
            tried.append(f"{name} on the dynamic linker's search path: {e}")
    found = C.util.find_library("rh")
    if found:
        try:
            return C.CDLL(found)
        except OSError as e:
            tried.append(f"{found} (ctypes.util.find_library('rh')): {e}")
    else:
        tried.append("ctypes.util.find_library('rh') found nothing")
    raise OSError("cannot load the RH library (librh); tried:\n  " + "\n  ".join(tried))


def _prototypes(L):
    vp, pvp, pe = C.c_void_p, C.POINTER(C.c_void_p), C.POINTER(Error)

    def d(name, res, *args):
        f = getattr(L, name)
        f.restype = res
        f.argtypes = list(args)

    d("rh_status_name", C.c_char_p, C.c_int)
    d("rh_version", C.c_int)
    d("rh_version_string", C.c_char_p)
    d("rh_env_create", C.c_int, C.POINTER(EnvDesc), pvp, pe)
    d("rh_env_release", None, vp)
    d("rh_env_request_stop", C.c_int, vp, C.c_int)
    d("rh_env_clear_stop", C.c_int, vp)
    d("rh_env_set_loader", C.c_int, vp, LOAD_FN, RELEASE_FN, vp)
    d("rh_options_create", C.c_int, pvp, pe)
    d("rh_options_destroy", None, vp)
    d("rh_options_set", C.c_int, vp, C.c_char_p, C.c_char_p, pe)
    d("rh_options_load_toml", C.c_int, vp, C.c_char_p, C.c_size_t, pe)
    d("rh_tables_create_from_files", C.c_int, vp, vp, pvp, pe)
    d("rh_tables_release", None, vp)
    d("rh_model_create", C.c_int, vp, vp, vp, C.c_uint, pvp, pe)
    d("rh_model_release", None, vp)
    d("rh_model_info_get", C.c_int, vp, C.POINTER(ModelInfo), pe)
    d("rh_atmos_create", C.c_int, C.POINTER(AtmosDesc), pvp, pe)
    d("rh_atmos_destroy", None, vp)
    d("rh_solver_create", C.c_int, vp, vp, pvp, pe)
    d("rh_solver_destroy", None, vp)
    d("rh_solver_set_atmos", C.c_int, vp, vp, C.c_uint, pe)
    d("rh_solver_init", C.c_int, vp, C.c_int, pe)
    d("rh_solver_solve", C.c_int, vp, C.POINTER(SolveParams), C.POINTER(SolveInfo), pe)
    d("rh_solver_stats", C.c_int, vp, C.POINTER(SolverStats), pe)
    d("rh_solver_synthesize", C.c_int, vp, C.POINTER(SynthRequest), C.POINTER(Spectrum), pe)
    d("rh_solver_view", C.c_int, vp, C.c_int, C.c_int, C.POINTER(Array), pe)
    d("rh_solver_save", C.c_int, vp, C.c_int, CK_WRITE_FN, vp, pe)
    d("rh_solver_restore", C.c_int, vp, CK_READ_FN, vp, pe)


FUNCTIONS = (
    "rh_status_name rh_version rh_version_string rh_env_create rh_env_release rh_env_request_stop rh_env_clear_stop rh_env_set_loader rh_options_create "
    "rh_options_destroy rh_options_set rh_options_load_toml rh_tables_create_from_files rh_tables_release "
    "rh_model_create rh_model_release rh_model_info_get rh_atmos_create rh_atmos_destroy rh_solver_create "
    "rh_solver_destroy rh_solver_set_atmos rh_solver_init rh_solver_solve rh_solver_stats rh_solver_synthesize rh_solver_view rh_solver_save rh_solver_restore"
).split()


def lib():
    """The loaded library with the prototypes of its 29 functions set (loaded once, on first use)."""
    global _lib
    if _lib is None:
        L = _open()
        _prototypes(L)
        _lib = L
    return _lib


def status_name(status):
    return STATUS_NAMES.get(status, "RH_E_UNKNOWN")


def check(status, err):
    """Raise the exception of rh.errors for a status other than RH_OK, from the record the call filled in."""
    if status != RH_OK:
        from . import errors  # errors imports this module: late
        raise errors.from_status(status, err.where.decode(errors="replace"), err.message.decode(errors="replace"))


# --- Helpers, so that nothing else needs ctypes ---------------------------------------------------------------------

byref = C.byref


def handle():
    """A NULL out-parameter for an opaque handle."""
    return C.c_void_p()


def double_ptr(a):
    """The pointer to the data of a C-contiguous float64 numpy array (the array must outlive the call)."""
    return a.ctypes.data_as(_dp)


def copy_doubles(ptr, shape):
    """A fresh numpy array (own memory, writable) with the values at a library view."""
    import numpy as np
    n = 1
    for s in shape:
        n *= int(s)
    if n == 0 or not ptr:
        return np.empty(tuple(int(s) for s in shape))
    return np.ctypeslib.as_array(ptr, shape=(n,)).reshape(tuple(int(s) for s in shape)).copy()
