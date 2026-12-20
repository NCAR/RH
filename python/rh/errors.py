"""The exceptions of the bindings: one per non-OK status of the C API (rh.h)."""
from . import _capi


class RHError(Exception):
    """A call of the library failed. status is the rh_status code, where the routine that found the problem,
    message what is wrong. A failed solve has the filled-in SolveInfo as `.info`."""

    status = _capi.RH_E_INTERNAL

    def __init__(self, status=None, where="", message=""):
        if status is not None:
            self.status = status
        self.where = where
        self.message = message
        self.info = None
        super().__init__(f"{_capi.status_name(self.status)} in {where}: {message}" if where else message)


class InputError(RHError, ValueError):
    """A bad argument, option or descriptor (RH_E_INPUT); also raised by the checks of the bindings."""
    status = _capi.RH_E_INPUT


class DataError(RHError):
    """A file or data that cannot be used (RH_E_DATA)."""
    status = _capi.RH_E_DATA


class NumericError(RHError):
    """The numerics failed (RH_E_NUMERIC)."""
    status = _capi.RH_E_NUMERIC


class NoMemory(RHError, MemoryError):
    """An allocation sized by the model or the atmosphere failed (RH_E_NOMEM); small fixed ones abort (rh.h)."""
    status = _capi.RH_E_NOMEM


class Stopped(RHError):
    """A solve stopped on request with RH_STOP_NOW (RH_E_STOPPED)."""
    status = _capi.RH_E_STOPPED


class StateError(RHError):
    """The call is not allowed in the state of the object (RH_E_STATE), or the object is closed or in use."""
    status = _capi.RH_E_STATE


class InternalError(RHError):
    """A bug in the library (RH_E_INTERNAL)."""
    status = _capi.RH_E_INTERNAL


_BY_STATUS = {
    _capi.RH_E_INPUT: InputError, _capi.RH_E_DATA: DataError, _capi.RH_E_NUMERIC: NumericError,
    _capi.RH_E_TRIAL: NumericError, _capi.RH_E_NOMEM: NoMemory, _capi.RH_E_STOPPED: Stopped,
    _capi.RH_E_STATE: StateError, _capi.RH_E_INTERNAL: InternalError,
}


def from_status(status, where, message):
    """The exception for a status code (an unknown code is an InternalError)."""
    return _BY_STATUS.get(status, InternalError)(status, where, message)


def input_error(message):
    """An InputError found by the bindings themselves."""
    return InputError(_capi.RH_E_INPUT, "rh", message)


def state_error(message):
    return StateError(_capi.RH_E_STATE, "rh", message)
