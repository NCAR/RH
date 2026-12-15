"""The log callback of the library, as one module-level ctypes callback (Q-90).

One callback object lives as long as the module; the `log_data` of an Env is an integer key into a registry that
names the logger of that Env. The library calls it from the thread of the call and from its own worker threads, with
fragments of text that need not end in a newline: the fragments of level 0 are assembled into lines in a buffer per
calling thread (a dict keyed by threading.get_ident() under a lock: a ctypes callback on a thread that Python did not
start gets a temporary thread state, so threading.local would lose the buffer between calls). A complete line goes to
the logger at INFO; levels 1 and 2 are whole texts and go to WARNING and ERROR with extra={"rh_where": tag}. A partial
line left at the end of a call is flushed by flush().

The callback catches Exception only (ctypes would just print it); a KeyboardInterrupt that arrives in it is recorded
and raised by raise_pending() after the C call returns.
"""
import itertools
import logging
import threading

from . import _capi

_lock = threading.Lock()
_registry = {}  # key -> logger
_buffers = {}  # thread ident -> (key of the env, the line in progress)
_keys = itertools.count(1)
_pending_interrupt = False

_LEVELS = {_capi.RH_LOG_WARNING: logging.WARNING, _capi.RH_LOG_ERROR: logging.ERROR}


def register(logger):
    """A key for an Env (the log_data of its descriptor); logger may be None to drop everything."""
    key = next(_keys)
    with _lock:
        _registry[key] = logger
    return key


def unregister(key):
    with _lock:
        _registry.pop(key, None)


def _emit(logger, level, text, where=None):
    if logger is not None:
        logger.log(level, text, extra=None if where is None else {"rh_where": where})


def _callback(data, level, tag, fragment):
    global _pending_interrupt
    try:
        with _lock:
            logger = _registry.get(data)
        text = fragment.decode("utf-8", "replace") if fragment is not None else ""
        if level == _capi.RH_LOG_MESSAGE:
            ident = threading.get_ident()
            with _lock:
                key, partial = _buffers.get(ident, (data, ""))
                parts = (partial + text).split("\n")
                _buffers[ident] = (data, parts[-1])
                lines = parts[:-1]
            for line in lines:
                _emit(logger, logging.INFO, line)
        else:
            _emit(logger, _LEVELS.get(level, logging.ERROR), text, tag.decode("utf-8", "replace") if tag else None)
    except KeyboardInterrupt:
        _pending_interrupt = True
    except Exception:
        pass


# The one callback object, kept alive for the life of the module
CALLBACK = _capi.LOG_FN(_callback)


def flush():
    """Send the partial lines of this thread (and of threads that Python did not start, such as the library's
    workers) as lines of their own. Called at the end of every call into the library."""
    ident = threading.get_ident()
    python = {t.ident for t in threading.enumerate()}
    with _lock:
        popped = [_buffers.pop(i) for i in [i for i in _buffers if i == ident or i not in python]]
        done = [(_registry.get(key), text) for key, text in popped if text]
    for logger, text in done:
        _emit(logger, logging.INFO, text)


def raise_pending():
    """Raise the KeyboardInterrupt that the callback saw, if any."""
    global _pending_interrupt
    if _pending_interrupt:
        _pending_interrupt = False
        raise KeyboardInterrupt
