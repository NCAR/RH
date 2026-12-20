"""The loader callbacks of the library, as module-level ctypes callbacks (Q-146).

The library opens no file: it asks the loader of the env for the bytes of a name (the files that the options name),
and releases them when it has parsed them. An Env installs one callback pair for its life; the `user` pointer of the
pair is an integer key into a registry that names the Python callable of that Env, as the log does (_log.py). The
callable takes the name (str) and returns the bytes (bytes or any buffer); it raises OSError (FileNotFoundError for a
name that does not exist) to say the load failed: the library reports the errno as it does for a missing file.

The bytes handed to the library are kept alive in a table from the address to the object until the library releases
them. The callback may be called from the thread of the call only (the library loads while it builds), with the GIL held.
"""
import errno
import itertools
import threading

from . import _capi

_lock = threading.Lock()
_registry = {}  # key -> loader callable
_held = {}  # address of the bytes given to the library -> the bytes
_keys = itertools.count(1)
_pending_interrupt = False


def file_loader(name):
    """The default loader: the bytes of the file `name`, relative to the working directory."""
    with open(name, "rb") as f:
        return f.read()


def register(loader):
    key = next(_keys)
    with _lock:
        _registry[key] = loader
    return key


def unregister(key):
    with _lock:
        _registry.pop(key, None)


def _load(user, name, data, size):
    global _pending_interrupt
    try:
        with _lock:
            loader = _registry.get(user)
        if loader is None:
            return errno.ENOSYS
        got = loader(name.decode("utf-8", "surrogateescape"))
        if isinstance(got, str):
            return errno.EINVAL
        b = bytes(got)
        addr = _capi.C.cast(_capi.C.c_char_p(b), _capi.C.c_void_p).value or 0
        with _lock:
            _held[addr] = b  # (one object per address: the library releases each load once)
        data[0] = addr
        size[0] = len(b)
        return 0
    except KeyboardInterrupt:
        _pending_interrupt = True
        return errno.EINTR
    except OSError as e:
        return e.errno or errno.EIO
    except Exception:
        return errno.EIO


def _release(user, data, size):
    with _lock:
        _held.pop(data or 0, None)


# The one pair of callback objects, kept alive for the life of the module
LOAD = _capi.LOAD_FN(_load)
RELEASE = _capi.RELEASE_FN(_release)


def raise_pending():
    """Raise the KeyboardInterrupt that the callback saw, if any."""
    global _pending_interrupt
    if _pending_interrupt:
        _pending_interrupt = False
        raise KeyboardInterrupt
