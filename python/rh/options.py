"""Options: a TOML document in memory (docs/CONFIG.md), through rh_options_create / _set / _load_toml.

There is no read-back: the C API has no getter. The literal of a value is made by toml_literal(); the document and
the keys are checked by the library (InputError).
"""
import math
import numbers
import os
import re
import sys

from . import _capi
from .errors import StateError, input_error, state_error  # noqa: F401  (StateError for the docs)

_BARE_KEY = re.compile(r"[A-Za-z0-9_-]+\Z")
_ESCAPES = {"\\": "\\\\", '"': '\\"', "\b": "\\b", "\t": "\\t", "\n": "\\n", "\f": "\\f", "\r": "\\r"}


def _string(s):
    out = []
    for ch in s:
        if ch in _ESCAPES:
            out.append(_ESCAPES[ch])
        elif ord(ch) < 0x20 or ord(ch) == 0x7F:
            out.append("\\u%04X" % ord(ch))
        else:
            out.append(ch)
    return '"' + "".join(out) + '"'


def _key(k):
    if not isinstance(k, str):
        raise TypeError(f"a TOML key must be a str, not {type(k).__name__}")
    return k if _BARE_KEY.match(k) else _string(k)


def toml_literal(value):
    """The TOML literal of a Python value, as rh_options_set takes it.

    bool (and numpy bool) gives true/false; integers give their digits; floats give repr, with nan, inf and -inf as
    TOML has them (numpy scalars go through int() and float(): repr(np.float64(1.0)) is not a TOML value); str gives
    a basic string; os.PathLike gives the string of its path; list, tuple and numpy arrays give arrays, dict an inline
    table (keys quoted unless bare). Anything else is a TypeError.
    """
    np = sys.modules.get("numpy")
    if isinstance(value, bool) or (np is not None and isinstance(value, np.bool_)):
        return "true" if value else "false"
    if isinstance(value, numbers.Integral):
        return str(int(value))
    if isinstance(value, numbers.Real):
        x = float(value)
        if math.isnan(x):
            return "nan"
        if math.isinf(x):
            return "inf" if x > 0 else "-inf"
        return repr(x)
    if isinstance(value, str):
        return _string(value)
    if isinstance(value, os.PathLike):
        return _string(os.fspath(value))
    if np is not None and isinstance(value, np.ndarray):
        return toml_literal(value.tolist())
    if isinstance(value, (list, tuple)):
        return "[" + ", ".join(toml_literal(v) for v in value) + "]"
    if isinstance(value, dict):
        if not value:
            return "{}"
        return "{ " + ", ".join(f"{_key(k)} = {toml_literal(v)}" for k, v in value.items()) + " }"
    raise TypeError(f"cannot make a TOML value of a {type(value).__name__}")


class Options:
    """A configuration: empty (every key at its default), or from a TOML document.

    opt = Options.from_file("run.toml"); opt["solver.iter_limit"] = 1e-3

    Relative file names inside the options are resolved by the library against the working directory of the
    process, not against the folder of the file that was read.
    """

    def __init__(self):
        self._h = None
        L = _capi.lib()
        h, err = _capi.handle(), _capi.Error()
        _capi.check(L.rh_options_create(_capi.byref(h), _capi.byref(err)), err)
        self._h = h

    @classmethod
    def from_toml(cls, text):
        o = cls()
        o.load_toml(text)
        return o

    @classmethod
    def from_file(cls, path):
        with open(path, encoding="utf-8") as f:
            return cls.from_toml(f.read())

    def _handle(self):
        if not self._h:
            raise state_error("the Options object is closed")
        return self._h

    def load_toml(self, text):
        """Merge a TOML document: its keys replace those that are set."""
        b = text.encode("utf-8") if isinstance(text, str) else bytes(text)
        err = _capi.Error()
        _capi.check(_capi.lib().rh_options_load_toml(self._handle(), b, len(b), _capi.byref(err)), err)

    def __setitem__(self, key, value):
        if not isinstance(key, str):
            raise input_error(f"an option key is a str, not {type(key).__name__}")
        try:
            lit = toml_literal(value)
        except TypeError as e:
            raise input_error(f"option {key}: {e}") from e
        err = _capi.Error()
        _capi.check(_capi.lib().rh_options_set(self._handle(), key.encode("utf-8"), lit.encode("utf-8"),
                                               _capi.byref(err)), err)

    def close(self):
        h, self._h = self._h, None
        if h:
            _capi.lib().rh_options_destroy(h)

    @property
    def closed(self):
        return not self._h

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
