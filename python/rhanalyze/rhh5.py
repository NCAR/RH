"""
Helpers of the HDF5 path of rhanalyze (Q-101): the files result.h5, state.h5,
diagnostics.h5 and rays.h5 of docs/OUTPUT.md.

h5py is imported here, when the first file is opened, and nowhere else: the
XDR path of rhanalyze needs no h5py.

Axis order. The XDR readers reshape the C-order records of the files with
order='F', so an array of rhanalyze has the axes of the HDF5 dataset in
reverse order: [Nx, Nz] where the file has (z, x), [Nspect, ...] reversed to
[..., Nspect], and so on. rev() is that reversal; it is a view.
"""
import os

import numpy as np


def import_h5py():
    """The h5py module; ImportError naming h5py when it is not installed."""
    try:
        import h5py
    except ImportError as e:
        raise ImportError("rhanalyze reads the HDF5 files of a run (result.h5, ...) with h5py, "
                          "which is not installed (pip install h5py); the XDR files of a "
                          "keyword-file run need no h5py") from e
    return h5py


def open_h5(path):
    """path opened for reading."""
    return import_h5py().File(path, "r")


def text(x):
    """A string (an attribute or a scalar dataset: str, bytes, numpy bytes), trimmed."""
    if isinstance(x, np.ndarray):
        x = x[()] if x.shape == () else x.item()
    if isinstance(x, bytes):          # (numpy bytes are bytes)
        x = x.decode("utf-8")
    return str(x).strip()


def strings(ds):
    """A list of trimmed str from a dataset of strings: a char array (N, strlen) as the files have them,
    or a 1-D array of strings."""
    a = np.asarray(ds[()])
    if a.dtype.kind == "S" and a.ndim == 2:
        a = np.ascontiguousarray(a).view("S%d" % a.shape[1]).reshape(a.shape[0])
    return [text(s) for s in a.reshape(-1)]


def rev(ds):
    """The dataset (or array) with its axes in reverse order, as the XDR readers give it (a view)."""
    return np.asarray(ds[()]).T


def ints(ds):
    """An int dataset as int64, the dtype that the XDR readers give (np.array(..., dtype='int'))."""
    return np.asarray(ds[()]).astype(np.int64)


def get(group, name, default=None):
    """group[name] or default (a dataset of length 0 is not written)."""
    return group[name] if name in group else default


def attr_int(obj, name):
    return int(obj.attrs[name])


def attr_float(obj, name):
    return float(obj.attrs[name])


def space_shape(geometry):
    """The shape of a quantity in space in rhanalyze order: [Ndep], [Nx, Nz] or [Nx, Ny, Nz]."""
    if geometry.type == "ONE_D_PLANE":
        return (geometry.Ndep,)
    if geometry.type == "TWO_D_PLANE":
        return (geometry.Nx, geometry.Nz)
    if geometry.type == "THREE_D_PLANE":
        return (geometry.Nx, geometry.Ny, geometry.Nz)
    raise ValueError("unknown geometry type: " + repr(geometry.type))


def tree(obj):
    """A group as nested dicts: its attributes (as python values), its subgroups (dicts) and its
    datasets (numpy arrays, or str for string datasets)."""
    h5py = import_h5py()
    out = {k: value(v) for k, v in obj.attrs.items()}
    for k, v in obj.items():
        if isinstance(v, h5py.Group):
            out[k] = tree(v)
        else:
            out[k] = value(v[()])
    return out


def value(v):
    """An attribute or dataset value as a python value: str for strings, int, float, bool, numpy arrays."""
    if isinstance(v, (bytes, str)):
        return text(v)
    if isinstance(v, np.ndarray):
        if v.dtype.kind in "SU":
            return [text(s) for s in v.reshape(-1)] if v.ndim else text(v)
        return v if v.ndim else v.item()
    if isinstance(v, np.generic):
        return v.item()
    return v


def file_path(rhdir, name):
    """<rhdir>/<name>; None for None or "none" (a file that the run did not write by choice)."""
    if name is None or name == "none":
        return None
    return os.path.join(rhdir, name)
