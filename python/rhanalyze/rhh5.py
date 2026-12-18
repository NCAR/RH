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
                          "old run (keyword-final or upstream) need no h5py") from e
    return h5py


def open_h5(path):
    """path opened for reading. Without file locking (locking=False): this is a read-only analysis reader, and
    locking fails on NFS and while a run is still writing the file."""
    return import_h5py().File(path, "r", locking=False)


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


def run_config(rf):
    """The configuration of the run, from /provenance@config_toml of result.h5 (rf), as a dict; None when it is
    missing or does not parse, or when tomllib (Python 3.11) is not there."""
    try:
        import tomllib
        return tomllib.loads(text(rf["provenance"].attrs["config_toml"]))
    except Exception:
        return None


def order_molecules(ids, config):
    """The molecule IDs in the order of [species] molecules of the configuration, which is the order of
    molecules.out. An entry names a file, not an ID: it is matched by the stem of the file name (H2+.molecule is
    H2+, case ignored); at most one entry left over (an active molecule has a file of its own name, like
    co_small.molecule) is matched with at most one ID left over. Anything else (no configuration, entries
    that do not match, none or several left over): the IDs sorted by name."""
    ids = list(ids)
    try:
        stems = [os.path.splitext(os.path.basename(m["file"]))[0] for m in config["species"]["molecules"]]
    except Exception:
        return sorted(ids)
    if len(stems) != len(ids):
        return sorted(ids)
    upper = {i.upper(): i for i in ids}
    order = [upper.get(st.upper()) for st in stems]
    unmatched = [k for k, o in enumerate(order) if o is None]
    left = [i for i in ids if i not in order]
    if len(set(o for o in order if o)) != len(ids) - len(unmatched):
        return sorted(ids)
    if len(unmatched) == 1 and len(left) == 1:
        order[unmatched[0]] = left[0]
    elif unmatched:
        return sorted(ids)
    return order


def order_rays(groups, config):
    """The ray groups (open h5py groups of rays.h5, as {name: group}) in the order of the [[output.rays]] entries
    of the configuration: by the name of the entry, else by its direction (mux, muy, muz as given, compared with the
    attributes of the group). Anything that does not match one to one (ray mode with [ray], no configuration):
    sorted by name."""
    names = sorted(groups)
    try:
        entries = config["output"]["rays"]
    except Exception:
        return names
    if len(entries) != len(names):
        return names
    order = []
    for e in entries:
        hit = [n for n in names if n not in order and (
            (("name" in e) and n == e["name"].replace("/", "_")) or
            (("name" not in e) and all(k in e and abs(float(e[k]) - float(groups[n].attrs[k])) <= 1e-12
                                      for k in ("mux", "muy", "muz") if k in e) and any(k in e for k in ("mux", "muy", "muz"))))]
        if len(hit) != 1:
            return names
        order.append(hit[0])
    return order
