"""The HDF5 outputs of a run as the e2e tests read them (Q-122).

rh writes result.h5, state.h5, diagnostics.h5 and rays.h5 (docs/OUTPUT.md); the tests that read the XDR files of a
keyword run (rhtest.output: J.dat, pops.CA.out, spectrum.out ...) read them here instead, by the same names: each
reader has the form and the order of the one of rhtest.output that it replaces. Needs numpy and h5py; a test
that imports this module ends with status 77 (skipped, as ctest has it) where they are missing.

    J(d), Jgas(d)             flat lists, wavelength the slowest index (state/radiation/J, Jgas)
    pops_array(d, ID)         (Nlevel, Nspace, flat list [level][depth]) of state/atoms/<ID>/n (read_pops_array)
    pops(d, ID)               the flat list (read_pops); lte=True: the LTE populations, state/atoms/<ID>/nstar
    spectrum(d, nrays)        (lambda, rows of nrays values), 1-D (read_spectrum)
    stokes_spectrum(d, nrays) (lambda, [I, Q, U, V] as rows) (read_stokes_spectrum)
    array(d, key)             one dataset of the schema, as an ndarray; keys(d) all of them
    same_outputs(d, e, names) the outputs that the XDR file names stand for are equal to the bit, as same_file
                              said of the files; diff_outputs() says what differs
    same_run(d, e)            result.h5 and state.h5 (and the others the two directories have) hold the same values
"""
import os
import sys

try:
    import numpy as np
    import h5py  # noqa: F401
except ImportError:
    print("skipped: numpy and h5py are needed to read the HDF5 outputs")
    sys.exit(77)

from . import h5cmp
from .quantities import read_h5_run

_cache = {}


def read(d):
    """{key: Quantity} of the HDF5 files in the run directory d (quantities.read_h5_run); read again when a file changed."""
    stamp = tuple((f, os.stat(os.path.join(d, f)).st_mtime_ns, os.stat(os.path.join(d, f)).st_size)
                  for f in sorted(os.listdir(d)) if f.endswith(".h5"))
    hit = _cache.get(os.path.abspath(d))
    if hit is None or hit[0] != stamp:
        hit = _cache[os.path.abspath(d)] = (stamp, read_h5_run(d)[0])
    return hit[1]


def keys(d):
    return sorted(read(d))


def array(d, key):
    """The dataset key (e.g. "state/radiation/J") of the run in d as an ndarray; a missing one ends the test."""
    q = read(d)
    if key not in q:
        sys.exit(f"{d}: no {key} in its HDF5 files ({', '.join(sorted(f for f in os.listdir(d) if f.endswith('.h5'))) or 'none'})")
    return q[key].data


def has(d, key):
    return key in read(d)


def J(d):
    return array(d, "state/radiation/J").ravel().tolist()


def Jgas(d):
    return array(d, "state/radiation/Jgas").ravel().tolist()


def pops_array(d, ID, lte=False):
    a = array(d, f"state/atoms/{ID}/{'nstar' if lte else 'n'}")
    return a.shape[0], int(np.prod(a.shape[1:])), a.ravel().tolist()


def pops(d, ID, lte=False):
    return pops_array(d, ID, lte)[2]


def spectrum(d, nrays):
    lam = array(d, "result/lambda") if has(d, "result/lambda") else array(d, "result/lambda_air")
    I = array(d, "result/spectrum/I").reshape(len(lam), nrays)
    return lam.tolist(), I.tolist()


def stokes_spectrum(d, nrays):
    lam = array(d, "result/lambda") if has(d, "result/lambda") else array(d, "result/lambda_air")
    return lam.tolist(), [array(d, f"result/spectrum/{s}").reshape(len(lam), nrays).tolist() for s in "IQUV"]


def _prefixes(name):
    """The keys (exact, or ending in "/" for a group) that the XDR file name of a keyword run stands for."""
    b = os.path.basename(name)
    if b == "spectrum.out":
        return ["result/lambda", "result/lambda_air", "result/spectrum/"]
    if b == "flux.out":
        return ["result/spectrum/flux"]
    if b == "J.dat":
        return ["state/radiation/J"]
    if b == "Jgas.dat":
        return ["state/radiation/Jgas"]
    if b == "J20.out":
        return ["state/radiation/J20"]
    if b in ("atmos.out", "geometry.out", "input.out"):
        return ["result/atmosphere/", "result/rays/", "result/depth", "result/x", "result/y", "result/z"]
    if b == "molecules.out":
        return ["state/molecules/"]
    if b.startswith("pops.") and b.endswith(".out"):
        ID = b[5:-4]
        return [f"state/atoms/{ID}/n", f"state/atoms/{ID}/nstar"]
    if b.startswith("pops_mol.") and b.endswith(".out"):
        ID = b[9:-4]
        return [f"state/molecules/{ID}/nv", f"state/molecules/{ID}/nvstar"]
    if b.startswith("radrate.") and b.endswith(".out"):
        ID = b[8:-4]
        return [f"state/atoms/{ID}/Rij", f"state/atoms/{ID}/Rji"]
    if b == "opacity.out":
        return ["diagnostics/opacity/"]
    if b.startswith("collrate.") or b.startswith("damping."):
        ID = b.split(".")[1]
        return [f"diagnostics/atoms/{ID}/"]
    if b == "metals.out":
        return ["diagnostics/passive_atoms/"]
    if b.startswith("atom.") and b.endswith(".out"):
        return [f"state/atoms/{b[5:-4]}/"]
    raise KeyError(f"no HDF5 quantity is known for the XDR file name {name}")


def diff_outputs(d, e, names):
    """The problems (list of str) of comparing the outputs that the XDR file names stand for in the run directories
    d and e, bit for bit; none found means they are equal. A name that has no dataset in either is a problem too."""
    qd, qe = read(d), read(e)
    out = []
    for n in names:
        keys_ = [k for k in sorted(set(qd) | set(qe))
                 if any(k == p or (p.endswith("/") and k.startswith(p)) for p in _prefixes(n))]
        if not keys_:
            out.append(f"{n}: no datasets in either run")
        for k in keys_:
            if k not in qd or k not in qe:
                out.append(f"{n}: {k} only in the {'first' if k in qd else 'second'} run")
            elif qd[k].data.shape != qe[k].data.shape or not np.array_equal(qd[k].data, qe[k].data, equal_nan=True):
                out.append(f"{n}: {k} differs")
    return out


def same_outputs(d, e, names):
    return not diff_outputs(d, e, names)


def same_run(d, e, files=("result.h5", "state.h5")):
    """The HDF5 files of files that d and e both have hold the same values (h5cmp.diff, /provenance ignored); at least one."""
    both = [f for f in files if os.path.isfile(os.path.join(d, f)) and os.path.isfile(os.path.join(e, f))]
    return bool(both) and all(not h5cmp.diff(os.path.join(d, f), os.path.join(e, f)) for f in both)


def ray(d, name=None):
    """I, Q, U, V of the one ray group of rays.h5 in d (or the group name), each as a flat list with the wavelength the
    slowest index (read_solveray); a missing file or group ends the test."""
    path = os.path.join(d, "rays.h5")
    if not os.path.isfile(path):
        sys.exit(f"{d}: no rays.h5")
    with h5py.File(path, "r") as f:
        groups = [k for k in f if isinstance(f[k], h5py.Group) and "I" in f[k]]
        if name is None:
            if len(groups) != 1:
                sys.exit(f"{path}: {len(groups)} ray groups ({', '.join(groups)}), one expected")
            name = groups[0]
        return [np.asarray(f[name][s]).ravel().tolist() for s in "IQUV"]
