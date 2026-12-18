"""Comparison by value of two HDF5 output files of RH (Q-100: a TOML run writes no XDR files, so
the e2e tests that compared the spectrum.out, J.dat ... of two runs byte for byte compare the
result.h5, state.h5, rays.h5 of the two runs here).

diff(a, b, ignore=("provenance",)) -> list of str: the datasets (and attributes of the root and
of each group) that differ; empty when the two files hold the same values. The groups named in
ignore (by their path from the root, or the first component) are not compared: /provenance has
the time and the host of the run. Needs h5py and numpy."""


def _datasets(f, ignore):
    import h5py
    out = {}

    def visit(name, obj):
        if name.split("/")[0] in ignore or name in ignore:
            return
        if isinstance(obj, h5py.Dataset):
            out[name] = obj[()]
    f.visititems(visit)
    return out


def diff(a, b, ignore=("provenance",)):
    import h5py
    import numpy as np
    problems = []
    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        da, db = _datasets(fa, ignore), _datasets(fb, ignore)
        for k in sorted(set(da) ^ set(db)):
            problems.append("%s only in %s" % (k, "the first file" if k in da else "the second file"))
        for k in sorted(set(da) & set(db)):
            x, y = np.asarray(da[k]), np.asarray(db[k])
            if x.shape != y.shape:
                problems.append("%s: shapes %s and %s" % (k, x.shape, y.shape))
            elif x.dtype.kind in "fc":
                if not np.array_equal(x, y, equal_nan=True):
                    problems.append("%s: %d values differ" % (k, int(np.sum(~((x == y) | (np.isnan(x) & np.isnan(y)))))))
            elif not np.array_equal(x, y):
                problems.append("%s: the values differ" % k)
    return problems


def same(a, b, ignore=("provenance",)):
    """True when both files exist and diff() finds nothing."""
    import os
    return os.path.exists(a) and os.path.exists(b) and not diff(a, b, ignore)


def diff_group(a, ga, b, gb, root=True):
    """The datasets under group ga of file a that differ from those under group gb of file b (their
    names relative to the group); root: the datasets at the root of both files (the wavelengths, the
    depths: what the groups of rays.h5 share) are compared too."""
    import h5py
    import numpy as np
    problems = []

    def collect(f, g):
        out = {}

        def visit(name, obj):
            if isinstance(obj, h5py.Dataset):
                if name.startswith(g + "/"):
                    out[name[len(g) + 1:]] = obj[()]
                elif root and "/" not in name:
                    out["/" + name] = obj[()]
        f.visititems(visit)
        return out

    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        da, db = collect(fa, ga), collect(fb, gb)
    for k in sorted(set(da) ^ set(db)):
        problems.append("%s only in %s" % (k, "the first" if k in da else "the second"))
    for k in sorted(set(da) & set(db)):
        x, y = np.asarray(da[k]), np.asarray(db[k])
        same = x.shape == y.shape and (np.array_equal(x, y, equal_nan=True) if x.dtype.kind in "fc" else np.array_equal(x, y))
        if not same:
            problems.append("%s differs" % k)
    return problems


def segments(path):
    """The segments of the run (Q-113) of an HDF5 output: (count, rows, exact), rows being the tab-separated fields of each
    line of /provenance/segments@table after the header line (first_iteration, last_iteration, threads, ..., start)."""
    import h5py
    with h5py.File(path, "r") as f:
        text = f["provenance/segments"].attrs["table"].decode()
        exact = int(f["provenance/run"].attrs["exact"])
        n = int(f["provenance/segments"].attrs["count"])
    return n, [line.split("\t") for line in text.strip().split("\n")[1:]], exact
