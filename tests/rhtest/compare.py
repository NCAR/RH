"""Comparison of two spectrum.out files (what tests/compare_spectra.py
prints and returns, without numpy)."""
import fnmatch
import math
import os
import struct

from . import output, scratch


def _differing_bytes(a, b):
    n, step = 0, 1 << 16
    for i in range(0, len(a), step):
        x, y = a[i:i + step], b[i:i + step]
        if x != y:
            n += sum(u != v for u, v in zip(x, y))
    return n


def _read_spectrum(path, stokes=None):
    """output.read_spectrum_file(path), or, when path (a spectrum.out) is not there and its directory has a
    result.h5 (a TOML run, Q-100), the spectrum of that file in the same form: (None, lambda, arrays, Nspect)
    with the wavelengths in air as the XDR file has them when the run asked for them, I and, with a polarized
    run, Q, U and V flat with the wavelength as the slowest index."""
    h5 = os.path.join(os.path.dirname(path), "result.h5")
    if os.path.exists(path) or not os.path.exists(h5):
        return output.read_spectrum_file(path, stokes)
    import array

    import h5py
    with h5py.File(h5, "r") as f:
        lam = f["lambda_air"][()] if "lambda_air" in f else f["lambda"][()]
        arrays = {}
        for name in "IQUV":
            if "spectrum/" + name in f:
                arrays[name] = array.array("d", f["spectrum/" + name][()].reshape(-1).tolist())
    if "I" not in arrays:
        raise ValueError(f"{h5}: no spectrum/I")
    return None, array.array("d", lam.tolist()), arrays, len(lam)


def compare_spectra(a, b, tol=1e-8, exact=False, stokes=None):
    """(status, message) of the comparison of the spectrum.out files a and b
    (status 0 = match, 1 = mismatch, 2 = unreadable or incompatible files),
    as compare_spectra.py A B [--stokes|--no-stokes] --tol TOL [--exact]
    reports it.

    Intensity is compared per wavelength, relative to that wavelength's peak
    |I|; Stokes Q, U, V relative to the peak of the whole array (they can be
    zero at many wavelengths). exact demands byte-identical files; else the
    largest difference must be <= tol. stokes=True or False states the
    layout and fails if the file has the other one, None finds it."""
    try:
        raw_a, lam_a, arr_a, ns = _read_spectrum(a, stokes)
        raw_b, lam_b, arr_b, ns_b = _read_spectrum(b, stokes)
    except (OSError, ValueError, struct.error, ImportError) as e:
        return 2, f"UNREADABLE: {e}"
    if raw_a is None or raw_b is None:
        # a spectrum of result.h5 (a TOML run writes no spectrum.out, Q-100), or one against an XDR file: no
        # bytes to compare, the wavelengths and the arrays are
        if ns != ns_b or list(lam_a) != list(lam_b):
            return 1, f"WAVELENGTH GRID DIFFERS: Nspect {ns} vs {ns_b}"
        if exact:
            same = all(len(arr_a[k]) == len(arr_b.get(k, ())) and list(arr_a[k]) == list(arr_b[k]) for k in arr_a) \
                and set(arr_a) == set(arr_b)
            return (0, "identical values") if same else (1, "VALUES DIFFER")
        raw_a = raw_b = b""       # the tolerance comparison below does not use them

    if ns != ns_b or list(lam_a) != list(lam_b):
        return 1, f"WAVELENGTH GRID DIFFERS: Nspect {ns} vs {ns_b}"
    if len(raw_a) != len(raw_b):
        return 1, f"SIZE DIFFERS: {len(raw_a)} vs {len(raw_b)} bytes"
    if exact:
        if raw_a == raw_b:
            return 0, "byte-identical"
        return 1, f"NOT BYTE-IDENTICAL: {_differing_bytes(raw_a, raw_b)} differing bytes"

    worst = {}
    for name in arr_a:
        x, y = arr_a[name], arr_b[name]
        if not (all(map(math.isfinite, x)) and all(map(math.isfinite, y))):
            return 1, f"NON-FINITE VALUES in {name}"
        if name == "I":
            n = len(x) // ns
            rel = []
            for i in range(ns):
                xs, ys = x[i * n:(i + 1) * n], y[i * n:(i + 1) * n]
                row = max(abs(u - v) for u, v in zip(xs, ys))
                peak = max(abs(u) for u in xs)
                rel.append(row / peak if peak > 0 else row)
            i = max(range(ns), key=rel.__getitem__)       # the first maximum
            worst[name] = (rel[i], f"lambda={lam_a[i]:.4f}nm (index {i})")
        else:
            d = max(abs(u - v) for u, v in zip(x, y))
            peak = max(abs(u) for u in x)
            worst[name] = (d / peak if peak > 0 else d, "")

    bad = [n for n, (r, _) in worst.items() if r > tol]
    summary = "  ".join(f"{n}={r:.1e}" for n, (r, _) in worst.items())
    where = worst["I"][1]
    if bad:
        return 1, f"MISMATCH (tol {tol:.0e}): {summary}  worst I at {where}"
    return 0, f"match (tol {tol:.0e}): {summary}"


def _ray_layout(raw, nh, nspect, stokes, ncol):
    """{name: array('d')} of a ray file (src/program/ray.c, writeRay; big-endian
    XDR) if it has the layout with ncol columns of nspect wavelengths, else None:
    nh doubles of header (the direction cosines), I (nspect * ncol doubles), the
    int count n of the wavelengths, n times (an int index, then chi and S of
    Nspace doubles each), and, when the run was polarized, Q, U and V (as I).
    Nspace follows from the size."""
    ndata = nspect * ncol
    off = 8 * nh + 8 * ndata
    if len(raw) < off + 4:
        return None
    n = struct.unpack(">i", raw[off:off + 4])[0]
    body = len(raw) - off - 4 - (24 * ndata if stokes else 0)
    if n < 0 or body < 0 or (n == 0 and body != 0) or (n > 0 and (body % n or (body // n - 4) % 16 or body // n < 4)):
        return None
    segs = {"header": output.doubles(raw, 0, nh), "I": output.doubles(raw, 8 * nh, ndata)}
    off += 4
    nspace = (body // n - 4) // 16 if n else 0
    for _ in range(n):
        la = struct.unpack(">i", raw[off:off + 4])[0]
        off += 4
        for name in ("chi", "S"):
            segs["%s[%d]" % (name, la)] = output.doubles(raw, off, nspace)
            off += 8 * nspace
    for name in ("Q", "U", "V") if stokes else ():
        segs[name] = output.doubles(raw, off, ndata)
        off += 8 * ndata
    return segs


def _ray_segments(raw, nh, nspect, stokes):
    """The arrays of a ray file: _ray_layout for the one number of columns (1 to
    4096) that fits its size and its count; ValueError if none or several do.
    (The layout is not in the file: it is read from what the run wrote.)"""
    fits = [(ncol, segs) for ncol in range(1, 4097)
            for segs in [_ray_layout(raw, nh, nspect, stokes, ncol)] if segs is not None]
    # a count read from the last four bytes of the file (the low word of a double that is
    # zero there) makes a fit with n = 0 and nothing after it: a file with wavelengths wins
    with_n = [f for f in fits if any(k.startswith("chi[") for k in f[1])]
    fits = with_n or fits
    if len(fits) != 1:
        raise ValueError("size %d fits %d layouts of a ray file (Nspect %d)" % (len(raw), len(fits), nspect))
    return fits[0][1]


def compare_ray_files(a, b, nh, nspect, stokes, tol=1e-8, exact=False):
    """(status, message) of two ray files (status as compare_spectra). exact
    demands byte-identical files. Else the layout is read (nh header doubles,
    nspect wavelengths: those of the main run's spectrum.out; stokes: it had
    Q, U and V; the number of columns follows from the size), the direction
    cosines must be equal and every other array agree to tol of its own peak."""
    try:
        raw_a, raw_b = output.read_bytes(a), output.read_bytes(b)
    except OSError as e:
        return 2, "UNREADABLE: %s" % e
    if len(raw_a) != len(raw_b):
        return 1, "SIZE DIFFERS: %d vs %d bytes" % (len(raw_a), len(raw_b))
    if raw_a == raw_b:
        return 0, "byte-identical"
    if exact:
        return 1, "NOT BYTE-IDENTICAL: %d differing bytes" % _differing_bytes(raw_a, raw_b)
    try:
        sa, sb = _ray_segments(raw_a, nh, nspect, stokes), _ray_segments(raw_b, nh, nspect, stokes)
    except (ValueError, struct.error) as e:
        return 2, "UNREADABLE: %s" % e
    if list(sa) != list(sb) or list(sa["header"]) != list(sb["header"]):
        return 1, "HEADER OR WAVELENGTH INDICES DIFFER"
    worst = (0.0, "")
    for name in sa:
        x, y = sa[name], sb[name]
        if not (all(map(math.isfinite, x)) and all(map(math.isfinite, y))):
            return 1, "NON-FINITE VALUES in %s" % name
        d = max((abs(u - v) for u, v in zip(x, y)), default=0.0)
        peak = max((abs(u) for u in x), default=0.0)
        r = d / peak if peak > 0 else d
        if r > worst[0]:
            worst = (r, name)
    if worst[0] > tol:
        return 1, "MISMATCH (tol %.0e): %.1e in %s" % (tol, worst[0], worst[1])
    return 0, "match (tol %.0e): %.1e" % (tol, worst[0])


def compare_tables(a, b, tol=1e-8, exact=False):
    """(status, message) of two ASCII tables of a 1-D ray (a line with the
    number of rows, then rows of numbers). exact demands the same text; else
    the same shape, and every column within tol of its own peak (the table
    has 6 digits, so its tolerance cannot be tighter than about 1e-5)."""
    try:
        with open(a, errors="replace") as f:
            ta = f.read()
        with open(b, errors="replace") as f:
            tb = f.read()
    except OSError as e:
        return 2, "UNREADABLE: %s" % e
    if ta == tb:
        return 0, "identical"
    if exact:
        return 1, "TEXT DIFFERS"
    try:
        ra = [[float(t) for t in l.split()] for l in ta.splitlines()]
        rb = [[float(t) for t in l.split()] for l in tb.splitlines()]
    except ValueError as e:
        return 2, "UNREADABLE: %s" % e
    if [len(r) for r in ra] != [len(r) for r in rb]:
        return 1, "SHAPE DIFFERS"
    worst = 0.0
    for col in range(max((len(r) for r in ra), default=0)):
        xs = [r[col] for r in ra if len(r) > col]
        ys = [r[col] for r in rb if len(r) > col]
        peak = max((abs(u) for u in xs), default=0.0)
        d = max((abs(u - v) for u, v in zip(xs, ys)), default=0.0)
        worst = max(worst, d / peak if peak > 0 else d)
    return (0 if worst <= tol else 1), "%s (tol %.0e): %.1e" % ("match" if worst <= tol else "MISMATCH", tol, worst)


class QuantityComparison:
    """The result of compare_quantities: ok; compared (number of keys compared); differences
    (one line per quantity that differs: its key, how many values, the first index by dimension
    name); not_compared (keys on one side only that the schema expects there); missing (keys on
    one side only that it does not: a failure)."""

    def __init__(self):
        self.compared = 0
        self.differences, self.not_compared, self.missing = [], [], []

    @property
    def ok(self):
        return not (self.differences or self.missing)


def _bits(x, np):
    """The bit pattern of a float array as unsigned integers (signed zeros and NaN payloads differ)."""
    x = np.ascontiguousarray(x)
    return x.view(np.dtype("u%d" % x.dtype.itemsize))


def _first_bad(bad, np):
    """(number of True values, index tuple of the first) of a boolean array."""
    return int(bad.sum()), tuple(int(i) for i in np.argwhere(bad)[0])


def _value_text(v):
    v = v.item() if hasattr(v, "item") else v
    return repr(v)


def compare_quantities(a, b, exact=True, tolerance=None, expected_one_sided=()):
    """Compare two dicts of rhtest.quantities.Quantity by value. The keys on both sides are
    compared by dimension names (equal tuples), shape, dtype and values.

    exact must be the bool True or False. True (the default): bitwise equality: the dtypes are
    equal (string widths aside) and every value has the same bits, so +0.0 and -0.0 differ and so do
    NaNs with other payloads, as in a byte comparison. False: tolerance (a number >= 0, required
    then) is a relative tolerance on floating-point quantities: NaN in the same places, infinities
    equal in sign and place, and the largest |a - b| of the finite values at most tolerance times the
    largest |value| of either side; integers, bools and strings still must be equal.

    Keys on one side only go to the not_compared list when they match one of the fnmatch patterns
    expected_one_sided (the schema says that side only has them), else to missing, which fails.
    Returns a QuantityComparison."""
    import numpy as np
    if not isinstance(exact, (bool, np.bool_)):
        raise TypeError("exact must be True or False, not %r (the tolerance is the keyword tolerance)" % (exact,))
    if exact and tolerance is not None:
        raise ValueError("tolerance with exact=True")
    if not exact and (tolerance is None or not tolerance >= 0):
        raise ValueError("exact=False needs a tolerance >= 0, not %r" % (tolerance,))
    res = QuantityComparison()
    for key in sorted(set(a) | set(b)):
        if key not in a or key not in b:
            side = "baseline" if key in a else "candidate"
            if any(fnmatch.fnmatchcase(key, p) for p in expected_one_sided):
                res.not_compared.append(key)
            else:
                res.missing.append("%s (only in the %s)" % (key, side))
            continue
        qa, qb = a[key], b[key]
        res.compared += 1
        if qa.dims != qb.dims:
            res.differences.append("%s: dimensions differ: %s vs %s" % (key, qa.dims, qb.dims))
            continue
        x, y = np.asarray(qa.data), np.asarray(qb.data)
        if x.shape != y.shape:
            res.differences.append("%s: shape differs: %s vs %s" % (key, x.shape, y.shape))
            continue
        strings = x.dtype.kind == "U" and y.dtype.kind == "U"
        if x.dtype != y.dtype and not strings and (exact or x.dtype.kind != y.dtype.kind):
            res.differences.append("%s: dtype differs: %s vs %s" % (key, x.dtype, y.dtype))
            continue
        floats = x.dtype.kind == "f" and y.dtype.kind == "f"
        if floats and not exact:
            _compare_tolerance(res, key, qa.dims, x, y, float(tolerance), np)
            continue
        if floats:
            bad = _bits(x, np) != _bits(y, np)
        else:
            bad = np.asarray(x != y)
        if bad.any():
            n, idx = _first_bad(bad, np)
            res.differences.append("%s: %d of %d values differ%s, first at %s: %s vs %s" % (
                key, n, x.size, " (bitwise)" if floats else "", _index_text(qa.dims, idx),
                _value_text(x[idx]), _value_text(y[idx])))
    return res


def _compare_tolerance(res, key, dims, x, y, tol, np):
    nx, ny = np.isnan(x), np.isnan(y)
    if (nx != ny).any():
        n, idx = _first_bad(nx != ny, np)
        res.differences.append("%s: NaN in different places (%d values, first at %s)" % (
            key, n, _index_text(dims, idx)))
        return
    ix, iy = np.isinf(x), np.isinf(y)
    bad = (ix != iy) | (ix & iy & (x != y))
    if bad.any():
        n, idx = _first_bad(bad, np)
        res.differences.append("%s: infinite values differ (%d values, first at %s: %s vs %s)" % (
            key, n, _index_text(dims, idx), _value_text(x[idx]), _value_text(y[idx])))
        return
    ok = np.isfinite(x) & np.isfinite(y)
    if not ok.any():
        return
    d = np.abs(x[ok] - y[ok])
    if np.isnan(d).any():
        res.differences.append("%s: the difference is NaN" % key)
        return
    peak = max(float(np.abs(x[ok]).max()), float(np.abs(y[ok]).max()))
    if d.max() > tol * peak:
        full = np.zeros(x.shape)
        full[ok] = d
        where = np.unravel_index(int(np.argmax(full)), x.shape)
        res.differences.append("%s: largest difference %.3e (tolerance %.1e of the peak %.3e) at %s" % (
            key, d.max(), tol, peak, _index_text(dims, tuple(int(i) for i in where))))


def _index_text(dims, idx):
    return "[%s]" % ", ".join("%s=%d" % (d, i) for d, i in zip(dims, idx)) if idx else "(scalar)"


def _scan(d):
    """({relative path: absolute path} of the regular files below d,
    {relative path: link target} of its symlinks, to files and to directories
    (not followed))."""
    files, links = {}, {}
    for top, dirs, names in os.walk(d):
        dirs.sort()
        for f in sorted(names + [x for x in dirs if os.path.islink(os.path.join(top, x))]):
            p = os.path.join(top, f)
            rel = os.path.relpath(p, d)
            if os.path.islink(p):
                links[rel] = os.readlink(p)
            elif os.path.isfile(p):
                files[rel] = p
    return files, links


def _compare_values(base, cand, names_a, names_b, cross, matches, allow_missing, lines, rtol=None):
    """The value comparison of the files of two run directories that rhtest.quantities reads
    (compare_dirs by_value). names_a, names_b: the regular, not excluded files at the top level of
    each (nothing else is opened). Appends the problems to lines. Returns (files read, files
    without a difference, files with one, quantities compared, a note for the summary)."""
    try:
        from . import quantities, schema
        qa, ua = quantities.read_run_files(base, names_a)
        qb, ub = quantities.read_run_files(cand, names_b)
    except (ImportError, ValueError, NotImplementedError, OSError, struct.error) as e:
        lines.append("comparison by value: %s: %s" % (type(e).__name__, e))
        return set(), 0, 0, 0, ""
    # in a comparison across formats the quantities are all there is: the files of either side
    # that were read count, and the keys the schema does not expect on both sides fail. Within a
    # format, a file that only one side's reader could shape (or that only one side has) is not
    # compared by value: it stays with the byte comparison, which also reports it missing
    extra = []
    if cross:
        # the XDR side is the keyword run's, the other the TOML run's HDF5 files (Q-99). A TOML run
        # writes no XDR files (Q-100): the keyword run's XDR files are compared by value with the
        # quantities of the HDF5 files. The quantities of a file that the HDF5 side does not have
        # (state.h5 and diagnostics.h5 come with their writers) are not compared by value
        h5_is_b = any(n.endswith(".h5") for n in names_b)
        qx, ux, qh, uh = (qa, ua, qb, ub) if h5_is_b else (qb, ub, qa, ua)
        other = set(names_b if h5_is_b else names_a)      # the HDF5 side's files
        stems = {n[:-len(".h5")] for n in uh}
        for k in [k for k, q in qx.items() if k.split("/")[0].split("@")[0] in ("result", "state", "diagnostics")
                  and k.split("/")[0].split("@")[0] not in stems]:
            del qx[k]
        ux = {n for n in ux if n not in other}
        covered = ux | uh
        # what the HDF5 files have that the XDR files cannot: mu_z in 2-D and 3-D (it follows from mux,
        # muy there), x in 3-D (synthesized), the vacuum wavelengths when the XDR file holds air wavelengths
        if "result/rays/mu_x" in qx and "result/rays/mu_z" in qh and "result/rays/mu_z" not in qx:
            extra.append("result/rays/mu_z")
        if "result/atmosphere@dy" in qx and "result/x" in qh and "result/x" not in qx:
            extra.append("result/x")      # 3-D: the HDF5 file synthesizes x = i * dx
        if "result/lambda_air" in qx and "result/lambda" in qh and "result/lambda" not in qx:
            extra.append("result/lambda")
        for k in qh:                                  # the atoms' vacuum wavelengths, likewise
            if k.endswith("_lambda0") and k + "_air" in qx and k not in qx:
                extra.append(k)
    else:
        covered = ua & ub
        qa = {k: q for k, q in qa.items() if q.source in covered}
        qb = {k: q for k, q in qb.items() if q.source in covered}
    res = compare_quantities(qa, qb, exact=rtol is None, tolerance=rtol,
                             expected_one_sided=(schema.one_sided_patterns() + extra) if cross else ())
    bad = set()
    for d in res.differences:
        key = d.split(":")[0]
        bad.add((qa.get(key) or qb[key]).source)
        lines.append("differs by value: " + d)
    for m in res.missing:
        key = m.split(" ")[0]
        src = (qa.get(key) or qb[key]).source
        if matches(src, allow_missing):
            continue
        bad.add(src)
        lines.append("missing quantity: " + m)
    note = "%d files by value: %d quantities, %d not compared" % (len(covered), res.compared, len(res.not_compared))
    if not cross:
        # files the reader reads by name that it could not shape here: compared as bytes, said so
        fallback = sorted(n for n in set(names_a) & set(names_b)
                          if quantities.is_readable_name(n) and n not in covered)
        if fallback:
            note += "; %d compared as bytes, not shapeable: %s" % (len(fallback), ", ".join(fallback))
    return covered, len(covered) - len(bad & covered), len(bad & covered), res.compared, note


def compare_dirs(base, cand, exclude=(), allow_missing=(), required=("spectrum.out",),
                 allow_missing_candidate=(), by_value=False, rtol=None):
    """Compare every regular file below the run directories base and cand byte
    for byte (run_tests.py --exact-all). exclude: file names (or glob patterns)
    of the run directory's top level, not looked at; the pattern is matched
    against the whole path relative to the run directory, so log.log does not
    exclude sub/log.log. allow_missing: names or glob patterns (matched against
    the relative path and its last component) of files that may be on one side
    only; else a file on one side only fails. allow_missing_candidate: the same
    for files that may be missing on the candidate side only (a file of that name
    only in the candidate fails).

    The comparison also fails when a directory does not exist, when either has
    no file left after the exclusions, and when a file of required (the result
    the run is for: spectrum.out) is not among those compared on both sides: a
    comparison of nothing must not pass. Symlinks are not followed: they are
    counted, and a symlink on one side only, or with another target on the
    two sides, is a difference.

    by_value (Q-97): the files that rhtest.quantities reads (the XDR and raw
    outputs of a run: spectrum.out ... pops.XX.out, J.dat) are compared by
    value, as quantities of the schema (compare_quantities, exact), not as
    bytes; the other files (scratch files, text) as bytes. It is also what
    happens when either directory has *.h5 files (HDF5 files, /provenance
    ignored), and with files of the two formats (a keyword run's against a
    TOML run's) the quantities that the schema says only one side has are
    listed, not failed, and the files that only one side has are not missing.
    rtol (B-150), with by_value: the quantities are equal to a relative tolerance (compare_quantities,
    exact=False: the largest difference of a quantity at most rtol times its largest value) instead of
    bitwise; for files made on another processor or compiler (the fixtures are made on Linux/x86).
    Needs numpy.

    Returns (ok, summary, lines): summary "N files compared, N identical, N
    differing, N missing, N symlinks"; lines one entry per problem (name,
    size each side, first differing offset; for a quantity its key, the
    number of values that differ and the first index by dimension name)."""
    def matches(rel, patterns):
        return any(fnmatch.fnmatchcase(rel, p) or fnmatch.fnmatchcase(os.path.basename(rel), p)
                   for p in patterns)

    def excluded(rel):
        return any(fnmatch.fnmatchcase(rel, p) for p in exclude)

    lines = []
    for what, d in (("baseline", base), ("candidate", cand)):
        if not os.path.isdir(d):
            lines.append("%s run directory does not exist: %s" % (what, d))
    if lines:
        return False, "no run directory", lines
    (fb, lb), (fc, lc) = _scan(base), _scan(cand)
    fb = {k: v for k, v in fb.items() if not excluded(k)}
    fc = {k: v for k, v in fc.items() if not excluded(k)}
    lb = {k: v for k, v in lb.items() if not excluded(k)}
    lc = {k: v for k, v in lc.items() if not excluded(k)}
    for what, f in (("baseline", fb), ("candidate", fc)):
        if not f:
            lines.append("no files in the %s run directory (after the exclusions)" % what)
    h5b, h5c = any(k.endswith(".h5") for k in fb), any(k.endswith(".h5") for k in fc)
    cross = h5b != h5c
    for r in required:
        # the spectrum of an HDF5 run is in result.h5 (a TOML run writes no spectrum.out, Q-100): the
        # required spectrum.out is there on a side that has either (HDF5 against HDF5, Q-121, too)
        def has(f):
            return r in f or (r == "spectrum.out" and "result.h5" in f)
        if not (has(fb) and has(fc)):
            lines.append("required file %s is not among the files compared on both sides "
                         "(baseline: %s, candidate: %s)" % (
                             r, "yes" if has(fb) else "no", "yes" if has(fc) else "no"))
    same = diff = missing = tolerated = 0
    covered, nvalue, note = set(), 0, ""
    if by_value or h5b or h5c:
        covered, vsame, vdiff, nvalue, note = _compare_values(
            base, cand, [k for k in fb if "/" not in k], [k for k in fc if "/" not in k], cross, matches,
            allow_missing, lines, rtol)
        same += vsame
        diff += vdiff
    for rel in sorted(set(fb) | set(fc)):
        if rel in covered:
            continue        # compared by value
        if rel not in fb or rel not in fc:
            only = "baseline" if rel not in fc else "candidate"
            if matches(rel, allow_missing) or (only == "baseline" and matches(rel, allow_missing_candidate)):
                tolerated += 1
            else:
                missing += 1
                lines.append("missing: %s (only in %s, %d bytes)" % (
                    rel, only, os.path.getsize(fb.get(rel) or fc[rel])))
            continue
        sb, sc = os.path.getsize(fb[rel]), os.path.getsize(fc[rel])
        if scratch.is_scratch_name(rel) and (scratch.read_header(fb[rel]) is not None
                                             or scratch.read_header(fc[rel]) is not None):
            ok, text = scratch.same_content(fb[rel], fc[rel])      # a headed file (Q-98): the records are compared
            if ok:
                same += 1
            else:
                diff += 1
                lines.append("differs: %s (headed scratch file, %s)" % (rel, text))
            continue
        offset = -1
        with open(fb[rel], "rb") as x, open(fc[rel], "rb") as y:
            pos, step = 0, 1 << 20
            while True:
                u, v = x.read(step), y.read(step)
                if u != v:
                    n = min(len(u), len(v))
                    k = next((i for i in range(n) if u[i] != v[i]), n)
                    offset = pos + k
                    break
                if not u:
                    break
                pos += len(u)
        if offset < 0:
            same += 1
        else:
            diff += 1
            lines.append("differs: %s (baseline %d bytes, candidate %d bytes, first difference at "
                         "offset %d)" % (rel, sb, sc, offset))
    nlink = ldiff = 0
    for rel in sorted(set(lb) | set(lc)):
        if lb.get(rel) == lc.get(rel):
            nlink += 1
        elif (rel not in lb or rel not in lc) and (
                matches(rel, allow_missing) or (rel not in lc and matches(rel, allow_missing_candidate))):
            tolerated += 1
        else:
            ldiff += 1
            lines.append("symlink differs: %s (baseline -> %s, candidate -> %s)" % (
                rel, lb.get(rel, "(none)"), lc.get(rel, "(none)")))
    summary = "%d files compared, %d identical, %d differing, %d missing, %d symlinks skipped" % (
        same + diff, same, diff, missing, nlink + ldiff)
    if note:
        summary += " (" + note + ")"
    if tolerated:
        summary += " (+%d one-sided, allowed)" % tolerated
    return not lines, summary, lines


def compare_ray_h5(xdr_files, h5path, tol=1e-9, exact=False):
    """(status, message): every XDR ray file (direction doubles, then I) of xdr_files has a group of the
    rays.h5 at h5path whose I agrees (exact: equal; else within tol of its peak). Q-100: a TOML run
    writes its ray intensities there."""
    import h5py
    import numpy as np
    if not os.path.exists(h5path):
        return 2, "no rays.h5"
    with h5py.File(h5path) as h:
        groups = {k: h[k]["I"][()].reshape(-1) for k, v in h.items() if isinstance(v, h5py.Group) and "I" in v}
    if len(groups) != len(xdr_files):
        return 1, "%d rays in rays.h5, %d ray files" % (len(groups), len(xdr_files))
    worst = 0.0
    for f in xdr_files:
        raw = np.fromfile(f, dtype=">f8")
        best = None
        for g, I in groups.items():
            for nhead in (1, 2):
                if raw.size < nhead + I.size:
                    continue
                x = raw[nhead:nhead + I.size]
                if exact:
                    r = 0.0 if np.array_equal(x, I) else 1.0
                else:
                    peak = float(np.abs(x).max()) or 1.0
                    r = float(np.abs(x - I).max()) / peak
                if best is None or r < best:
                    best = r
        if best is None or best > (0.0 if exact else tol):
            return 1, "%s: no matching group in rays.h5 (best %s)" % (os.path.basename(f), best)
        worst = max(worst, best)
    return 0, "match rays.h5 (%.1e)" % worst


def compare_h5_files(a, b, tol=1e-9, exact=False):
    """(status, message): two HDF5 outputs (rays.h5 of a ray run, Q-121: both sides write one) whose
    datasets (all but /provenance) agree: exact, or each within tol of its own peak."""
    import numpy as np
    from . import h5cmp
    if exact:
        problems = h5cmp.diff(a, b)
        return (1, "; ".join(problems[:3])) if problems else (0, "identical values")
    import h5py
    with h5py.File(a, "r") as fa, h5py.File(b, "r") as fb:
        da, db = h5cmp._datasets(fa, ("provenance",)), h5cmp._datasets(fb, ("provenance",))
    worst = 0.0
    for k in sorted(set(da) ^ set(db)):
        return 1, "%s only in %s" % (k, "the first file" if k in da else "the second file")
    for k in sorted(da):
        x, y = np.asarray(da[k]), np.asarray(db[k])
        if x.shape != y.shape:
            return 1, "%s: shapes %s and %s" % (k, x.shape, y.shape)
        if x.dtype.kind not in "fc":
            if not np.array_equal(x, y):
                return 1, "%s: the values differ" % k
            continue
        peak = float(np.nanmax(np.abs(x))) if x.size else 0.0
        r = float(np.nanmax(np.abs(x - y))) / (peak or 1.0) if x.size else 0.0
        worst = max(worst, r)
    return (0, "match (%.1e)" % worst) if worst <= tol else (1, "differ (%.1e > %g)" % (worst, tol))
