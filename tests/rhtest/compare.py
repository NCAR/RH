"""Comparison of two spectrum.out files (what tests/compare_spectra.py
prints and returns, without numpy)."""
import fnmatch
import math
import os
import struct

from . import output


def _differing_bytes(a, b):
    n, step = 0, 1 << 16
    for i in range(0, len(a), step):
        x, y = a[i:i + step], b[i:i + step]
        if x != y:
            n += sum(u != v for u, v in zip(x, y))
    return n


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
        raw_a, lam_a, arr_a, ns = output.read_spectrum_file(a, stokes)
        raw_b, lam_b, arr_b, ns_b = output.read_spectrum_file(b, stokes)
    except (OSError, ValueError, struct.error) as e:
        return 2, f"UNREADABLE: {e}"

    if ns != ns_b or lam_a != lam_b:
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


def _first_difference(x, y, np):
    """(number of differing values, index tuple of the first) of equal-shape arrays x, y; NaN
    equals NaN, and a value of the wrong kind differs."""
    if x.dtype.kind in "fc":
        same = (x == y) | (np.isnan(x) & np.isnan(y))
    else:
        same = x == y
    bad = ~np.asarray(same)
    return int(bad.sum()), tuple(int(i) for i in np.argwhere(bad)[0])


def compare_quantities(a, b, exact=True, expected_one_sided=()):
    """Compare two dicts of rhtest.quantities.Quantity by value. The keys on both sides are
    compared by dimension names (equal tuples), shape and values: exact=True demands
    np.array_equal (NaN in the same places, exact equality of every value), a float exact is a
    relative tolerance (largest absolute difference <= tol * largest |value| of the quantity).
    Keys on one side only go to the not_compared list when they match one of the fnmatch
    patterns expected_one_sided (the schema says that side only has them), else to missing,
    which fails. Returns a QuantityComparison."""
    import numpy as np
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
        if x.dtype.kind in "fc" and not (exact is True) and x.dtype.kind == y.dtype.kind:
            nan_a, nan_b = np.isnan(x), np.isnan(y)
            if (nan_a != nan_b).any():
                n, idx = _first_difference(nan_a, nan_b, np)
                res.differences.append("%s: NaN in different places (%d values, first at %s)" % (
                    key, n, _index_text(qa.dims, idx)))
                continue
            ok = ~nan_a
            d = np.abs(x[ok] - y[ok])
            peak = np.abs(x[ok]).max() if d.size else 0.0
            if d.size and d.max() > float(exact) * peak:
                where = np.argwhere(np.abs(np.where(nan_a, 0.0, x - y)) == d.max())[0]
                res.differences.append("%s: largest difference %.3e (tolerance %.1e of the peak %.3e) at %s" % (
                    key, d.max(), float(exact), peak, _index_text(qa.dims, tuple(int(i) for i in where))))
            continue
        if x.dtype.kind in "fc" and x.dtype.kind != y.dtype.kind:
            res.differences.append("%s: types differ: %s vs %s" % (key, x.dtype, y.dtype))
            continue
        if not np.array_equal(x, y, equal_nan=x.dtype.kind in "fc"):
            n, idx = _first_difference(x, y, np)
            res.differences.append("%s: %d of %d values differ, first at %s: %r vs %r" % (
                key, n, x.size, _index_text(qa.dims, idx), x[idx].item() if x.ndim else x.item(),
                y[idx].item() if y.ndim else y.item()))
    return res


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


def _compare_values(base, cand, fb, fc, cross, matches, allow_missing, lines):
    """The value comparison of the files of two run directories that rhtest.quantities reads
    (compare_dirs by_value). Appends the problems to lines. Returns (files read, files without
    a difference, files with one, quantities compared, a note for the summary)."""
    try:
        from . import quantities, schema
        qa, ua = quantities.read_run_files(base)
        qb, ub = quantities.read_run_files(cand)
    except (ImportError, ValueError, NotImplementedError, OSError, struct.error) as e:
        lines.append("comparison by value: %s: %s" % (type(e).__name__, e))
        return set(), 0, 0, 0, ""
    covered = (ua | ub)
    if not cross:
        # a file on one side only is the file-level comparison's (missing), not a quantity's
        gone = {r for r in covered if (r in fb) != (r in fc)}
        qa = {k: q for k, q in qa.items() if q.source not in gone}
        qb = {k: q for k, q in qb.items() if q.source not in gone}
    res = compare_quantities(qa, qb, exact=True,
                             expected_one_sided=schema.one_sided_patterns() if cross else ())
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
    files = covered if cross else {r for r in covered if r in fb and r in fc}
    note = "%d files by value: %d quantities, %d not compared" % (len(files), res.compared, len(res.not_compared))
    return covered, len(files) - len(bad & files), len(bad & files), res.compared, note


def compare_dirs(base, cand, exclude=(), allow_missing=(), required=("spectrum.out",),
                 allow_missing_candidate=(), by_value=False):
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
    for r in required:
        if r not in fb or r not in fc:
            lines.append("required file %s is not among the files compared on both sides "
                         "(baseline: %s, candidate: %s)" % (
                             r, "yes" if r in fb else "no", "yes" if r in fc else "no"))
    same = diff = missing = tolerated = 0
    covered, nvalue, note = set(), 0, ""
    h5b, h5c = any(k.endswith(".h5") for k in fb), any(k.endswith(".h5") for k in fc)
    cross = h5b != h5c
    if by_value or h5b or h5c:
        covered, vsame, vdiff, nvalue, note = _compare_values(base, cand, fb, fc, cross, matches,
                                                              allow_missing, lines)
        same += vsame
        diff += vdiff
    for rel in sorted(set(fb) | set(fc)):
        if rel in covered and (cross or (rel in fb and rel in fc)):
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
