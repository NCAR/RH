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


def compare_dirs(base, cand, exclude=(), allow_missing=(), required=("spectrum.out",)):
    """Compare every regular file below the run directories base and cand byte
    for byte (run_tests.py --exact-all). exclude: file names (or glob patterns)
    of the run directory's top level, not looked at; the pattern is matched
    against the whole path relative to the run directory, so log.log does not
    exclude sub/log.log. allow_missing: names or glob patterns (matched against
    the relative path and its last component) of files that may be on one side
    only; else a file on one side only fails.

    The comparison also fails when a directory does not exist, when either has
    no file left after the exclusions, and when a file of required (the result
    the run is for: spectrum.out) is not among those compared on both sides: a
    comparison of nothing must not pass. Symlinks are not followed: they are
    counted, and a symlink on one side only, or with another target on the
    two sides, is a difference.

    Returns (ok, summary, lines): summary "N files compared, N identical, N
    differing, N missing, N symlinks"; lines one entry per problem (name,
    size each side, first differing offset)."""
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
    for rel in sorted(set(fb) | set(fc)):
        if rel not in fb or rel not in fc:
            only = "baseline" if rel not in fc else "candidate"
            if matches(rel, allow_missing):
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
        elif matches(rel, allow_missing) and (rel not in lb or rel not in lc):
            tolerated += 1
        else:
            ldiff += 1
            lines.append("symlink differs: %s (baseline -> %s, candidate -> %s)" % (
                rel, lb.get(rel, "(none)"), lc.get(rel, "(none)")))
    summary = "%d files compared, %d identical, %d differing, %d missing, %d symlinks skipped" % (
        same + diff, same, diff, missing, nlink + ldiff)
    if tolerated:
        summary += " (+%d one-sided, allowed)" % tolerated
    return not lines, summary, lines
