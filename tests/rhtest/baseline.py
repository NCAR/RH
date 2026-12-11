"""Saving and reusing the baseline's runs (Q-82).

Every execution of the baseline build by run_tests.py is saved under
<work>/baseline-calls/<run directory name>/<k>/ (k = the index of the call in
that directory: 0 the main run, 1 the ray run that follows it):

    dir/   a copy of the run directory as it is after the call
    rc     key=value lines, written last (by a rename): the exit status, the
           sha256 of the baseline program, a digest of the run directory as
           it was before the call

With --reuse-baseline DIR a call is restored from DIR/baseline-calls (the
work directory of an earlier run) instead of run, when the program and the
digest of the directory before the call are those of the saved call. What the
harness cannot see (the files a run reads through ../../Atoms and the like,
the base build's libraries) is the caller's to guarantee: rh-verify's
fingerprint of the data and inputs.
"""
import hashlib
import os
import shutil
import sys

SAVED = "baseline-calls"
FIELDS = ("rc", "program", "before")


def file_digest(path, h=None):
    """The sha256 hexdigest of the contents of the file path (or update h)."""
    h = h or hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()


def dir_digest(d):
    """One digest of the listing of the directory d, recursively: the name,
    the size and the content hash of every file (the target of a link), sorted.
    Modification times are not in it."""
    h = hashlib.sha256()

    def walk(path, rel):
        for name in sorted(os.listdir(path)):
            p, r = os.path.join(path, name), os.path.join(rel, name)
            if os.path.islink(p):
                h.update(os.fsencode("L %s -> %s\n" % (r, os.readlink(p))))
            elif os.path.isdir(p):
                h.update(os.fsencode("D %s\n" % r))
                walk(p, r)
            else:
                h.update(os.fsencode("F %s %d %s\n" % (r, os.path.getsize(p), file_digest(p))))

    walk(d, "")
    return h.hexdigest()


def _link_or_copy(src, dst, **kw):
    """A hard link (saved copies are never written to), else a copy."""
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def save(work, name, k, d, rc, program, before, from_dir=None):
    """Store the call: copy d (or, for a restored call, hard-link the files of
    from_dir, the saved copy it was restored from) to <work>/baseline-calls/
    <name>/<k>/dir and then write rc. Best effort: on an OSError the partial
    copy is removed, one warning is printed, and False is returned."""
    base = os.path.join(work, SAVED, name, str(k))
    try:
        if os.path.lexists(base):
            shutil.rmtree(base)
        os.makedirs(base)
        if from_dir:
            shutil.copytree(from_dir, os.path.join(base, "dir"), symlinks=True, copy_function=_link_or_copy)
        else:
            shutil.copytree(d, os.path.join(base, "dir"), symlinks=True)
        tmp = os.path.join(base, "rc.tmp")
        with open(tmp, "w") as f:
            f.write("rc=%d\nprogram=%s\nbefore=%s\n" % (rc, program, before))
        os.rename(tmp, os.path.join(base, "rc"))
    except (OSError, shutil.Error) as e:
        shutil.rmtree(base, ignore_errors=True)
        print("warning: the baseline run %s/%d was not saved (%s); it cannot be reused" % (name, k, e),
              file=sys.stderr)
        return False
    return True


def clear(work, name):
    """Remove the saved calls of the run directory name."""
    p = os.path.join(work, SAVED, name)
    if os.path.lexists(p):
        shutil.rmtree(p)


def find(reuse, name, k, program, before, completed):
    """(rc, saved directory) of the call k of the run directory name in the
    work directory reuse, if it is there complete, was made by the same
    baseline program from the same directory contents, and completed (the
    function completed(rc)); else None."""
    base = os.path.join(reuse, SAVED, name, str(k))
    try:
        with open(os.path.join(base, "rc")) as f:
            got = dict(l.rstrip("\n").split("=", 1) for l in f if "=" in l)
        rc = int(got["rc"])
    except (OSError, KeyError, ValueError):
        return None
    if got.get("program") != program or got.get("before") != before or not completed(rc):
        return None
    saved = os.path.join(base, "dir")
    return (rc, saved) if os.path.isdir(saved) else None


def restore(d, saved):
    """Replace the contents of the run directory d by the saved copy."""
    for entry in os.listdir(d):
        p = os.path.join(d, entry)
        if os.path.isdir(p) and not os.path.islink(p):
            shutil.rmtree(p)
        else:
            os.remove(p)
    shutil.copytree(saved, d, symlinks=True, dirs_exist_ok=True)
