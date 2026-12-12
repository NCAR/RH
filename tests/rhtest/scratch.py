"""Reader of the scratch files of a TOML run (Q-98; standard library only): the
background file, the PRD weight files and the Imu file, which start with a
header (src/io/scratchfile.h has the layout).

    h = read_header(path)            the header as a dict (None if the file has none: a
                                     keyword file run's scratch file)
    blocks(h)                        [(first, nrec)] of a background file: the record numbers
                                     of its blocks, from the flags in the header, numbered as
                                     the core's backgroundLayout does
    offsets(h)                       the byte offset of each of these blocks (a block of 64 KiB
                                     or more starts on a 4 KiB boundary)
    background_records(path)         [(first, [array of Nspace values per record])] decoded
                                     (array('f') or array('d'), as stored: the emissivities
                                     are times 2^etaexp; see emissivity_scale)
    imu_rows(path)                   [array('d')] the rows of an Imu file
    logical_bytes(path)              the content of the file without header and padding, in
                                     the order of the records: for a headed background file
                                     the bytes of the keyword file run's background.dat when
                                     it is the one-worker layout, which is the layout the
                                     numbering follows; the whole file for a headerless one
    same_content(a, b)               (ok, text): the logical bytes of two scratch files, one
                                     of which may be headerless, compared

Native byte order (the byte-order mark says which; a file of the other order is
refused by read_header)."""
import os
import struct
import sys
from array import array

MAGIC = b"RHSCRATCH\0"
FIXED = 240
ALIGN = 4096
BIG_BLOCK = 65536
BOM = 0x01020304
KINDS = {1: "background", 2: "prd_weights", 3: "imu"}


def header_size(nspect):
    return (FIXED + nspect + ALIGN - 1) // ALIGN * ALIGN


def read_header(path):
    """The header of a scratch file as a dict, or None if the file has none.
    ValueError for a header that is there and wrong (version, byte order, size)."""
    with open(path, "rb") as f:
        raw = f.read(FIXED)
        if len(raw) < FIXED or raw[:len(MAGIC)] != MAGIC:
            return None
        h = {}
        (h["version"], kind, bom, h["valuesize"], h["etaexp"], h["headersize"]) = struct.unpack("<IIIIiI", raw[16:40])
        if bom != BOM:
            if struct.unpack(">I", raw[24:28])[0] == BOM:
                raise ValueError("%s: written on a machine of the other byte order" % path)
            raise ValueError("%s: bad byte-order mark 0x%08x" % (path, bom))
        if sys.byteorder != "little":
            raise ValueError("scratch.py reads little-endian files only")
        h["kind"] = KINDS.get(kind, kind)
        (h["recsize"], h["reccount"]) = struct.unpack("<QQ", raw[40:56])
        (h["Nrays"], h["moving"], h["Stokes"], h["magneto_optical"], h["Nspect"], h["Nspace"]) = struct.unpack(
            "<iiiiII", raw[56:80])
        for i, name in enumerate(("atmosphere", "grid", "model", "options", "key")):
            h[name] = raw[80 + 32 * i:112 + 32 * i].hex()
        if h["version"] != 1:
            raise ValueError("%s: header version %d" % (path, h["version"]))
        if h["headersize"] != header_size(h["Nspect"]):
            raise ValueError("%s: header size %d for %d wavelengths" % (path, h["headersize"], h["Nspect"]))
        flags = f.read(h["Nspect"])
        if len(flags) != h["Nspect"]:
            raise ValueError("%s: the header is cut short" % path)
        h["hasline"] = [bool(b & 1) for b in flags]
        h["ispolarized"] = [bool(b & 2) for b in flags]
    return h


def records_per_block(h, pol):
    """Records of a block (opacity, the off-diagonal elements if polarized and magneto-optical, emissivity,
    scattering): backgroundRecords of the core."""
    n = 4 if pol else 1
    return n + (3 if pol and h["magneto_optical"] else 0) + n + 1


def blocks(h):
    """[(first record, number of records)] of a background file, in the order of the records."""
    if h["kind"] != "background":
        raise ValueError("blocks: not a background file")
    angular = bool(h["moving"] or h["Stokes"])
    out, rec = [], 0
    for n in range(h["Nspect"]):
        nrec = records_per_block(h, h["ispolarized"][n])
        if not angular:
            out.append((rec, nrec))
            rec += nrec
            continue
        for mu in range(h["Nrays"]):
            for to_obs in (0, 1):
                if (mu == h["Nrays"] - 1 and to_obs) or (h["hasline"][n] and (h["moving"] or h["ispolarized"][n])):
                    out.append((rec, nrec))
                    rec += nrec
    return out


def offsets(h):
    """The byte offset of each block of blocks(h)."""
    pos, out = h["headersize"], []
    for first, nrec in blocks(h):
        size = nrec * h["recsize"]
        if size >= BIG_BLOCK:
            pos = (pos + ALIGN - 1) // ALIGN * ALIGN
        out.append(pos)
        pos += size
    return out


def file_end(h):
    """The size a background file has: the end of its last block."""
    bl, off = blocks(h), offsets(h)
    return off[-1] + bl[-1][1] * h["recsize"] if bl else h["headersize"]


def emissivity_scale(h):
    """The factor the stored emissivities are multiplied by (2^etaexp)."""
    return 2.0 ** h["etaexp"]


def background_records(path):
    """[(first record, [array of Nspace values])] for each block; array('f') or ('d') as stored."""
    h = read_header(path)
    if h is None or h["kind"] != "background":
        raise ValueError("%s is not a headed background file" % path)
    code = {4: "f", 8: "d"}[h["valuesize"]]
    out = []
    with open(path, "rb") as f:
        for (first, nrec), off in zip(blocks(h), offsets(h)):
            f.seek(off)
            raw = f.read(nrec * h["recsize"])
            if len(raw) != nrec * h["recsize"]:
                raise ValueError("%s: block at record %d is cut short" % (path, first))
            vals = array(code)
            vals.frombytes(raw)
            out.append((first, [vals[i * h["Nspace"]:(i + 1) * h["Nspace"]] for i in range(nrec)]))
    return out


def imu_rows(path):
    h = read_header(path)
    if h is None or h["kind"] != "imu":
        raise ValueError("%s is not a headed Imu file" % path)
    rows = []
    with open(path, "rb") as f:
        f.seek(h["headersize"])
        for _ in range(h["reccount"]):
            a = array("d")
            a.frombytes(f.read(h["recsize"]))
            rows.append(a)
    return rows


def _chunks(path, step=1 << 20):
    h = read_header(path)
    with open(path, "rb") as f:
        if h is None:
            while True:
                b = f.read(step)
                if not b:
                    return
                yield b
        if h["kind"] == "background":
            for (first, nrec), off in zip(blocks(h), offsets(h)):
                f.seek(off)
                left = nrec * h["recsize"]
                while left > 0:
                    b = f.read(min(step, left))
                    if not b:
                        raise ValueError("%s: block at record %d is cut short" % (path, first))
                    left -= len(b)
                    yield b
        else:
            f.seek(h["headersize"])
            while True:
                b = f.read(step)
                if not b:
                    return
                yield b


def logical_bytes(path):
    return b"".join(_chunks(path))


def same_content(a, b):
    """(ok, text): the logical bytes of the scratch files a and b, either of which may be a keyword file
    run's (headerless) file."""
    ga, gb = _chunks(a), _chunks(b)
    ba = bb = b""
    pos = 0
    while True:
        while len(ba) < (1 << 20):
            c = next(ga, None)
            if c is None:
                break
            ba += c
        while len(bb) < (1 << 20):
            c = next(gb, None)
            if c is None:
                break
            bb += c
        n = min(len(ba), len(bb))
        if ba[:n] != bb[:n]:
            k = next(i for i in range(n) if ba[i] != bb[i])
            return False, "content differs at logical offset %d" % (pos + k)
        ba, bb = ba[n:], bb[n:]
        pos += n
        if not ba and not bb:
            return True, "%d bytes" % pos
        if (not ba) != (not bb) and n == 0:
            return False, "content has %d and more bytes in one, %d in the other" % (pos + len(ba), pos + len(bb))


SCRATCH_NAMES = ("background.dat", "background.ray", "PRD_*.dat", "Imu.dat")


def is_scratch_name(name):
    """True for the names of the scratch files of a run (the base name of name)."""
    import fnmatch
    base = os.path.basename(name)
    return any(fnmatch.fnmatchcase(base, p) for p in SCRATCH_NAMES)


def identical(a, b):
    """(ok, text) for the files a and b of a keyword run and of its TOML twin: the bytes, or, for a scratch file
    of which either has a header (Q-98), the logical content (the records, not the header and the padding)."""
    if is_scratch_name(a) and (read_header(a) is not None or read_header(b) is not None):
        return same_content(a, b)
    with open(a, "rb") as x, open(b, "rb") as y:
        ok = x.read() == y.read()
    return ok, "bytes" if ok else "bytes differ"

