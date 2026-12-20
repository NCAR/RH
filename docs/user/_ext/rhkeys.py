"""Sphinx extension: the configuration reference of the RH user manual.

The page config-reference.md contains a line with the text {{rh-keys}}. When the page
is read, the extension replaces that line with Markdown generated from two files in the
source folder:

  keys.json        the output of `rh --list-keys`: one entry per key, in the order of the
                   TOML tables (type, default, allowed values, geometries, solver
                   methods, legacy keyword, required, applies_when, default_note);
  config-keys.md   the text for each key: a heading "## the.key.name" and the text up to
                   the next such heading (lines before the first heading are ignored).

The generated Markdown has a section for every TOML table and, for every key, a
heading with an explicit target, so that other pages can link to it as
`config-reference.md#solver-method` (the key with "." replaced by "-"). Problems are
Sphinx warnings (the build fails with -W): a key without text, text for a key that is not
in keys.json, text twice, a malformed entry in keys.json.

Nothing here needs a build of RH.
"""

import json
import re
from pathlib import Path

from sphinx.util import logging

logger = logging.getLogger(__name__)

PLACEHOLDER = "{{rh-keys}}"
DOCNAME = "config-reference"
REQUIRED_FIELDS = ("key", "type", "required", "geometries", "methods")
GEOM_NAMES = {"1d": "1-D", "2d": "2-D", "3d": "3-D"}


def anchor(key):
    return key.replace(".", "-")


def fmt_value(v):
    if v is None:
        return "none"
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, str):
        return '"%s"' % v
    if isinstance(v, list):
        return "[" + ", ".join(fmt_value(x) for x in v) + "]"
    if isinstance(v, float):
        return repr(v).replace("e+", "e")
    return str(v)


def code(s):
    return "`%s`" % s


def per_geometry(v):
    if isinstance(v, dict):
        return "; ".join("%s: %s" % (GEOM_NAMES.get(g, g), code(fmt_value(x))) for g, x in v.items())
    return code(fmt_value(v))


def parse_texts(path):
    """({key: text}, [problems]) from config-keys.md."""
    texts, problems = {}, []
    key, buf = None, []

    def close():
        if key is not None:
            if key in texts:
                problems.append("config-keys.md: the key %s has text twice" % key)
            texts[key] = "\n".join(buf).strip()

    for line in path.read_text().splitlines():
        m = re.match(r"##\s+(\S+)\s*$", line)
        if m:
            close()
            key, buf = m.group(1), []
        elif re.match(r"#{1,6}\s", line):
            if key is not None:
                problems.append("config-keys.md: %s: a heading inside the text: %r" % (key, line))
        elif key is not None:
            buf.append(line)
    close()
    return texts, problems


def entry_lines(e, text):
    k = e["key"]
    out = ["(%s)=" % anchor(k), "### %s" % code(k), ""]
    rows = ["**Type:** %s" % e["type"]]
    if e.get("required"):
        rows.append("**Required**")
    d, note = e.get("default"), e.get("default_note")
    if d is None:
        rows.append("**Default:** none" + (" (%s)" % note if note else ""))
    else:
        rows.append("**Default:** %s" % per_geometry(d) + (" (%s)" % note if note else ""))
    vals = e.get("values")
    if vals is not None:
        if isinstance(vals, dict):
            rows.append("**Values:** " + "; ".join(
                "%s: %s" % (GEOM_NAMES.get(g, g), ", ".join(code(x) for x in v)) for g, v in vals.items()))
        else:
            rows.append("**Values:** " + ", ".join(code(x) for x in vals))
    rows.append("**Geometries:** " + ", ".join(GEOM_NAMES.get(g, g) for g in e["geometries"]))
    if e["methods"] != "all":
        rows.append("**Solver methods:** " + ", ".join(code(x) for x in e["methods"]))
    if e.get("applies_when"):
        rows.append("**Applies when:** %s" % code(e["applies_when"]))
    if e.get("legacy"):
        rows.append("**Legacy keyword:** %s" % code(e["legacy"]))
    out += ["- " + r for r in rows]
    out += ["", text, ""]
    return out


def generate(srcdir, docname):
    loc = docname
    data = json.loads((Path(srcdir) / "keys.json").read_text())
    if data.get("format") != 1 or not isinstance(data.get("keys"), list):
        logger.warning("keys.json: unknown format (expected format 1 with a list of keys)", location=loc)
        return ""
    texts, problems = parse_texts(Path(srcdir) / "config-keys.md")
    for p in problems:
        logger.warning(p, location=loc)
    entries, seen = [], set()
    for i, e in enumerate(data["keys"]):
        missing = [f for f in REQUIRED_FIELDS if not isinstance(e, dict) or f not in e]
        if missing:
            logger.warning("keys.json: entry %d (%s) lacks %s" % (
                i, e.get("key", "?") if isinstance(e, dict) else "?", ", ".join(missing)), location=loc)
            continue
        if e["key"] in seen:
            logger.warning("keys.json: the key %s is there twice" % e["key"], location=loc)
            continue
        seen.add(e["key"])
        entries.append(e)
    for e in entries:
        if not texts.get(e["key"]):
            logger.warning("config-keys.md has no text for the key %s" % e["key"], location=loc)
    for k in texts:
        if k not in seen:
            logger.warning("config-keys.md has text for %s, which is not a key in keys.json" % k, location=loc)
    out, table = [], None
    for e in entries:
        t = e["key"].rsplit(".", 1)[0]
        if t != table:
            table = t
            out += ["(table-%s)=" % anchor(t), "## `[%s]`" % t, ""]
        out += entry_lines(e, texts.get(e["key"], "(no text)"))
    return "\n".join(out)


def source_read(app, docname, source):
    if docname != DOCNAME:
        return
    if PLACEHOLDER not in source[0]:
        logger.warning("%s.md has no %s line" % (DOCNAME, PLACEHOLDER), location=docname)
        return
    for f in ("keys.json", "config-keys.md"):
        app.env.note_dependency(str(Path(app.srcdir) / f))
    source[0] = source[0].replace(PLACEHOLDER, generate(app.srcdir, docname))


def setup(app):
    app.connect("source-read", source_read)
    return {"version": "1", "parallel_read_safe": True, "parallel_write_safe": True}
