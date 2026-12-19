# Configuration file for the Sphinx build of the RH user manual.

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "_ext"))

_header = (Path(__file__).resolve().parents[2] / "include" / "rh" / "rh.h").read_text()


def _version_part(name):
    m = re.search(r"^#define\s+RH_VERSION_%s\s+(\d+)" % name, _header, re.M)
    if m is None:
        raise RuntimeError("RH_VERSION_%s not found in include/rh/rh.h" % name)
    return m.group(1)


project = "RH"
author = "RH developers"
version = ".".join(_version_part(p) for p in ("MAJOR", "MINOR", "PATCH"))
release = version

extensions = ["myst_parser", "rhkeys"]
source_suffix = {".md": "markdown"}
myst_enable_extensions = ["colon_fence", "deflist"]
myst_heading_anchors = 3

exclude_patterns = ["_build", "build", "Thumbs.db", ".DS_Store", "keys.json", "config-keys.md", "_ext"]

html_theme = "furo"
html_title = "RH %s" % version
