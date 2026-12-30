"""End-to-end test: rh --list-keys prints the keys of the configuration as JSON, and docs/user/keys.json is that output (Q-136).

usage: list_keys.py --rh PATH [--src DIR] [-v]

 1. `rh --list-keys` exits 0 with the JSON on stdout and nothing on stderr, needs no input file, and is the same
    in a directory without one;
 2. the output parses; it has "format": 1 and one entry per key of the table of the reader (src/io/tomlkeys.c),
    each key once, each with its type, default, geometries, methods and legacy keyword;
 3. docs/user/keys.json is the output, byte for byte: Read the Docs builds the user manual from the file and does
    not build RH. After a change of a key or a default: `<build>/rh --list-keys > docs/user/keys.json`.

Python 3 standard library only. Exit status 0 = pass.
"""
import difflib
import json
import os
import re
import subprocess
import sys
import tempfile

sys.path.append(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from rhtest.check import Checker
from rhtest.cli import parse

a = parse(required=("rh",), verbose=True)
ck = Checker(a.verbose)
committed = os.path.join(a.src, "docs", "user", "keys.json")

with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as empty:
    p = subprocess.run([a.rh, "--list-keys"], cwd=empty, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
text = p.stdout.decode("utf-8", "replace")
ck.check(p.returncode == 0 and p.stderr == b"", "rh --list-keys: exit 0, nothing on stderr, no input file needed",
         f"(status {p.returncode}; stderr {p.stderr[:200]!r})")

try:
    doc = json.loads(text)
except ValueError as e:
    ck.check(False, "the output is JSON", str(e))
    doc = None
if doc is not None:
    keys = doc.get("keys", [])
    names = [k.get("key") for k in keys]
    table = open(os.path.join(a.src, "src", "io", "tomlkeys.c")).read()
    body = table[table.index("const KeyDef tomlKeys[]"):re.search(r"const int\s+tomlNkeys", table).start()]
    rows = re.findall(r'^\t\[KEY_([A-Z0-9_]+)\]\s*=\s*\{"([a-z0-9_.]+)",', body, re.M)
    expected = [key for _, key in rows]
    ck.check(all(name == key.replace(".", "_").upper() for name, key in rows),
             "every row of tomlKeys[] sits at the index KEY_<key> of its own key")
    ck.check(doc.get("format") == 1, "format 1")
    ck.check(len(names) == len(set(names)), "no key twice")
    ck.check(names == expected, "the keys are those of tomlKeys[], in its order",
             f"({len(names)} printed, {len(expected)} in the table)")
    fields = {"key", "type", "default", "required", "geometries", "methods", "legacy"}
    ck.check(all(fields <= set(k) for k in keys), "every entry has key, type, default, required, geometries, methods, legacy")
    types = {"bool", "int", "float", "string", "enum", "string_list", "int_list"}
    ck.check(all(k["type"] in types for k in keys), "every type is one of the seven")
    ck.check(all(k["type"] != "enum" or k.get("values") for k in keys), "every enumeration lists its values")
    by = {k["key"]: k for k in keys}
    ck.check(by["solver.method"]["default"] == "anderson" and by["solver.anderson.extrapolate"]["default"]
             == "populations_rho",
             "defaults: solver.method, and solver.anderson.extrapolate (the same in every geometry, S-16)")
    ck.check(by["solver.n_max_iter"]["required"] is True and by["solver.n_max_iter"]["default"] is None,
             "solver.n_max_iter is required, no default")

ck.check(os.path.exists(committed), "docs/user/keys.json exists")
if os.path.exists(committed):
    want = open(committed, encoding="utf-8").read()
    same = (want == text)
    ck.check(same, "docs/user/keys.json is the output of rh --list-keys, byte for byte")
    if not same:
        diff = list(difflib.unified_diff(want.splitlines(), text.splitlines(), "docs/user/keys.json", "rh --list-keys", lineterm=""))
        print("\n".join(diff[:40]))
        if len(diff) > 40:
            print(f"... ({len(diff) - 40} more lines of the difference)")
        print(f"To regenerate it: {os.path.abspath(a.rh)} --list-keys > {committed}")

ck.finish("list_keys")
