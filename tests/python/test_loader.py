#!/usr/bin/env python3
"""The loader of rh.Env (Q-146): the library opens no file; the bytes of every name come from the Env's loader.

usage: test_loader.py [--src DIR]      (RH_LIBRARY names librh)

 1. the default loader (Env()) reads files: the model of the FAL-C Ca II case;
 2. loader=f: f(name) serves an atom under a name that exists on no disk (the bytes of CaII.atom, kept in memory) and
    the other names from files; every name the library asked for is one of f's, the model has the shape of the
    model made from files;
 3. a loader that raises FileNotFoundError for a name: the library reports a missing file (DataError, the name in the
    message); other OSErrors and other exceptions are a failed load, not a crash;
 4. Tables and Model made without an Env get a private one that reads files;
 5. a loader that is not callable is an InputError.

Exit status 0 = pass, 77 = skipped (no numpy, no library)."""
import os

import _common as common

a = common.arguments()
rh = common.import_rh()

fails = []


def check(cond, what):
    if not cond:
        fails.append(what)
        print("FAIL:", what)


MEM = "in-memory/CaII-from-bytes.atom"
src = a.src
with open(os.path.join(src, "Atoms", "CaII.atom"), "rb") as f:
    caii = f.read()


def options(memory_atom):
    text = common.options_text(src, nrays=3)
    if memory_atom:
        old = f'file = "{src}/Atoms/CaII.atom"'
        check(old in text, "the options name CaII.atom")
        text = text.replace(old, f'file = "{MEM}"')
    return rh.Options.from_toml(text)


# 1. the default loader
opt, env, tables, model = common.setup(rh, src, nrays=3)
ref = (model.nspect, model.nrays, model.nactive)
check(ref[1] == 3 and ref[2] == 1 and ref[0] > 100, f"model from files: {ref}")
model.close()
tables.close()
env.close()

# 2. an atom from memory
asked = []


def loader(name):
    asked.append(name)
    if name == MEM:
        return caii
    with open(name, "rb") as f:
        return f.read()


env = rh.Env(loader=loader)
opt = options(True)
tables = rh.Tables(opt, env)
check(len(asked) == 6, f"the six tables were asked for: {asked}")
model = rh.Model(opt, tables, env)
check(asked.count(MEM) == 1, f"the memory atom was asked for {asked.count(MEM)} times")
check((model.nspect, model.nrays, model.nactive) == ref, f"model from memory {(model.nspect, model.nrays, model.nactive)}, from files {ref}")
check(all(isinstance(n, str) for n in asked) and len(set(asked)) == len(asked), "every name once, as str")
model.close()
tables.close()
env.close()

# 3. a name that the loader does not have, and other failures


def failing(exc):
    def f(name):
        if name == MEM:
            raise exc
        return loader(name)
    return f


for exc, what in ((FileNotFoundError(2, "no such name"), "FileNotFoundError"), (PermissionError(13, "denied"), "PermissionError"),
                  (OSError("no errno"), "OSError without errno"), (RuntimeError("bug in the loader"), "RuntimeError")):
    env = rh.Env(loader=failing(exc))
    opt = options(True)
    tables = rh.Tables(opt, env)
    try:
        rh.Model(opt, tables, env)
        check(False, f"{what}: no exception")
    except rh.errors.DataError as e:
        check(MEM in str(e), f"{what}: the message names the file: {e}")
    except Exception as e:
        check(False, f"{what}: {type(e).__name__}: {e}")
    tables.close()
    env.close()

# 4. no env: a private one that reads files
opt = rh.Options.from_toml(common.options_text(src, nrays=3))
tables = rh.Tables(opt)
model = rh.Model(opt, tables)
check((model.nspect, model.nrays, model.nactive) == ref, "model made without an Env")
model.close()
tables.close()

# 5. not a callable
try:
    rh.Env(loader="a string")
    check(False, "a string as loader was accepted")
except rh.errors.InputError:
    pass

if fails:
    raise SystemExit(f"{len(fails)} failures")
print("test_loader: pass")
