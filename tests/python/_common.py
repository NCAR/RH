"""Shared by the Python tests of the bindings (Q-90): arguments, skipping, the FAL-C column, the options.

A test is run as `python3 test_X.py --src DIR [--dump FILE ...]` with RH_LIBRARY set to the library and the exit
status 77 (ctest: skipped) when numpy or the library is missing.

The readers of tests/e2e/api_vs_rh.py (Multi, write_column, read_dump) are used, not copied: that file is a script
(it parses its arguments when imported), so the definitions are taken out of its syntax tree.
"""
import argparse
import ast
import os
import sys

SKIP = 77


def skip(why):
    print(f"skipped: {why}")
    sys.exit(SKIP)


def arguments(*extra):
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", default=os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
    for e in extra:
        ap.add_argument(e)
    a = ap.parse_args()
    a.src = os.path.abspath(a.src)
    sys.path.insert(0, os.path.join(a.src, "python"))
    return a


def import_rh():
    """import rh, or skip: numpy missing, or the library cannot be loaded."""
    try:
        import numpy  # noqa: F401
    except ImportError:
        skip("numpy is not installed")
    import rh
    from rh import _capi
    try:
        _capi.lib()
    except OSError as e:
        skip(f"the RH library cannot be loaded: {e}")
    return rh


def _api_vs_rh(src):
    path = os.path.join(src, "tests", "e2e", "api_vs_rh.py")
    tree = ast.parse(open(path).read())
    keep = []
    for node in tree.body:
        if isinstance(node, ast.Import) and all(a.name == "struct" for a in node.names):
            keep.append(node)
        elif isinstance(node, ast.ClassDef) and node.name == "Multi":
            keep.append(node)
        elif isinstance(node, ast.FunctionDef) and node.name in ("write_column", "read_dump"):
            keep.append(node)
        elif isinstance(node, ast.Assign) and any(getattr(t, "id", "") == "SCALES" for t in node.targets):
            keep.append(node)
    ns = {}
    exec(compile(ast.Module(body=keep, type_ignores=[]), path, "exec"), ns)
    return ns


def falc(src):
    """The FAL-C column of Atmos/FALC_82.atmos in SI as a dict of the arguments of rh.Atmosphere, with the scale code
    and the arrays also as lists for write_column."""
    import numpy as np
    ns = _api_vs_rh(src)
    m = ns["Multi"](os.path.join(src, "Atmos", "FALC_82.atmos"))
    scale, depth, g, T, ne, vel, vturb, nH = m.si()
    return dict(ident=m.id, scale=scale, depth=depth, g=g, T=T, ne=ne, vel=vel, vturb=vturb, nH=nH,
                atmosphere=dict(depth=np.array(depth), scale="column_mass", gravity=g, T=np.array(T), ne=np.array(ne),
                                vel=np.array(vel), vturb=np.array(vturb), nH=np.array(nH), id="api_vs_rh"))


def write_column(src, path, col, threads=1):
    _api_vs_rh(src)["write_column"](path, col["scale"], col["depth"], col["g"], col["T"], col["ne"], col["vel"],
                                    col["vturb"], col["nH"], None, None, 0, 0, 0, threads)


def read_dump(src, path):
    return _api_vs_rh(src)["read_dump"](path)


ATOMS = ["H_6", "C", "O", "Si", "Al", "CaII", "Fe", "He", "Mg", "N", "Na", "S"]
MOLS = ["H2", "H2+", "C2", "N2", "O2", "CH", "CO", "CN", "NH", "NO", "OH", "H2O"]


def options_text(src, prd=3, nrays=5, threads=1, iters=25, iter_limit="0.01"):
    """The TOML document of options() of tests/api/api_test.c (FAL-C, Ca II active), absolute paths from src."""
    p = lambda rel: os.path.join(src, rel)
    s = f'[run]\nthreads = {threads}\n[abundances]\nfile = "{p("Atoms/abundance.input")}"\n[angles]\nn_rays = {nrays}\n'
    s += f'[data]\ndir = "{p("Atoms")}"\n[lines]\nvmicro_kms = 3.0\nvmacro_threshold_kms = 0.0\n[wavelengths]\nvacuum_to_air = false\n'
    s += '[background.scattering]\nn_max_scatter = 2\n[formal_solution]\nsource = "bezier3"\n'
    s += f'[prd]\nn_max_iter = {prd}\nangle_dependence = "averaged"\n[solver]\nn_max_iter = {iters}\niter_limit = {iter_limit}\ni_sum = -1\n'
    s += "[species]\natoms = [\n"
    for a in ATOMS:
        s += f'  {{ file = "{src}/Atoms/{a}.atom"' + (', active = true, initial = "zero_radiation"' if a == "CaII" else "") + " },\n"
    s += "]\nmolecules = [\n"
    for m in MOLS:
        s += f'  {{ file = "{src}/Molecules/{m}.molecule" }},\n'
    return s + "]\n"


def setup(rh, src, **kw):
    """Options, Env, Tables, Model of the FAL-C Ca II case."""
    env = kw.pop("env", None) or rh.Env(nthreads=0)
    opt = rh.Options.from_toml(options_text(src, **kw))
    tables = rh.Tables(opt, env)
    model = rh.Model(opt, tables, env)
    return opt, env, tables, model
