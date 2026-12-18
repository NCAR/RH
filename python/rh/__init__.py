"""Python bindings of the RH library (Q-90): ctypes and numpy on the public C API <rh/rh.h>.

    import rh
    opt = rh.Options.from_file("run.toml")
    env = rh.Env()
    tables = rh.Tables(opt, env)
    model = rh.Model(opt, tables, env)
    solver = rh.Solver(model, env)
    solver.set_atmos(rh.Atmosphere(depth, "column_mass", g, T, ne, vel, vturb, nH))
    solver.init()
    info = solver.solve()
    spectrum = solver.synthesize()

The shared library is found through the environment variable RH_LIBRARY, then the dynamic linker's search path, then
ctypes.util.find_library; it is loaded when the first object is made (or version() is called). See docs/PYTHON.md.
"""
from .errors import (DataError, InputError, InternalError, NoMemory, NumericError, RHError, StateError,  # noqa: F401
                     Stopped)
from .objects import Atmosphere, Env, Model, Outcome, SolveInfo, Solver, Spectrum, Tables  # noqa: F401
from .options import Options, toml_literal  # noqa: F401
from .version import version, version_number  # noqa: F401
