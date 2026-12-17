# RH radiative transfer code

See the installation and other documentation in the
[PDF manual](docs/rhmanual.pdf). A [changelog](docs/changelog) is also
available.

The canonical reference for RH is Uitenbroek, H. 2001, ApJ,
557, 389 (ADS: [2001ApJ...557..389U](https://ui.adsabs.harvard.edu/abs/2001ApJ...557..389U/abstract),
DOI: [10.1086/321659](http://dx.doi.org/10.1086/321659)).

## Building

RH needs a C11 compiler, CMake 3.20 or newer, POSIX threads and an XDR
library. On Linux, XDR comes from libtirpc: install `libtirpc-devel`
(RHEL, Fedora, SUSE) or `libtirpc-dev` (Debian, Ubuntu). On macOS it is part
of the system. The HDF5 output files of TOML runs (docs/OUTPUT.md) need
the HDF5 C library 1.14 or newer with its high-level part (`libhdf5-dev`
on Debian and Ubuntu, `hdf5` with Homebrew, `hdf5-devel` on RHEL and Fedora). An HDF5 in a
conda or micromamba environment is found by naming the environment's prefix:
`cmake -B build -DCMAKE_PREFIX_PATH=<prefix of the environment>`.

```
cmake -B build
cmake --build build -j
ctest --test-dir build                    # unit tests; the programs start cleanly
cmake --install build --prefix ~/rh       # optional: ~/rh/bin/rh
```

The install also puts the shared library `librh.so` and its header `include/rh/rh.h`
(the public C API, 1-D, no files written; `docs/changes/Q-87-3.md`) in `~/rh/lib` (`lib64` on some systems) and
`~/rh/include`. A client compiles with `-I ~/rh/include` and links `-L ~/rh/lib -lrh -lm`
(`-Wl,-rpath,~/rh/lib` or `LD_LIBRARY_PATH` to find it at run time).

There is one program, `build/rh`. It runs one of the three geometries
(`plane_1d`, `plane_2d`, `plane_3d`) in one of three modes (`run`, the default;
`gcheck`, the checks of the map G; `ray`, one ray of a converged model), chosen
by `--geometry=` and `--mode=` or by `run.geometry` and `run.mode` of a TOML
configuration. A legacy keyword file needs `--geometry`. The atomic-data tools
are in `build/tools/`. Run it from a run directory, e.g.
`cd examples/rhf1d && ../../build/rh --geometry=plane_1d keyword.input`
(`../../build/rh --geometry=plane_1d` reads `keyword.input` by default).
The earlier programs `rhf1d`, `rhsc2d`, `rhsc3d`, `gcheck_*d` and `solveray_*d`
are gone (the example directories keep their names); `chartflow` and
`backgrcontr` were retired with them.

The default build type is `RelWithDebInfo` (`-O3 -g`). Options, given as
`-D<option>=<value>` when configuring:

| Option | Effect |
|---|---|
| `CMAKE_BUILD_TYPE=Release` | `-O3`, no debug information |
| `RH_O3=OFF` | `RelWithDebInfo` with CMake's `-O2` instead of `-O3` |
| `CMAKE_C_COMPILER=icx` | another compiler (on a Cray system: `cc`) |
| `RH_NATIVE=ON` | tune for the build machine's CPU (`-march=native`); the programs may not run on other machines |
| `RH_SANITIZE=address,undefined` | AddressSanitizer and UndefinedBehaviorSanitizer, for debugging |
| `RH_WARNINGS=ON` | compile with `-Wall -Wextra` |
| `RH_WERROR=ON` | treat warnings as errors (CI builds with both) |
| `RH_BUILD_TOOLS=OFF` | skip the tools in `tools/` |

Intel compilers are run with `-fp-model=precise`: RH needs IEEE
floating-point semantics.

## Code style

C code follows `.clang-format`: K&R braces, one tab per indentation level
(shown as 4 columns; `.editorconfig` tells editors and GitHub), spaces for
alignment. Format before committing with clang-format 19 (`pip install
clang-format==19.1.7`, or your package manager):

```
git ls-files '*.c' '*.h' | grep -v '_reference\.h$' | xargs clang-format -i
```

CI rejects unformatted code. `git config blame.ignoreRevsFile
.git-blame-ignore-revs` makes `git blame` skip the commit that reformatted
the whole tree.

## Command line

`rh [OPTION]... [INPUT]` takes GNU-style options:

| Option | Meaning |
|---|---|
| `-i FILE`, `--input=FILE` | read the keywords from FILE (default `keyword.input`); the file may also be given as the argument INPUT; a name ending in `.toml` is read as a TOML configuration |
| `--geometry=NAME` | `plane_1d`, `plane_2d` or `plane_3d` (`run.geometry` of a TOML file; required for a keyword file) |
| `--mode=NAME` | `run` (default), `gcheck` or `ray` (`run.mode` of a TOML file) |
| `-l FILE`, `--logfile=FILE` | write the log to FILE instead of standard error |
| `-q`, `--quiet` | leave out the messages (warnings and errors stay) |
| `--show-config` | print the configuration read, as TOML, then exit |
| `--convert` | write the TOML configuration equivalent to a keyword file, then exit (deprecated: the program `rh-convert` does this, with `--to-state` for the files of an old run and `-s`/`--show-keywords` for the keyword table) |
| `-h`, `--help` | print the options and exit |
| `-V`, `--version` | print the version and exit |

In gcheck mode `rh` also takes the options of the checks of the map G
(`--steps`, `--lag`, `--ecnoise`, `--necn`, `--fd`, `--fdmax`,
`--perturb`); `--help` lists them. In ray mode the direction and the
wavelengths come from `ray.input` (keyword file) or the `[ray]` table (TOML). Long options can be abbreviated as long
as they are unambiguous. The single-hyphen forms of earlier versions
(`-input`, `-logfile`, `-showkeywords`, ...) are no longer accepted;
`docs/rhmanual.pdf` (section 4) still describes them until the manual is
rewritten (Q-19).

## Exit status

`rh` reports the outcome of a run in its exit status (ray mode exits with 0,
64 or 70 only):

| Status | Meaning |
|---|---|
| 0 | completed and converged |
| 1–63 | completed, with problems (a bitmask, as several can occur together); the output is written. 1: populations not converged within `N_MAX_ITER` |
| 64 | usage error: an unknown option, an option without its argument, or an argument the program does not take; nothing was run |
| 70 | fatal error; the log says what went wrong (`TERMINATING_ERROR`) |
| 128 + n | killed by signal n, e.g. 136 for a trapped floating-point exception |

A batch script can test for 0, or for `status < 64` if unconverged runs
are expected (for example with a deliberately small `N_MAX_ITER`).

So far only the convergence of the populations is checked, including runs
stopped early at the end of an iteration: in run mode by a stop file
(`STOP_RH` for a keyword file; for a TOML file the name in `run.stop_file`,
none by default) or by SIGINT, SIGTERM or SIGUSR1 (the first signal asks for
the stop and is acknowledged on stderr; a second one kills the run). The PRD, chemical-equilibrium and
hydrostatic sub-iterations still stop at their own limits without setting
a bit. A run with `N_MAX_ITER = 0` (formal solution only) exits with 0.
