# Installation

RH is built from the source with CMake. Linux and macOS are supported.

## Requirements

Required:

- a C11 compiler;
- CMake 3.20 or newer, and a build tool (Make or Ninja);
- POSIX threads;
- an XDR library. On Linux this is libtirpc: install `libtirpc-devel` (RHEL, Fedora,
  SUSE) or `libtirpc-dev` (Debian, Ubuntu). On macOS it is part of the system;
- the HDF5 C library, version 1.14 or newer, with its high-level part (`libhdf5-dev` on
  Debian and Ubuntu, `hdf5` with Homebrew, `hdf5-devel` on RHEL and Fedora).

For the Python package (see below): Python 3.10 or newer and numpy.
The test suite of the repository needs Python 3, and numpy and h5py for the tests that
read the HDF5 output.

An HDF5 in a conda or micromamba environment is found by naming the environment's prefix
when configuring: `cmake -B build -DCMAKE_PREFIX_PATH=<prefix of the environment>`.

## Build and test

```
cmake -B build
cmake --build build -j
ctest --test-dir build
```

`ctest` runs the unit tests and checks that the programs start cleanly. The default build
type is `RelWithDebInfo` (`-O3 -g`).

The build makes the program `build/rh` and the converter `build/rh-convert`, the shared
library `librh` and the atomic-data tools in `build/tools/`.

Options are given as `-D<option>=<value>` when configuring:

| Option | Effect |
|---|---|
| `CMAKE_BUILD_TYPE=Release` | `-O3`, no debug information |
| `CMAKE_C_COMPILER=icx` | another compiler (on a Cray system: `cc`) |
| `RH_NATIVE=ON` | tune for the build machine's CPU (`-march=native`); the programs may not run on other machines |
| `RH_BUILD_TOOLS=OFF` | skip the tools in `tools/` |

Intel compilers are run with `-fp-model=precise`: RH needs IEEE floating-point semantics.

## Install

```
cmake --install build --prefix ~/rh
```

This is optional. It installs the program `rh` and the other programs in `~/rh/bin`, the
shared library `librh` in `~/rh/lib` (`lib64` on some systems), the header files in
`~/rh/include/rh`, and the physics tables that `rh` needs in `~/rh/share/rh`. The path of
the tables is compiled in from the prefix given at configuration time; it is the default
of the key `data.dir` of the configuration.

A program that uses the C library compiles with `-I ~/rh/include` and links with
`-L ~/rh/lib -lrh -lm`. To find the library at run time, link with
`-Wl,-rpath,~/rh/lib` or set `LD_LIBRARY_PATH`.

## The Python package

The Python package `rh` is in `python/rh/` of the repository. It is pure Python (it uses
`ctypes`), needs numpy, and has no build step. Install it from the repository with

```
pip install -e python/
```

or put `<RH>/python` on `PYTHONPATH`. The package opens the shared library when the first
object is made. It looks for it in this order:

1. the environment variable `RH_LIBRARY`, a path to `librh.so.3` (`librh.3.dylib` on macOS);
2. `librh.so.3` (`librh.3.dylib`) on the dynamic linker's search path (`LD_LIBRARY_PATH`,
   the rpath, a system folder);
3. whatever `ctypes.util.find_library("rh")` finds.

If none works, the package raises an `OSError` that names all three.

## Running

Run `rh` from a run directory. It reads `run.toml` there by default:

```
cd examples/rhf1d
../../build/rh
```

A keyword setup of RH 2 is converted first with
`rh-convert --geometry=plane_1d -o run.toml`.
