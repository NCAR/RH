# RH tests

Four tiers:

- **Unit tests** (`tests/unit/`, run by `ctest`): single routines on
  problems with known answers. Fast, no input files.
- **End-to-end tests** (`tests/e2e/`, run by `ctest`): whole runs of a
  program on problems with exact properties.
- **Python bindings** (`tests/python/`, `ctest -L python`; layout test `tests/api/layout.c`): the ctypes mirror of
  `rh.h`, and the classes of `python/rh` against `librh.so`; see `docs/PYTHON.md`. Skipped without numpy.
- **Regression** (`run_tests.py`, below): whole runs of a candidate build
  against a baseline build. Must pass on every pull request.
- **Stress** (`run_stress.py`, further below): convergence and performance
  on hard and large problems.

## Labels and quick loops

Every ctest test has a family label: `unit`, `api` (C API tests, `api_*`, and
the layout test), `e2e`, `python` (`py_*`), or `smoke` (`start_rh_main`, the
program started without input). Two more labels cut across the families:

- `check`: the tests that check the source or the built artifacts rather than
  the physics (no exit, no files, no globals, no abort growth, headers
  self-contained, function length, symbols of `librh.so`; the `*_control` tests
  that make each of them fail on purpose). They keep their family label
  (`unit`, or `api` for `api_so_symbols`), so `-L unit` selects them as before.
- `slow`: 60 s or more (measured; the 47 tests listed by `ctest -N -L slow`,
  mostly `e2e_alloc_nomem_*` and the long `e2e_*` runs).

```
ctest --test-dir build -j10 -L unit          # seconds: routines and source checks
ctest --test-dir build -j10 -LE slow         # quick broad run: all families, no long test
ctest --test-dir build -j10                  # everything
```

Cost: the long tests have a `COST` (the table `RH_TEST_COST_TABLE` at the end
of the top-level `CMakeLists.txt`, the one place to edit), so that ctest starts
them first even in a fresh build directory; ctest otherwise orders by the
times of an earlier run (`Testing/Temporary/CTestCostData.txt`) and, without
those, in registration order. A test that becomes slower than 60 s gets a row.

## Unit tests

```
cmake -B build && cmake --build build -j
ctest --test-dir build -L unit --output-on-failure
```

Each test is a small program linked against `librh` (see
`tests/unit/CMakeLists.txt`); `check.h` has the checks. References come from
analytic results or, where there is no closed form, from high-precision
computations committed as data together with the script that made them
(never from RH itself).

| Test | What it covers |
|---|---|
| `test_voigt` | `Voigt()`: H and the Faraday-Voigt function F against the Faddeeva function from mpmath (`make_voigt_reference.py`), relative error where H matters and error relative to line center; exact symmetry in v; finite values; continuity where the two approximations meet. `--table` prints the errors per damping parameter, `--bench` the time per call |
| `test_linalg` | `SolveLinearEq`, `LUdecomp`, `LUbacksubst`: random diagonally dominant systems (N up to 60), general random matrices with and without badly scaled rows (row-wise residual and P A = L U, N up to 80), a pivoting case with exact integer answer and determinant, badly scaled rows, the Hilbert matrix scaled to integers (cond 1.5e10, with and without `improve`), the inverse, a zero row and proportional rows (singular, reported) |
| `test_coupling` | `addPreconditionedRates`: the radiative rates with per-transition preconditioning (B-6) for random active sets, including a shared lower level, a ladder and continua into an ion line. At the old populations the net rate into every level equals the plain rates with I (the fixed point is exact); at other populations the rates are the derived linear ones; no rates between levels without a transition; per-point angle weights |
| `test_negpop` | the backstop of `statEquil` for the LU fallback (N-8): negative or non-finite LU populations stop the run outside a trial evaluation (child process, ERROR_LEVEL_2) and invalidate the trial inside one (`negTauInvalid`, message with atom, level, location), non-negative rates do neither |
| `test_prdrho` | `PRDRhoCheck` (N-4): rho of a PRD line after a sub-iteration, with and without angle dependence: all positive passes; a zero, a negative value, a NaN and an infinity each stop the run outside a trial evaluation (child process, exit status 70) and invalidate the trial inside one, with a message naming atom, line, wavelength index (ray and direction), location, and the negative line emissivity; rho is not clipped; two bad values are counted |
| `test_interp` | `Hunt`/`Locate` (every starting guess, ascending and descending tables, values at, between and beyond the nodes; random tables with repeated nodes against a brute-force search), `Linear`, `cc_kernel`/`cubeconvol` (kernel identities, exact for biquadratics including boundary cells, order 3) |
| `test_quadrature` | `GaussLeg` (exact for x^k, k <= 2n-1, n up to 100; nodes and weights vs zeros of P_n in 50 digits; remainder term for x^2n; closed forms; node and weight properties), `w2`/`w3`/`U3` against incomplete-gamma references from mpmath across the series/exact/large-dtau switches |
| `test_bessel` | `Bessel_I0/I1/K0/K1` (`tools/bessel.c`, Abramowitz & Stegun 9.8.1-9.8.8) vs mpmath on both sides of each switch, parity of I0 and I1; reference table from `make_bessel_reference.py` |
| `test_functions` | `E1`/`E2` vs mpmath (E2 also for 1 <= x <= 700), `Planck` vs mpmath, Wien and Rayleigh-Jeans limits and the Stefan-Boltzmann integral, `w3js`/`w6js` (`wigner_ref.c`, the tests only; kept for F-3, incomplete Paschen-Back, #206: move back to `src/physics` then, do not delete) vs closed forms, orthogonality, symmetries and sum rules. Reference tables for `test_interp`, `test_quadrature` and `test_functions` come from `make_kernels_reference.py` |
| `test_formal_1d` | 1-D formal solvers (linear and cubic Bezier short characteristics, Feautrier and Feautrier–Hermite) on slabs with a polynomial source function, where I± is known analytically: exactness for linear S, order of convergence under grid refinement with constant and exponentially varying opacity, the diagonal operator Psi against dI/dS, and the Bezier integration weights against mpmath (`make_bezier_reference.py`). `-v` prints the measured errors |
| `test_formal_2d` | 2-D linear and Bezier short characteristics on a horizontally uniform periodic slab, against the 1-D analytic solution along each ray (`slab_exact.h`): a mesh where all upwind points lie on layers (must match 1-D) and one where deep layers are crossed at column lines (long characteristics); exactness of I+ for linear S, convergence order, agreement between columns, Psi |
| `test_formal_3d` | the same for the 3-D solvers (`ShortChar`, linear and Bezier, bilinear and bicubic horizontal interpolation) |
| `test_formal_stokes` | the polarized 1-D DELO-Bezier solver with a constant (and a depth-dependent) propagation matrix and an unpolarized polynomial source function, against the matrix form of the analytic solution (`stokes_exact.h`): equal to the unpolarized Bezier solver when K' = 0, exactness of I+ for linear S, fourth order for the emergent Stokes vector. `test_formal_2d` and `test_formal_3d` check the 2-D and 3-D polarized solvers the same way on their slabs |
| `test_zeeman` | Zeeman splitting and polarized profiles of fictional lines (normal triplet, explicit g_eff, the anomalous patterns of Na D1 and D2, 5P2-5D2, 5P1-5D0, a g = 0 null line, a rejected J = 0-0 line): components, shifts and strengths against 3j symbols, g_eff, and phi_I,Q,U,V and psi_Q,U,V for several fields, two rays and both directions against the propagation matrix derived from the normal modes (RH writes V with the opposite sign to IAU). A Milne-Eddington slab built from RH's profiles and solved with the polarized solver against the Unno-Rachkovsky solution, and the weak-field relation for V |

The other tests also take `--table` to print the measured errors. Error bounds in the tests are about twice what is measured, so that other
compilers and FMA contraction (Apple silicon) pass, while a real change in
accuracy fails.

## End-to-end tests

**`rh` reads no keyword file (Q-123); no test makes it.** `run.execute()` converts a
`keyword.input` in the run directory with `rh-convert` (geometry and mode from the
`Prog`; `run.toml` and `convert.log`, cached by a hash of `keyword.input`, the list
files and `ray.input`) and runs `rh -i run.toml`; the scripts that edit a few
keywords of a shipped example keep doing so, and the ones whose subject is a TOML
key write TOML. The drivers `twosolves`, `stoptest` and `sharedmodel` read
`run.toml` (`readInput`) and write HDF5 (`rhWriteOutputsH5`). Oracles read
`result.h5`, `state.h5`, `diagnostics.h5` (`rhtest/h5out.py`). The tests of
the converter itself (`convert*.py`, `convert_to_*.py`) run `rh-convert` on keyword
files, which they build or take from `tests/fixtures/`. `rh` refuses a keyword file
with a hint to `rh-convert` (`toml_errors`); the unit tests `test_config` and
`test_longlines` test the keyword reader, which is in `rh_convert` (`readInputKeywords`),
and `rh_no_xdr_writers` checks that the `rh` executable holds none of the XDR writers
(they are in `rh_convert`, which only `rh-convert` and the unit tests link).
**The netCDF check of the HDF5 files (Q-99, Q-138).** ctest sets `RH_H5_CHECK=1` for every e2e
test; `rhtest.run` then opens the HDF5 files of each run (`result.h5`, `state.h5`, `diagnostics.h5`,
`rays.h5`, `columns.h5`) with netCDF4, h5netcdf and xarray (`rhtest/h5check.py`: dimensions, units and
long_name, every variable read and compared with h5py) and ends the test on a problem. That costs 1 s
(1-D `result.h5`) to 10 s (`diagnostics.h5`) a file, so a file is checked only if its layout (base name,
groups, datasets with shape and dtype, attribute names, dimension scales: `run.h5_layout`, 0.3 s) has not
been checked before in the same test process. `RH_H5_CHECK=all` checks every file (a deliberate full
check); without h5py every file is checked. `tests/unit/test_h5check_cache.py` (ctest
`unit_h5check_cache`, skipped without h5py) tests the cache.

`run_tests.py` converts the candidate's keyword cases by default (below);
`--via-xdr` is gone, and the restart cases restart from the `state.h5` of the first run.

```
ctest --test-dir build -L e2e --output-on-failure
tests/e2e/stokes_1d.py --rh build/rh --work DIR -v   # keep the runs, print the errors
```

The scripts share a standard-library-only package, `tests/rhtest/` (no numpy:
the CI build jobs have none), which a script finds with a two-line
`sys.path` insertion of `tests/`, so that it also runs by hand:

| Module | What it holds |
|---|---|
| `cli.py` | `parse()`: `--PROGRAM` paths (the one program `--rh`; the names `rhf1d`, `rhsc2d`, `rhsc3d`, `gcheck1d`..., `solveray1d`... of a script are `rh` with `--geometry=` and `--mode=` in front, a `Prog`, which `execute()` and `argv()` honour: the names kept from before Q-73 c2), `--src` (default: this source tree), `--work`, `-v` |
| `workdir.py` | `WorkDir`: the work directory with the Atoms/Atmos/Molecules links; `--work` is kept, a temporary directory under `$TMPDIR` is removed when the test passes and kept and named on a failure, `sys.exit` or an uncaught exception (`relink=True` replaces existing links, `announce=False` stops the message: `run_tests.py`) |
| `keywords.py` | `setkw()` (value `None` comments the key out), `unsetkw()` (every setting commented out, the line kept), `apply()`, `edit_file()`, `atoms_input()`, the `H6_CAII` atom set, `has_stokes_input()` |
| `run.py` | `prepare()` a run directory from `examples/<dir>` (the shipped example of a geometry: `rhf1d`, `rhsc2d`, `rhsc3d`, names of directories now), `copy_dir()` (a failed removal of an old directory raises), `execute()` with a timeout and `out.log`, `execute_streaming()` (line by line, with a callback, e.g. to create `STOP_RH`), `make_field()`, `Result.require()` (exit status and error text; 1 = not converged is expected after a few iterations), `RAN`, `EXIT_*`; for the regression suite `execute_to_log()` (output straight to a log, run under `/usr/bin/time -v -o time.txt` as the shell did, status as a shell reports it: 128 + signal), `peak_rss_mb()` (from `time.txt`), `completed()` (0-63), `log_problem()` (the reason a log shows a failed run: fatal error, sanitizer report, NaN) |
| `output.py` | readers (arrays of doubles come back as `array('d')` in native order, which numpy wraps with `np.frombuffer` without a copy) of `pops.*.out` (`read_pops_array(path, lte=True)`: the LTE populations), `atmos.out`, the first molecule of `molecules.out`, `J.dat`, `spectrum.out` (polarized or not; `read_spectrum_file` finds the layout) and the ray-mode output; `xdr_counted_string` (the binary formats live here) |
| `compare.py` | `compare_spectra()`: two `spectrum.out` files compared per wavelength relative to the peak, or byte-identical, without numpy; `compare_spectra.py` is a command line over it; `compare_dirs()`, the byte comparison of two run directories (`--exact-all`), and with `by_value` the comparison of the quantities of `quantities.py` (`compare_quantities()`, numpy, imported only then) |
| `schema.py`, `quantities.py` | (Q-97) the schema of the HDF5 output files as data (`docs/OUTPUT.md` is generated from it) and `read_run(dirpath)`: the quantities of a run directory by the names, dimensions and units of the schema, from the XDR files now and from HDF5 (the hook `read_h5_run`) with the writers; needs numpy |
| `tree.py` | `tree_bin()`, `tree_src()`, `tree_sanitized()`, `program_kind()`, `program()`, `missing_programs()`: where the programs and data of a build are (a CMake build directory, a source tree with `build/`, or one built in place with the old makefiles) and which programs it has: `rh`, or the old `rhf1d/rhf1d`, ... (`auto`: `rh` if there is one); `tree.sh` is the same for the shell script that still sources it (`make_references.sh`) |
| `h5out.py` | (Q-122) the oracles of the e2e tests on the HDF5 files of a TOML run: `J`, `Jgas`, `pops`, `pops_array`, `spectrum`, `stokes_spectrum`, `ray`, `array`, `keys`, `same_outputs(d, e, xdr_names)`, `same_run`; needs numpy and h5py, and a script that imports it exits 77 (ctest: skipped) where they are missing |
| `fixtures.py` | (Q-122) `copy_fixture`, `make_dir`, `variant`: run directories built from the checked-in outputs of keyword runs in `tests/fixtures/` (see its README), for the converter tests |
| `check.py` | `Checker` (record, summary, exit status), `maxabs`, `maxdiff`, `maxrel`, `same_file` |

`tests/unit/test_rhtest.py` (ctest `unit_rhtest`, label `unit`) checks the readers (pops with the LTE block, `spectrum.out` of both layouts and the Q-21 size trap, ray-mode output), `compare_spectra()`, the command line of `compare_spectra.py` and the helpers of `run_tests.py` on synthetic files written with `struct`.

A new e2e script: `cli.parse`, `WorkDir`, `Checker`, then `prepare` and
`execute(...).require()` for each run, and `ck.finish(name, work)` last.

| Test | What it covers |
|---|---|
| `quantities.py` | (Q-97) the quantity reader and the comparison by value against the files of real runs: `rh` on 1-D (H and Ca II active, three passive atoms, molecules, opacity, rates, collision rates and damping on), 1-D with a field and 2-D (3-D is 50 s: left to `run_tests.py --by-value`); `read_run_files` reads the files and `check_schema` finds nothing; two runs of the same input agree in byte mode and by value; copies with one change each (a bit of one population, one wavelength, `+0.0` against `-0.0`, the `Nlambda` of a line, the byte-order flag of `input.out`) fail in both modes and the value mode names the quantity. Skipped (exit 77) without numpy. About 15 s |
| `stokes_1d.py` | `rh` (plane_1d) with a fictional atom (`TI_fict.atom`: two lines with anomalous Zeeman patterns, g_eff 4/3 and 7/6) in LTE, one formal solution with J = 0 in the background scattering, so every run solves the same linear problem: no field gives Q = U = V = 0; parity (mirror in the plane of the rays) gives (I, Q, -U, -V) to 1e-12, with and without magneto-optical effects; without them B -> -B gives (I, Q, U, -V); turning the field azimuth for a vertical ray turns (Q, U), up to a discretization error from the polarized solver's componentwise limiter that must vanish at third order; the weak-field V against the derivative of I with respect to a uniform velocity (no wavelength derivative), which must converge at fourth order on a grey atmosphere. Python 3 standard library only, about 10 s |
| `rh_program.py` | The one program `rh` (Q-73): run mode in 1-D, 2-D and 3-D (the smallest atmosphere) on the TOML that `rh-convert` writes from the keyword file and on the hand-written TOML twin, which write the same files; gcheck mode in 1-D and 2-D likewise; `--show-config`; the usage and input errors; and ray mode (Q-73 c) after a main run, in 1-D with a field (the background is recomputed for the ray), 1-D without one (the ASCII table; no wavelengths), 2-D and 3-D: `rh --mode=ray` on the `[ray]` that `rh-convert --mode=ray` writes from `ray.input` and on the hand-written `[ray]` twin write the same files; the errors of `[ray]`. That `rh` gives what the old programs gave was shown once, by `run_tests.py --exact-all --baseline-program=old` against the build of Q-73 c1. `--config-only-3d` (the sanitizer builds) leaves out the 3-D runs. About 2.5 min with the 3-D runs, 1 min without |
| `prd_hybrid.py` | Ca II PRD, three iterations: plane_1d on FAL-C with one and three rays, plane_2d on three FAL-C columns with one and six rays. In a static atmosphere the gas-frame mean intensity of hybrid PRD (`PRD_ANGLE_APPROX`) must equal J, and hybrid J must equal angle-averaged J, to 1e-12 and 1e-9 (B-31: with one ray Jgas was never reset; in 2-D and 3-D it was 2 J at wavelengths without PRD lines). About 20 s |
| `solveray_cosines.py` | ray mode (`--mode=ray`) in plane_2d and plane_3d after a short FAL-C run with a field: the third direction cosine comes from the other two (B-34). 2-D: a pair with mux^2 + muz^2 = 1 + 6e-11 (mux written to 10 decimals) gives finite I, Q, U, V, equal to the ray with mux rounded down to 2e-4 of the peak (muy = 0 against 5e-6); mux = muz = 0.9 is an error that names the sum. 3-D (no main run: the checks stop before its results are read): sums of squares above 1 and equal to 1 (muz = 0) are errors. Before the fix the 2-D polarized output was all NaN and 3-D crashed. Python 3 standard library only, about 3 s |
| `two_solves.py` | `rhf1d_twosolves` (`src/geometry/plane1d/twosolves.c`), two solves in one process on the 1-D example, compared with `rh` byte for byte (files, log from the solve on, exit status) and, under AddressSanitizer, for leaks and the heap: a second state (`fresh`, `freshmem`), the same state again (`solve`, `atmos`, `other`, `grow`, `iterate`, `approx`, `threads`), an atmosphere the model was not built for (`refuse`), and since Q-85 a4 two states on one model (`shared`: `rhStateCreateOn`; the model, the options and the tables are shared and reference counted, the last reference frees them) and a client that skipped `buildBackgroundLines` (`lines`: `Background()` returns `RH_E_STATE` naming it, then succeeds once it is built), the same with an active CO that has lines (`sharedmol`) and with the states freed in the other order (`sharedrev`). `--modes` chooses; about 1.5 min for all (90 s, Release build, shared loaded host). Registered with ctest in five groups of modes, `e2e_two_solves_{shared,reuse,other,warm,solveinfo}` (Q-137), so that none times out on a loaded host; `--check-groups` (ctest `e2e_two_solves_groups`) fails unless the groups, listed once in CMakeLists.txt, are exactly the default modes, so a new mode must be put in a group |

Derivations: `docs/unit-tests`, section "End to end".

# Regression tests

Compare a *candidate* build against an unmodified *baseline* build on small,
fast runs (the whole suite takes a few minutes).

```
cmake -B build && cmake --build build -j                  # the candidate
cmake -B build-asan -DRH_SANITIZE=address,undefined && cmake --build build-asan -j
python3 tests/run_tests.py --baseline /path/to/upstream-tree --candidate . [--asan build-asan] [--exact]
```

CI compares every change with a build of its base commit (the target
branch before the change), in tolerance mode; results must match. A pull
request that changes results on purpose gets the label `changes-results`: then the
differences from the base are reported in the job summary instead of
failing (sanitizer, thread-count and memory checks still fail), and the PR
states what changed and by how much. CI also reports, without failing, the
differences from upstream RH at c95bdf6 (built without Fortran by
`tests/build_upstream.sh`): upstream is the reference we trust but check,
so every difference there needs an explanation in the log, either a known
numerical change or a fixed bug. On a pull request this report runs
only with the label `changes-results` or when the comparison with the base
fails: otherwise the results match the base, and so does their drift.
Pushes to `modernize` always report it. CI runs `2d/mem` on Linux only
(`--skip 2d/mem` on macOS, whose peak RSS is noisier). `--exact` is for refactors, with a build of
the branch's base (e.g. `modernize`) as the baseline. An upstream baseline
is built with:

```
git clone https://github.com/han-uitenbroek/RH upstream && git -C upstream checkout c95bdf6
tests/build_upstream.sh upstream
```

A build is given as a source tree with a CMake build in `build/`, as a CMake
build directory, or as a source tree built in place with the old makefiles
(upstream RH, the usual baseline). `rh` must be built (or, for an older base or
upstream, `rhf1d`, `rhsc2d` and `rhsc3d`): `--baseline-program` and
`--candidate-program` (`auto`, `old`, `rh`) choose per side, `auto` taking `rh`
if the build has it, so the comparison with the base of a pull request and with
upstream work across the switch. A build that has both (Q-73 c1) is compared
with `--baseline-program=old` (the candidate runs `rh`). Run `tests/run_tests.py --help` for the options.

`run_tests.py` needs Python 3.8 or newer (CI has 3.12) and uses only the standard
library, with the `rhtest` package like the end-to-end tests. Programs run with their output in
`log.log` under `/usr/bin/time` (`-v` on Linux, `-l` on macOS), whose `time.txt`
the memory case reads. Python's own `wait4` would not do: a child's
`ru_maxrss` starts at the resident size of its parent when it is forked, so
the suite's own memory would be a floor under every measurement.

| Case | What it covers |
|---|---|
| `1d/nostokes`, `fieldfree`, `fullstokes` | all Stokes modes (FIELD_FREE iterates in 1 record then solves in 4) |
| `1d/fullstokes_kurucz`, `fieldfree_kurucz` | the polarized Kurucz-line background of a Stokes run (P-15): the 500 G field, the list `Atoms/Kurucz/gf0400.10` through the run's own `kurucz.input`, `RLK_SCATTER`, `MAGNETO_OPTICAL`, 64 wavelengths 393.0-394.0 nm (written by the case) |
| `1d/crd` | no PRD lines |
| `1d/twoactive` | two active atoms |
| `1d/hydrostatic` | `HYDROSTATIC = TRUE` (needs `SOLVER = NG` and active hydrogen: `@H6_ACTIVE`) with Ng, `NG_ORDER = 2`: reaches `SolveLinearEq` (LU) from the hydrostatic equilibrium (534 calls) and from the Ng step of the 4th iteration (4 calls) (Q-95). About 1.7 s |
| `2d/small`, `3d/small`, `sph/small` | the other geometries, from the shipped examples |
| `2d/fieldfree`, `3d/fieldfree` | the polarized 2-D and 3-D formal solvers, with the long characteristics, on the `small` atmospheres with a field that varies across the columns (written by `make_field.py` into the work directory): field-free iterations, then polarized final solutions (`N_MAX_SCATTER`) |
| `2d/lcbezier` | `2d/fieldfree` with Bézier long characteristics (`S_INTERPOLATION_LONGCHAR = S_BEZIER3`), unpolarized in the iterations and polarized in the final solutions |
| `2d/fullstokes` | `2d/fieldfree` with the polarized formal solution inside the iteration (`STOKES_MODE = FULL_STOKES`); diverged before B-55 |
| `2d/mem` | peak memory on a tiled grid of 96 columns (buffers must not scale with Nspect) |
| `1d/kurucz_blank` | Kurucz list with a leading blank line (currently crashes upstream) |
| `1d/ray_field`, `1d/ray_ascii`, `2d/ray_negmux` | ray mode (Q-73 c): after a main run, ray mode of each side in the same directory (`rh --mode=ray`; the `solveray` program of a base with the old programs); the ray file, the ASCII table (`XDR_ENDIAN = FALSE`), the files the ray run changes and the main `spectrum.out` after it, against the baseline (`--exact-all`: every file; `--via-toml`: the candidate converts in ray mode). About 20 s; 3-D is not run |

Each case checks the candidate at 1 thread against the baseline, the candidate
at other thread counts (3 and 8 by default) against its own 1-thread result,
and (with `--asan`) that AddressSanitizer is clean at 1 thread and the
largest count (3-D at the largest count only: the code that runs only with
one thread is shared by all geometries). Outputs are compared per wavelength, relative
to the peak. The defaults are based on the noise of unmodified code against
itself (about 1e-11 in 1-D and 3-D, 2e-9 in the ill-conditioned 2-D
example), since floating-point sums depend on thread count. Use `--exact`
for changes that must not alter a single bit (memory management).
`--exact-all` (Q-70, phase 5 of the library track) also compares **every
regular file** of the 1-thread run directories with the baseline's, so that a change
of any output file shows (since Q-123 the candidate always runs converted TOML and writes
HDF5, so the output files are compared by value against the baseline's XDR files or HDF5
files, see `--via-toml` below; the scratch files and text files byte for byte): the cases and `2d/mem`, not the
files the harness writes (`log.log`, `time.txt`) nor `time.out` and `stats.toml` (excluded at the top of the run directory only).
The comparison fails when a run directory is missing or empty, or lacks `spectrum.out`; symlinks are
counted, not followed, and differ when on one side only or with other targets.
A file on one side only fails unless named in `--allow-missing NAME[,NAME...]`
(glob patterns). The comparisons at more threads are those of `--exact` (the
order of the records of `background.dat` and `brs.out`, and the spectra at the
1e-9 level, change from run to run there). The baseline must be a CMake build
of `modernize` or `chrysalis`: with an upstream baseline (built with its
makefiles) the option stops, since the set of files differs. The report has one
line per case (files compared, identical, differing, missing) and, under a
failure, each differing file with its size on both sides and the first
differing offset.

`--by-value` (Q-97, with `--exact-all`; needs numpy) compares by **value** every
file that `rhtest.quantities` reads, instead of byte for byte: `read_run()` turns a
run directory into `{key: Quantity}` (the HDF5 path of the schema in `docs/OUTPUT.md`,
e.g. `result/spectrum/I`, `state/atoms/CA/n`; an ndarray in the schema's dimension order
with its dimension names and units) from the XDR and raw files of a keyword run (geometry,
input, atmos, spectrum, flux, J, atom, pops, radrate, collrate, damping, opacity, metals,
molecules, pops_mol), and `compare_quantities()` compares two such dicts (names, dimension
names, shape, values with `np.array_equal`, NaN in the same places; the keys one side only
has are listed as *not compared* when the schema says so, else they fail). A failure names
the quantity and the first index by dimension name (`state/atoms/CA/n: 1 of 492 values
differ, first at [level_CA=2, depth=7]`). Scratch files (`background.dat`, `brs.out`,
`PRD_*.dat`, `Imu.dat`), the ray files and the text files stay byte-compared (their readers
are Q-98's and step 3's). Without the option the files of the same format are compared as
bytes as before, and a directory with `*.h5` files (HDF5, `/provenance` ignored) and the
pairs of different formats are compared by value; the HDF5 reader (`read_h5_run`) comes
with the writers (Q-99). On an unchanged build `--exact-all` and `--exact-all --by-value`
must agree: that is the self-test of the reader. A file that is there and does not parse
fails the comparison; a file that cannot be shaped because the file it needs is missing
(`geometry.out`, `atom.XX.out`, `atoms.input` for `metals.out`) stays byte-compared.
`tests/unit/test_quantities.py` (ctest `unit_quantities`, skipped without numpy) checks the
shapes against the schema on synthetic run directories of the three geometries, the
comparison and its failures, and that `docs/OUTPUT.md` is current (`python3 -m rhtest.schema`
in `tests/` prints the tables from `tests/rhtest/schema.py`).

**The candidate converts (Q-123).** `rh` reads no keyword file, so the candidate side of
`run_tests.py` always runs each case from the TOML document that its own converter writes
from the case's `keyword.input`: `rh-convert` of the candidate's build (Q-120; else
`rh --convert` of an earlier build) in the run directory (`converted.toml`, with the
messages in `convert.log`), then `rh -i converted.toml`. Both files are excluded from
the comparison, and a conversion that fails fails the case. A candidate without a
converter, or that is not `rh`, is refused. `--via-toml` (Q-72 c) is what this was
called when it was optional; it stays as a flag that does nothing.

What the baseline does depends on its build (`rhtest.tree.runs_keyword`). A baseline that
runs keyword files (upstream, the old programs, a build of `chrysalis` before Q-123) runs
`keyword.input` directly, as before: **`--exact-all` is then "each regression case from
converted TOML, identical by value to the same case from `keyword.input`"** (HDF5 of the
candidate against the XDR files of the baseline, the quantities of the output schema bit
for bit; the files with no quantity byte for byte). This is what `--exact-all --via-toml`
was; the cross-format comparison needs numpy. A baseline from Q-123 on cannot run a
keyword file: its inputs are converted too, with the **candidate's** converter, and run
with `-i converted.toml` (in ray mode `converted_ray.toml`), so both sides write HDF5 and
`compare_dirs` compares HDF5 with HDF5 (`result.h5` counts as the required spectrum).
`--baseline-converted` (Q-121) does that for a baseline that runs keyword files too (a
`chrysalis` before Q-123 can read TOML); a baseline that cannot read TOML (upstream, the
old programs, a build from before Q-72) is refused with the reason. With
`--reuse-baseline` the key of a saved baseline call has the sha256 of the converter binary
and its arguments in it, so a changed converter runs the baseline again (for
`rh --convert` that is the candidate's `rh`, so every change of the candidate does). The
`non_ice` case, whose generating run needs an XDR `molecules.out` for a keyword side, takes
the perturbed `state.h5` for both sides. Against an upstream baseline (a build without
`CMakeCache.txt`) the `non_ice` case is not run (Q-127): upstream segfaults in it, so there
is nothing to compare. Self-test: a build of the same tree as baseline and candidate passes
`--exact-all` (the baseline is converted too, as `--baseline-converted` does).

`run_stress.py` runs keyword files and reads the XDR outputs (`analyze_run.py`), and
`make_references.sh` and `se_residual.py` read them too: they need a build that runs
keyword files (upstream, or the tag `keyword-final`); `run_stress.py` stops with a message
for a build that does not.

The log, `keyword.input` and timing of the runs behind every failure (both
sides of a comparison, in subdirectories named like the run directories; for
a failure raised as an error, every run of its case) are kept in
`WORK/failed/` (CI uploads them as an artifact), since run directories are
reused by later cases.

Running the suite with the same unmodified tree as baseline and candidate is
a useful self-test: everything passes except `1d/kurucz_blank`, which exposes
the upstream segfault.

## Stress, convergence and performance cases

`run_tests.py` stops every case after 4 iterations. `run_stress.py` runs
strongly NLTE problems **to convergence** (`--set conv`, 22 cases, 6 more on Bifrost cuts) or for a
fixed number of iterations on large multi-D grids (`--set perf`), on one or
more builds, and reports iterations, final population change, trend
(monotone / oscillating / stalled), wall time, peak memory, and the population
and spectrum differences between builds.

```
python3 tests/run_stress.py --tree upstream=/path/to/upstream --tree candidate=. \
    --set conv --jobs 8 --work /large/scratch/rh-stress
python3 tests/run_stress.py --list          # the cases and what each one exposes
```

The cases include known failures (non-convergence, crashes, wrong answers);
the case table in the script groups them by what they expose. 1-D cases run on
1 thread so that builds compare without summation-order noise. Multi-D
atmospheres are generated by `make_perturbed_atmos.py` (FAL-C with a
corrugated transition region and velocity field); `atmos/` holds two dynamic
1-D models. `run_stress.py` needs Python 3.8 or newer and the standard library only (`analyze_run.py`, which it calls, needs numpy). It needs GNU
`/usr/bin/time`. `--only` takes a `grep -E` pattern and is matched by `grep`. `analyze_run.py` does the log parsing and population comparison; it and
`compare_spectra.py` read the binary outputs with `rhtest.output` and keep numpy for the analysis.
`se_residual.py RUNDIR` checks the end point of a run in any geometry: the
residual of the plain rate equations, with the radiative rates RH wrote for
the final formal solution, at every point and level. It should be of order
`ITER_LIMIT` after convergence (needs `RADRATE_OUTPUT`, `COLLRATE_OUTPUT` and
`STOKES_MODE = NO_STOKES`). It reads XDR files, so the run is one of upstream or of
the tag `keyword-final`; `make_references.sh` likewise.
Use a `--work` directory on a large filesystem: PRD runs write GB-sized
scratch files.

### Realistic atmospheres: Bifrost

The `bf_` cases use cuts of a Bifrost snapshot (Carlsson et al. 2016, A&A
585, A4: en024048_hion, snapshot 385, the FITS cubes of lgtg, lgne, ux, uy,
uz, bx, by, bz and lgn1..lgn6). The data are not distributed with RH and these
cases do not run on GitHub: download the cubes and point the script at them,

```
python3 tests/run_stress.py --tree candidate=. --bifrost /path/to/en024048_hion/atmos --only _bf_
```

(or set `RH_BIFROST_DIR`); without it they are skipped. `make_bifrost_atmos.py`
cuts the snapshot to z = -0.5 ... 3 Mm (every second point, 89 heights) as a
1-D column, a 2-D row or a 3-D box. RH's horizontal boundaries are periodic
(3-D allows nothing else; fixed 2-D boundaries need the incoming intensity at
every wavelength), and so is the snapshot: a full row or the whole box sampled
every S-th point, S a divisor of 504, stays periodic; a window does not and is
used for timing only. Ca II runs in CRD: with PRD the iteration diverges in
these moving atmospheres (B-29), which the `_prd` cases reproduce.
