# tests/fixtures

Checked-in outputs of keyword runs of `rh` (Q-122). The test suite no longer makes `rh` read keyword files or write XDR files, but the tests of the converter (`tests/e2e/convert*.py`) convert the XDR files that a keyword run
left (J.dat, pops.CA.out, spectrum.out, ray files, ...) to HDF5 with `rh-convert --to-state`. These are those files.

`keyword_runs/<name>/` holds outputs only. The inputs (keyword.input, atoms.input, molecules.input, ray.input, the
field file) are what `tomlcases.setup(..., "legacy")` writes again, deterministically; `tests/rhtest/fixtures.py`
(`make_dir`, `copy_fixture`) builds a run directory from the two, and its table `FIXTURES` is the single description
of what each fixture is (case of `tests/rhtest/tomlcases.py`, keyword edit, files). A fixture is the output of exactly
those inputs: change an input or a case and the fixtures must be made again.

| fixture | case and keyword edit | files | read by |
|---|---|---|---|
| `1d` | 1-D, Ca II active, with a magnetic field (`tomlcases` "1d") | J.dat, radrate.CA.out, pops.CA.out, spectrum.out, atmos.out, geometry.out, flux.out, input.out | convert_to_state, convert_to_result, convert_to_rays, convert_program |
| `1d_rays` | ray mode on `1d`: `ray.input` "0.5 / 3 / 10 100 200" and "0.8 / 0" | spectrum_0.50, spectrum_0.80 | convert_to_rays |
| `1d_nofield` | `1d_nofield` | pops.CA.out, spectrum.out, atmos.out, geometry.out, flux.out, input.out (no J.dat) | convert_to_rays |
| `1d_nofield_rays` | ray mode: "0.5 / 2 / 10 100" | spectrum_0.50 | convert_to_rays |
| `1d_prd` | `1d` with PRD_ANGLE_DEP = PRD_ANGLE_DEP and NRAYS = 3 | as `1d_nofield` | convert_to_result |
| `2d` | 2-D (`2d`, SET_GL_3X2) | as `1d_nofield` | convert_to_result, convert_to_rays |
| `2d_rays` | ray mode: "-0.5 0.5 / 2 / 10 100" and "0.3 0.9 / 0" | spectrum_-0.50_0.50, spectrum_0.30_0.90 | convert_to_rays |
| `3d_run` | 3-D (`3d_run`), N_MAX_ITER = 2 and ANGLE_SET = SET_GL_1X1 (one angle: the 3-D spectrum.out is the size) | as `1d_nofield` | convert_to_result, convert_to_rays |
| `3d_run_rays` | ray mode: "0.3 0.4 / 2 / 10 100" | spectrum_0.30_0.40 | convert_to_rays |

The fixtures without J.dat (all but `1d`) convert the results only (no state file: J.dat and the rates are what a state
file needs); `convert_to_rays.py` then restarts its TOML ray runs from the state.h5 of a TOML run of the main case.

Sizes (bytes): `1d` 276572, `1d_rays` 22596, `1d_nofield` 35440, `1d_nofield_rays` 4940, `1d_prd` 53900, `2d` 146624,
`2d_rays` 21648, `3d_run` 472468, `3d_run_rays` 78620; 1113956 in all.

## How they were made

`make_keyword_fixtures.py` runs each case with an `rh` that still reads keyword files and writes XDR files, in a scratch
directory, and copies the files named in `FIXTURES` (the ray fixtures: after the main run, with the Ca II populations
restarted from its pops.CA.out, one `rh --mode=ray` per ray). The fixtures here were made on 2026-12-16 with the build
of the Q-122 branch (git `7a2981d` plus the uncommitted Q-122 changes: `rh` of that build still read keyword files
when RH_REFUSE_KEYWORD was not set), on one thread, with:

```
env -u RH_REFUSE_KEYWORD python3 tests/fixtures/make_keyword_fixtures.py --legacy build/rh --src .
```

They can be made again only with a build that still reads keyword files and writes XDR files (the tag `keyword-final`
or an earlier one): `rh` reads TOML only and writes HDF5 only since Q-123 (the XDR writers are in `rh_convert`,
which only the unit tests link). The conversions check the files against the inputs (the atmosphere, the wavelength grid, the
rays, the flux, input.out), so a fixture that no longer matches its inputs fails the tests with a message that says so.
