# Introduction

## What RH computes

RH computes radiative transfer in a stellar or solar atmosphere that is given as input:
temperature, electron density, velocity, microturbulence and hydrogen density as a
function of position, and optionally a magnetic field. For multi-level atoms and molecules it solves the statistical equilibrium
equations together with the transfer equation, without assuming local thermodynamic
equilibrium (NLTE). It handles partial redistribution (PRD) of the scattered photons in
lines and the transfer of polarized light. The results are the emergent spectrum, and
optionally the level populations, the radiation field and the opacities.

The geometry of the atmosphere is one of

- `plane_1d`: a plane-parallel atmosphere;
- `plane_2d`: a 2-D atmosphere; the horizontal boundary, periodic or fixed, is set in the atmosphere file;
- `plane_3d`: a 3-D atmosphere, periodic in both horizontal directions;
- `columns`: a 3-D cube, solved as an independent plane-parallel atmosphere for each column.

The physics is described in the papers, not in this manual; the canonical reference is
Uitenbroek (2001), see [How to cite](#how-to-cite).

## What changed from RH 2

This is RH 3. Compared with RH 2:

- There is one program, `rh`. It runs one of the geometries above in one of three modes,
  chosen with `--geometry=` and `--mode=` or by `run.geometry` and `run.mode` in the
  configuration file: `run` (the default), `ray` (one ray of a converged model) and
  `gcheck` (the checks of the map G). It replaces the programs `rhf1d`, `rhsc2d`, `rhsc3d`,
  `gcheck_*d` and `solveray_*d`.
- `rh` is configured by a TOML file (`run.toml` by default), not by `keyword.input`.
  `rh-convert` converts a keyword setup into a TOML file; `rh` refuses a keyword file.
  For running an old keyword setup unchanged, the git tag `keyword-final` is the last
  commit whose `rh` reads keyword files.
- `rh` writes its output as HDF5 files, not as XDR files. `rhanalyze` reads the HDF5 files
  and the XDR files of old runs.
- The code is also a shared C library, `librh`, with the header `<rh/rh.h>`, and a Python
  package, `rh`, that uses it.

## How to cite

The canonical reference for RH is Uitenbroek, H. 2001, ApJ, 557, 389
(ADS: [2001ApJ...557..389U](https://ui.adsabs.harvard.edu/abs/2001ApJ...557..389U/abstract),
DOI: [10.1086/321659](http://dx.doi.org/10.1086/321659)).

## Terms of use

The terms of use of RH are not settled yet (see the repository's issue [Q-30](https://github.com/NCAR/RH/issues/391)).

## The RH 2 manual

The repository contains the manual of RH 2 as `docs/rhmanual.pdf`. It is outdated: it
describes RH 2, with its keyword files and its separate programs. Its description of the
input file formats is still the only one until this manual covers them.
