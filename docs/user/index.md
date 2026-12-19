# RH

RH is a code for radiative transfer in stellar and solar atmospheres. It solves the
statistical equilibrium of multi-level atoms and molecules together with the transfer
equation (NLTE), with partial redistribution (PRD) in lines and with polarization, in
plane-parallel 1-D atmospheres, in 2-D and 3-D atmospheres, and column by column in a
3-D cube. It was written by Han Uitenbroek; this version is maintained at
[NCAR/RH](https://github.com/NCAR/RH).

```{toctree}
:maxdepth: 2

intro
install
```

## Status of this manual

This manual is being written. More pages follow: a tutorial, the running of `rh`, the
configuration reference, the input files, the output files, the Python package and the C
library.

The design documents of the code are not part of this manual. They are in the `docs/`
folder of the repository:

- [LIBRARY.md](https://github.com/NCAR/RH/blob/modernize/docs/LIBRARY.md): the library and its design
- [SOLVER.md](https://github.com/NCAR/RH/blob/modernize/docs/SOLVER.md): the solvers
- [CONFIG.md](https://github.com/NCAR/RH/blob/modernize/docs/CONFIG.md): the TOML configuration
- [OUTPUT.md](https://github.com/NCAR/RH/blob/modernize/docs/OUTPUT.md): the HDF5 output files
- [PYTHON.md](https://github.com/NCAR/RH/blob/modernize/docs/PYTHON.md): the Python bindings
- [MODERNIZATION.md](https://github.com/NCAR/RH/blob/modernize/docs/MODERNIZATION.md): the log of the changes made to the code
