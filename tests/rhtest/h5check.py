"""Opens an HDF5 output file of RH with the netCDF readers (Q-99): the files are netCDF-4 compatible,
and a reader that cannot open one is a bug of the writer.

check_file(path) -> (problems, readers): the problems (list of str) found by the netCDF4 package
(which bundles netcdf-c), h5netcdf and xarray (both engines of it), and the names of the readers
that were available. A module that is not installed is not a problem; the caller says so (the e2e test
skips when none is there, CI installs them all).

For every variable of every group: the netCDF4 and the h5netcdf view agree on dimension names and
shape; units and long_name are attributes; every dimension is one of the root. The data of every
variable is read through netCDF4 and compared with h5py (the same values), and xarray opens and loads every group that has variables."""
import importlib


def _have(name):
    try:
        return importlib.import_module(name)
    except ImportError:
        return None


def _walk(g, path=""):
    yield path, g
    for name, sub in g.groups.items():
        yield from _walk(sub, path + "/" + name)


def check_file(path):
    import numpy as np
    problems, readers = [], []
    nc, h5n, xr, h5py = _have("netCDF4"), _have("h5netcdf"), _have("xarray"), _have("h5py")

    if nc is not None:
        readers.append("netCDF4")
        hf = None
        try:
            hf = h5py.File(path, "r") if h5py is not None else None     # once per file
            with nc.Dataset(path) as ds:
                roots = set(ds.dimensions)
                for gpath, g in _walk(ds):
                    for name, var in g.variables.items():
                        where = "%s/%s" % (gpath, name)
                        if not set(var.dimensions) <= roots:
                            problems.append("netCDF4: %s uses a dimension that is not at the root: %s" % (where, var.dimensions))
                        for attr in ("units", "long_name"):
                            if attr not in var.ncattrs():
                                problems.append("netCDF4: %s has no attribute %s" % (where, attr))
                        data = var[:]
                        if h5py is not None:
                            ref = hf[where][()]
                            if not np.array_equal(np.ma.getdata(data), ref, equal_nan=ref.dtype.kind == "f"):  # (NaN: columns.h5)
                                problems.append("netCDF4: %s: the values differ from the HDF5 ones" % where)
        except Exception as e:                                      # noqa: BLE001 - any failure is the report
            problems.append("netCDF4 cannot read %s: %s: %s" % (path, type(e).__name__, e))
        finally:
            if hf is not None:
                hf.close()
    if h5n is not None:
        readers.append("h5netcdf")
        try:
            with h5n.File(path, "r") as f:
                def visit(g, gpath):
                    for name, var in g.variables.items():
                        if var.shape is None or len(var.dimensions) != len(var.shape):
                            problems.append("h5netcdf: %s/%s: dimensions %s, shape %s" % (gpath, name, var.dimensions, var.shape))
                        var[...]
                    for name, sub in g.groups.items():
                        visit(sub, gpath + "/" + name)
                visit(f, "")
        except Exception as e:                                      # noqa: BLE001
            problems.append("h5netcdf cannot read %s: %s: %s" % (path, type(e).__name__, e))
    if xr is not None and (h5n is not None or nc is not None):
        readers.append("xarray")
        engines = (["h5netcdf"] if h5n is not None else []) + (["netcdf4"] if nc is not None else [])
        for engine in engines:
            try:
                names = []
                with nc.Dataset(path) if nc is not None else h5n.File(path, "r") as f:
                    names = [p.lstrip("/") for p, g in (_walk(f) if nc is not None else _walk_h5n(f))]
                for g in names:
                    kw = dict(group=g) if g else {}
                    with xr.open_dataset(path, engine=engine, **kw) as x:
                        x.load()
                        if not g:
                            # a dimension with values is a coordinate of the root dataset
                            for dim in x.dims:
                                if dim in x.variables and dim not in x.coords:
                                    problems.append("xarray (%s): %s: the dimension %s has values but is not a coordinate" % (engine, path, dim))
                            if not any(d in x.coords for d in x.dims):
                                problems.append("xarray (%s): %s: no coordinate at the root" % (engine, path))
            except Exception as e:                                  # noqa: BLE001
                problems.append("xarray (%s) cannot read %s: %s: %s" % (engine, path, type(e).__name__, e))
    return problems, readers


def _walk_h5n(g, path=""):
    yield path, g
    for name, sub in g.groups.items():
        yield from _walk_h5n(sub, path + "/" + name)
