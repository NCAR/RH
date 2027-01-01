#!/usr/bin/env python3
"""Write a small cube of columns in the layout of RH 1.5D (helita) from Atmos/FALC_82.atmos (Q-89).

usage: make_column_cube.py OUT.h5 [--src DIR] [--nx 3] [--ny 4] [--nt 2] [--nhydr 6|1] [--field]
                           [--bad X,Y] [--units] [--bottom-first] [--z-per-column] [--no-ne]
                           [--boundary-top N] [--boundary-bottom N] [--f4] [--neg-vturb] [--hot-top N]

The cube is SI, (nt, nx, ny, nz) with z fastest and the top of the atmosphere at index 0, z decreasing.
Every column is the FAL-C column with a smooth perturbation of the temperature (a few per cent) and a
vertical velocity of a few km/s that is never 0 (so that every column is moving and the wavelength grid
of the model is the same for the cube and for each column alone); snapshot 1 is perturbed more than snapshot 0.
--bad X,Y makes that column fail to converge: its temperature alternates between twice and half the value
at neighbouring depth points (the "jagged" atmosphere of the solver tests).
--field adds B_x, B_y, B_z (has_B = 1), --nhydr 1 the total hydrogen density only. --units adds the
`units` attributes, --bottom-first writes z increasing (a cube that must be refused), --z-per-column
writes z as (nt, nx, ny, nz), --no-ne leaves out the electron density (must be refused), --f4 writes the
arrays as float32 (the rest of the data stays double), --neg-vturb sets velocity_turbulent of column (0, 1) at depth point 5 to
-500 m/s (must be refused). --hot-top N prepends N points above every column (nz + N depth points), a "corona" with
T = 1.2e5 K (at the lowest of them) rising by 2e4 K per point upwards, ne and nH falling by a factor of 0.8 per point, the
heights continuing at the spacing of the top interval, and vertical velocity, microturbulence and field those of the
top point of the column (so that the velocities stay within the range of the rest of the column: the moving flag and the
wavelength grid are those of the column without them); the depth cut of tests/e2e/columns_depthcut.py drops them.

No file of RH 1.5D is used or copied: the data are made here, from the FAL-C file of this repository.
`write_cube` is the function that the e2e tests import."""
import argparse
import os

import numpy as np

AMU = 1.66053906660e-27      # kg
WGHT_PER_H = 1.4             # mean mass per hydrogen atom, in AMU (FAL-C)


def read_falc(path):
    """(lg column mass [g cm^-2], T, ne [cm^-3], v [km/s], vturb [km/s], nH [6][Ndep] cm^-3) of a MULTI file."""
    rows = [ln.split() for ln in open(path) if ln.strip() and not ln.lstrip().startswith("*")]
    ndep = int(rows[3][0])
    body = np.array([[float(t) for t in r] for r in rows[4:4 + ndep]])
    nh = np.array([[float(t) for t in r] for r in rows[4 + ndep:4 + 2 * ndep]])
    return body[:, 0], body[:, 1], body[:, 2], body[:, 3], body[:, 4], nh.T


def height_scale(lgm, nh):
    """z [m], top first, from the column mass and the hydrogen density: dz = -dm / rho (a hydrostatic-like scale, enough
    for a test atmosphere; z = 0 at the bottom)."""
    m = 10.0 ** lgm * 10.0                          # kg m^-2
    rho = WGHT_PER_H * AMU * nh.sum(axis=0) * 1e6   # kg m^-3
    dz = (m[1:] - m[:-1]) / (0.5 * (rho[1:] + rho[:-1]))
    z = np.concatenate([np.cumsum(dz[::-1])[::-1], [0.0]])
    return z


def prepend_hot(d, n):
    """The arrays of column_data with n points above the top (index 0) of every column: a hot, thin, static-looking
    corona. z (nz,) stays the same for every column; the others are (nt, nx, ny, nz) or (nt, 6, nx, ny, nz)."""
    z = d["z"]
    age = np.arange(n, 0, -1)                           # steps above the old top, top point first
    d["z"] = np.concatenate([z[0] + age * (z[0] - z[1]), z])
    hot = 1.2e5 + 2.0e4 * (age - 1)                     # K, rising upwards
    fall = 0.8 ** age
    for k, v in list(d.items()):
        if k == "z":
            continue
        top = v[..., 0:1]                               # the top point of each column
        if k == "temperature":
            pre = np.broadcast_to(hot, top.shape[:-1] + (n,))
        elif k in ("electron_density", "hydrogen_populations"):
            pre = top * fall
        else:                                           # velocity_z, velocity_turbulent, B_x, B_y, B_z
            pre = np.broadcast_to(top, top.shape[:-1] + (n,))
        d[k] = np.concatenate([pre, v], axis=-1)


def column_data(src, nx, ny, nt, bad=(), field=False, hot_top=0):
    lgm, T0, ne0, v0, vt0, nh0 = read_falc(src)
    nz = len(T0)
    z = height_scale(lgm, nh0)
    T = np.empty((nt, nx, ny, nz))
    v = np.empty((nt, nx, ny, nz))
    ramp = np.clip((np.arange(nz)[::-1] - 20) / 40.0, 0.0, 1.0)     # 0 in the deep layers, 1 high up
    for t in range(nt):
        for x in range(nx):
            for y in range(ny):
                ph = 0.9 * x + 1.7 * y + 0.5 * t
                T[t, x, y] = T0 * (1.0 + (0.02 + 0.015 * t) * np.sin(ph) * (1.0 - 0.5 * ramp))
                amp = (1.5 + 0.7 * t) * (1.0 + 0.2 * np.cos(2.3 * x + y))
                v[t, x, y] = 1.0e3 * (amp * ramp * np.sin(ph + 0.4) + 0.35 * np.sign(np.cos(ph)) + 0.05 * x + 0.02 * y)  # m s^-1
                if (x, y) in bad:
                    T[t, x, y] = T0 * np.where(np.arange(nz) % 2 == 0, 2.0, 0.5)
    vt = np.broadcast_to(vt0 * 1e3, (nt, nx, ny, nz)).copy()        # m s^-1
    ne = np.broadcast_to(ne0 * 1e6, (nt, nx, ny, nz)).copy()        # m^-3
    nh = np.broadcast_to((nh0 * 1e6)[None, :, None, None, :], (nt, 6, nx, ny, nz)).copy()     # m^-3
    out = dict(temperature=T, velocity_z=v, velocity_turbulent=vt, electron_density=ne, hydrogen_populations=nh, z=z)
    if field:
        B = np.empty((nt, nx, ny, nz))
        for t in range(nt):
            for x in range(nx):
                for y in range(ny):
                    B[t, x, y] = 0.04 * (1.0 + 0.3 * np.sin(x + 2 * y + t)) * np.clip(ramp + 0.2, 0.2, 1.0)
        out["B_x"] = B * 0.6
        out["B_y"] = B * 0.3
        out["B_z"] = B * 0.7
    if hot_top > 0:
        prepend_hot(out, hot_top)
    return out


def write_cube(path, src, nx=3, ny=4, nt=2, nhydr=6, field=False, bad=(), units=False, bottom_first=False, z_per_column=False,
               no_ne=False, boundary_top=0, boundary_bottom=1, f4=False, neg_vturb=False, hot_top=0):
    import h5py
    d = column_data(src, nx, ny, nt, bad=bad, field=field, hot_top=hot_top)
    if neg_vturb:
        d["velocity_turbulent"][:, 0, 1, 5] = -500.0           # column (0, 1), depth point 5, every snapshot
    nz = d["z"].size
    flt = np.float32 if f4 else np.float64
    z = d["z"][::-1].copy() if bottom_first else d["z"]
    with h5py.File(path, "w") as f:
        for name in ("temperature", "velocity_z", "velocity_turbulent", "electron_density", "B_x", "B_y", "B_z"):
            if name not in d or (name == "electron_density" and no_ne):
                continue
            ds = f.create_dataset(name, data=d[name].astype(flt if name != "electron_density" else np.float64))
            if units:
                ds.attrs["units"] = {"temperature": "K", "velocity_z": "m s^-1", "velocity_turbulent": "m/s",
                                     "electron_density": "m^-3"}.get(name, "T")
        nh = d["hydrogen_populations"]
        if nhydr == 1:
            nh = nh.sum(axis=1, keepdims=True)
        ds = f.create_dataset("hydrogen_populations", data=nh.astype(flt))
        if units:
            ds.attrs["units"] = "m^-3"
        zz = np.broadcast_to(z, (nt, nx, ny, nz)).copy() if z_per_column else np.broadcast_to(z, (nt, nz)).copy()
        ds = f.create_dataset("z", data=zz.astype(np.float64))
        if units:
            ds.attrs["units"] = "m"
        f.create_dataset("x", data=np.arange(nx) * 100.0e3)
        f.create_dataset("y", data=np.arange(ny) * 100.0e3)
        f.create_dataset("snapshot_number", data=np.array([100 + 5 * t for t in range(nt)], dtype=np.int32))
        f.attrs["has_B"] = np.int32(1 if field else 0)
        f.attrs["boundary_top"] = np.int32(boundary_top)
        f.attrs["boundary_bottom"] = np.int32(boundary_bottom)
        f.attrs["description"] = "test cube of tests/make_column_cube.py (FAL-C, perturbed)"


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("out")
    p.add_argument("--src", default=os.path.join(os.path.dirname(here), "Atmos", "FALC_82.atmos"))
    p.add_argument("--nx", type=int, default=3)
    p.add_argument("--ny", type=int, default=4)
    p.add_argument("--nt", type=int, default=2)
    p.add_argument("--nhydr", type=int, default=6, choices=(1, 6))
    p.add_argument("--field", action="store_true")
    p.add_argument("--bad", default="", help="X,Y of a column that fails")
    p.add_argument("--units", action="store_true")
    p.add_argument("--bottom-first", action="store_true")
    p.add_argument("--z-per-column", action="store_true")
    p.add_argument("--no-ne", action="store_true")
    p.add_argument("--boundary-top", type=int, default=0)
    p.add_argument("--boundary-bottom", type=int, default=1)
    p.add_argument("--f4", action="store_true")
    p.add_argument("--neg-vturb", action="store_true")
    p.add_argument("--hot-top", type=int, default=0, help="prepend N hot points above every column")
    a = p.parse_args()
    bad = (tuple(int(t) for t in a.bad.split(",")),) if a.bad else ()
    write_cube(a.out, a.src, a.nx, a.ny, a.nt, a.nhydr, a.field, bad, a.units, a.bottom_first, a.z_per_column, a.no_ne,
               a.boundary_top, a.boundary_bottom, a.f4, a.neg_vturb, a.hot_top)


if __name__ == "__main__":
    main()
