/* ------- file: -------------------------- h5result.c ----------------

	   Version:       rh2.0, 3-D Cartesian (rh_io_geom3d, Q-99)

	   The geometry's part of result.h5 (docs/OUTPUT.md): the rays, the
	   coordinates and velocities of the grid, and the flux in the
	   z-direction per column. The values of geometry.out and flux.out,
	   to the bit. The grid has regular x and y: geometry.out has dx and
	   dy only, and the coordinates written here are i * dx and j * dy
	   (marked as synthesized).

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "constant.h"
#include "error.h"
#include "state.h"
#include "h5out.h"

/* ------- begin -------------------------- h5Coordinates_3D ------ */

/* the coordinates x, y (synthesized from dx and dy) and z (of every file that holds a quantity in space) */
void h5Coordinates_3D(RHState *rh, Geometry *geometry, H5Out *out)
{
	const Grid *grid = geometry->grid;
	double     *x, *y;
	int         k;

	(void) rh;
	x = (double *) mallocOrAbort((size_t) grid->Nx * sizeof(double));
	y = (double *) mallocOrAbort((size_t) grid->Ny * sizeof(double));
	for (k = 0; k < grid->Nx; k++) x[k] = k * grid->dx;
	for (k = 0; k < grid->Ny; k++) y[k] = k * grid->dy;
	/* (the attribute once: a file that is added to declares its coordinates again) */
	if (h5outCoord(out, "x", (size_t) grid->Nx, x, "m", "x coordinate")) h5outAttrString(out, "x", "synthesized", "from dx");
	if (h5outCoord(out, "y", (size_t) grid->Ny, y, "m", "y coordinate")) h5outAttrString(out, "y", "synthesized", "from dy");
	free(x);
	free(y);
	h5outCoord(out, "z", (size_t) grid->Nz, grid->z, "m", "z coordinate (height)");
}
/* ------- end ---------------------------- h5Coordinates_3D ------ */

/* ------- begin -------------------------- h5ResultGeometry_3D ---- */

void h5ResultGeometry_3D(RHState *rh, Geometry *geometry, H5Out *out)
{
	const Grid *grid = geometry->grid;

	h5outDim(out, "ray", (size_t) geometry->rays->Nrays);
	h5outAttrF64(out, "atmosphere", "dx", grid->dx);
	h5outAttrF64(out, "atmosphere", "dy", grid->dy);

	h5outF64(out, "rays/mu_x", "ray", geometry->rays->mux, "1", "direction cosine along x");
	h5outF64(out, "rays/mu_y", "ray", geometry->rays->muy, "1", "direction cosine along y");
	h5outF64(out, "rays/mu_z", "ray", rh->model->rays.muz, "1", "direction cosine along z (towards the observer)");
	h5outF64(out, "rays/wmu", "ray", geometry->rays->wmu, "1", "angle quadrature weight");

	h5outF64(out, "atmosphere/v_x", "z,y,x", grid->vx, "m s^-1", "velocity along x");
	h5outF64(out, "atmosphere/v_y", "z,y,x", grid->vy, "m s^-1", "velocity along y");
	h5outF64(out, "atmosphere/v_z", "z,y,x", grid->vz, "m s^-1", "velocity along z");
}
/* ------- end ---------------------------- h5ResultGeometry_3D ---- */

/* ------- begin -------------------------- h5ResultFlux_3D -------- */

void h5ResultFlux_3D(RHState *rh, H5Out *out)
{
	int          Nrays = rh->model->rays.Nrays, Nplane = rh->solver->geometry->grid->Nplane, Nspect = rh->model->spectrum.Nspect;
	int          k, mu, nspect;
	double      *flux, *wmuz;
	H5OutStream *stream;

	/* --- As writeFlux_3D, the same sums in the same order -- --------- */

	wmuz = (double *) mallocOrAbort((size_t) Nrays * sizeof(double));
	for (mu = 0; mu < Nrays; mu++)
		wmuz[mu] = rh->model->rays.muz[mu] * rh->model->rays.wmu[mu];

	/* --- a wavelength at a time into the dataset, no array of all of them -- */

	flux   = (double *) mallocOrAbort((size_t) Nplane * sizeof(double));
	stream = h5outF64Stream(out, "spectrum/flux", "lambda,y,x", 1, "W m^-2 Hz^-1", "flux, 2 pi sum_mu I mu wmu");
	for (nspect = 0; nspect < Nspect; nspect++) {
		memset(flux, 0, (size_t) Nplane * sizeof(double));
		for (mu = 0; mu < Nrays; mu++) {
			for (k = 0; k < Nplane; k++)
				flux[k] += rh->solver->radiation.I[nspect * Nrays + mu][k] * wmuz[mu];
		}
		for (k = 0; k < Nplane; k++) flux[k] *= 2.0 * PI;
		h5outStreamWrite(stream, (size_t) nspect, flux);
	}
	h5outStreamClose(stream);
	free(wmuz);
	free(flux);
}
/* ------- end ---------------------------- h5ResultFlux_3D -------- */
