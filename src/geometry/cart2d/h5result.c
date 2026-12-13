/* ------- file: -------------------------- h5result.c ----------------

	   Version:       rh2.0, 2-D Cartesian (rh_io_geom2d, Q-99)

	   The geometry's part of result.h5 (docs/OUTPUT.md): the rays, the
	   coordinates and velocities of the x-z plane, and the flux in the
	   z-direction per column. The values of geometry.out and
	   flux.out, to the bit.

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

/* ------- begin -------------------------- h5Coordinates_2D ------ */

/* the coordinates x and z (of every file that holds a quantity in space) */
void h5Coordinates_2D(RHState *rh, Geometry *geometry, H5Out *out)
{
	const Grid *grid = geometry->grid;

	(void) rh;
	h5outCoord(out, "x", (size_t) grid->Nx, grid->x, "m", "x coordinate");
	h5outCoord(out, "z", (size_t) grid->Nz, grid->z, "m", "z coordinate (height)");
}
/* ------- end ---------------------------- h5Coordinates_2D ------ */

/* ------- begin -------------------------- h5ResultGeometry_2D ---- */

void h5ResultGeometry_2D(RHState *rh, Geometry *geometry, H5Out *out)
{
	const Grid *grid = geometry->grid;

	(void) grid;
	h5outDim(out, "ray", (size_t) geometry->rays->Nrays);

	h5outF64(out, "rays/mu_x", "ray", geometry->rays->mux, "1", "direction cosine along x");
	h5outF64(out, "rays/mu_y", "ray", geometry->rays->muy, "1", "direction cosine along y");
	h5outF64(out, "rays/mu_z", "ray", rh->model->rays.muz, "1", "direction cosine along z (towards the observer)");
	h5outF64(out, "rays/wmu", "ray", geometry->rays->wmu, "1", "angle quadrature weight");

	h5outF64(out, "atmosphere/v_x", "z,x", grid->vx, "m s^-1", "velocity along x");
	h5outF64(out, "atmosphere/v_z", "z,x", grid->vz, "m s^-1", "velocity along z");
}
/* ------- end ---------------------------- h5ResultGeometry_2D ---- */

/* ------- begin -------------------------- h5ResultFlux_2D -------- */

void h5ResultFlux_2D(RHState *rh, H5Out *out)
{
	int          Nrays = rh->model->rays.Nrays, Nx = rh->solver->geometry->grid->Nx, Nspect = rh->model->spectrum.Nspect;
	int          k, mu, nspect;
	double      *flux, *wmuz;
	H5OutStream *stream;

	/* --- As writeFlux_2D, the same sums in the same order -- --------- */

	wmuz = (double *) mallocOrAbort((size_t) Nrays * sizeof(double));
	for (mu = 0; mu < Nrays; mu++)
		wmuz[mu] = rh->model->rays.muz[mu] * rh->model->rays.wmu[mu];

	/* --- a wavelength at a time into the dataset, no array of all of them -- */

	flux   = (double *) mallocOrAbort((size_t) Nx * sizeof(double));
	stream = h5outF64Stream(out, "spectrum/flux", "lambda,x", 1, "W m^-2 Hz^-1", "flux, 2 pi sum_mu I mu wmu");
	for (nspect = 0; nspect < Nspect; nspect++) {
		memset(flux, 0, (size_t) Nx * sizeof(double));
		for (mu = 0; mu < Nrays; mu++) {
			for (k = 0; k < Nx; k++)
				flux[k] += rh->solver->radiation.I[nspect * Nrays + mu][k] * wmuz[mu];
		}
		for (k = 0; k < Nx; k++) flux[k] *= 2.0 * PI;
		h5outStreamWrite(stream, (size_t) nspect, flux);
	}
	h5outStreamClose(stream);
	free(wmuz);
	free(flux);
}
/* ------- end ---------------------------- h5ResultFlux_2D -------- */
