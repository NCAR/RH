/* ------- file: -------------------------- h5result.c ----------------

	   Version:       rh2.0, 1-D plane-parallel (rh_io_geom1d, Q-99)

	   The geometry's part of result.h5 (docs/OUTPUT.md): the rays, the
	   depth scales and the velocity along z, and the flux in the
	   z-direction. The values of geometry.out and flux.out, to the
	   bit.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "constant.h"
#include "error.h"
#include "state.h"
#include "h5out.h"

/* ------- begin -------------------------- h5Coordinates_1D ------ */

/* the depth scale: the height of the grid points (a coordinate of every file) */
void h5Coordinates_1D(RHState *rh, Geometry *geometry, H5Out *out)
{
	(void) rh;
	h5outCoord(out, "depth", (size_t) geometry->grid->Ndep, geometry->grid->height, "m", "height");
}
/* ------- end ---------------------------- h5Coordinates_1D ------ */

/* ------- begin -------------------------- h5StateGeometry_1D ----- */

/* state.h5: the column mass of a hydrostatic run, which a ray run from the state takes as its depth scale (B-112) */
void h5StateGeometry_1D(RHState *rh, Geometry *geometry, H5Out *out)
{
	if (rh->model->hydrostatic)
		h5outF64(out, "atmosphere/cmass", "depth", geometry->grid->cmass, "kg m^-2", "column mass of the hydrostatic atmosphere");
}
/* ------- end ---------------------------- h5StateGeometry_1D ----- */

/* ------- begin -------------------------- h5ResultGeometry_1D ---- */

void h5ResultGeometry_1D(RHState *rh, Geometry *geometry, H5Out *out)
{
	const Grid *grid = geometry->grid;

	(void) rh;
	h5outDim(out, "ray", (size_t) geometry->rays->Nrays);

	h5outF64(out, "rays/mu_z", "ray", geometry->rays->muz, "1", "direction cosine along z (towards the observer)");
	h5outF64(out, "rays/wmu", "ray", geometry->rays->wmu, "1", "angle quadrature weight");

	h5outF64(out, "atmosphere/cmass", "depth", grid->cmass, "kg m^-2", "column mass");
	h5outF64(out, "atmosphere/tau_ref", "depth", grid->tau_ref, "1", "optical depth at the reference wavelength");
	h5outF64(out, "atmosphere/v_z", "depth", grid->vel, "m s^-1", "velocity along z");
}
/* ------- end ---------------------------- h5ResultGeometry_1D ---- */

/* ------- begin -------------------------- h5ResultFlux_1D -------- */

void h5ResultFlux_1D(RHState *rh, H5Out *out)
{
	int     Nrays = rh->model->rays.Nrays, Nspect = rh->model->spectrum.Nspect;
	int     mu, nspect;
	double *flux, *wmuz;

	/* --- As writeFlux_1D, the same sums in the same order -- --------- */

	wmuz = (double *) mallocOrAbort((size_t) Nrays * sizeof(double));
	for (mu = 0; mu < Nrays; mu++)
		wmuz[mu] = rh->model->rays.muz[mu] * rh->model->rays.wmu[mu];

	flux = (double *) callocOrAbort((size_t) Nspect, sizeof(double));
	for (nspect = 0; nspect < Nspect; nspect++) {
		for (mu = 0; mu < Nrays; mu++)
			flux[nspect] += rh->solver->radiation.I[nspect][mu] * wmuz[mu];
		flux[nspect] *= 2.0 * PI;
	}
	h5outF64(out, "spectrum/flux", "lambda", flux, "W m^-2 Hz^-1", "flux, 2 pi sum_mu I mu wmu");
	free(wmuz);
	free(flux);
}
/* ------- end ---------------------------- h5ResultFlux_1D -------- */
