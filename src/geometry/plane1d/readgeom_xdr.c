/* ------- file: -------------------------- readgeom_xdr.c ----------

	   Version:       rh2.0, 1-D plane-parallel (rh_io_geom1d, Q-107)

	   Reads geometry.out of a 1-D run (the layout of writeGeometry_1D):
	   the rays are compared with the model's (by value, to a relative
	   rtol: B-150), and the depth scales
	   (height, cmass, tau_ref) and the velocity, which the solve may
	   change (hydrostatic equilibrium), replace the grid's own when
	   overlay is TRUE. rh --convert --to-state uses it to write the
	   results of the old run.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "error.h"
#include "alloc.h"
#include "xdr.h"
#include "state.h"

/* ------- begin -------------------------- readGeometry_1D -------- */

rh_status readGeometry_1D(RHState *rh, Geometry *geometry, const char *path, bool_t overlay, double rtol, double *maxRel,
                         bool_t *same)
{
	const char routineName[] = "readGeometry";
	int        topology = -1, Nrays = 0, Ndep = 0, N;
	double    *v;
	FILE      *fp;
	XDR        xdrs;
	bool_t     ok;

	*same = FALSE;
	if ((fp = fopen(path, "r")) == NULL) return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s", path);
	xdrstdio_create(&xdrs, fp, XDR_DECODE);
	ok = xdr_int(&xdrs, &topology) && xdr_int(&xdrs, &Nrays) && xdr_int(&xdrs, &Ndep);
	if (ok && (topology != (int) rh->model->topology || Nrays != geometry->rays->Nrays || Ndep != geometry->grid->Ndep)) {
		xdr_destroy(&xdrs);
		fclose(fp);
		return RH_OK; /* another geometry: not the same */
	}
	N  = Nrays + Nrays + 4 * Ndep;
	v  = (double *) mallocOrAbort((size_t) (N > 0 ? N : 1) * sizeof(double));
	ok = ok && xdr_vector(&xdrs, (char *) v, (u_int) N, sizeof(double), (xdrproc_t) rh_xdr_double);
	xdr_destroy(&xdrs);
	fclose(fp);
	if (!ok) {
		free(v);
		return Fail(rh, RH_E_DATA, routineName, "Unable to read the geometry from %s (a file of another run, or too short)", path);
	}
	*same = rh_close_doubles(v, geometry->rays->muz, (size_t) Nrays, rtol, maxRel);
	*same = rh_close_doubles(v + Nrays, geometry->rays->wmu, (size_t) Nrays, rtol, maxRel) && *same;
	if (overlay) {
		Grid *grid = geometry->grid;

		memcpy(grid->height, v + 2 * Nrays, (size_t) Ndep * sizeof(double));
		memcpy(grid->cmass, v + 2 * Nrays + Ndep, (size_t) Ndep * sizeof(double));
		memcpy(grid->tau_ref, v + 2 * Nrays + 2 * Ndep, (size_t) Ndep * sizeof(double));
		memcpy(grid->vel, v + 2 * Nrays + 3 * Ndep, (size_t) Ndep * sizeof(double));
	}
	free(v);
	return RH_OK;
}
/* ------- end ---------------------------- readGeometry_1D -------- */
