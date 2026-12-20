/* ------- file: -------------------------- formal.c ----------------

	   Version:       rh2.0, 3-D Cartesian, short characteristics
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Feb 21 16:24:24 2024 --

	   --------------------------                      ----------RH-- */

/* --- The transfer operations of the 3-D Cartesian geometry for the
	   shared driver (Formal(), src/transfer/formal.c, Q-42): the short
	   characteristics, the negative optical depth check and the
	   emergent intensity --                          -------------- */

#include <stdlib.h>
#include <math.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "error.h"
#include "background.h"
#include "inputs.h"
#include "bgscatter.h"
#include "negtau.h"
#include "geometryops.h"
#include "constant.h"
#include "statistics.h"
#include "xdr.h"
#include "state.h"

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- bgSupported.c ----------- */

static const char *bgSupported(RHState *rh)
{
	(void) rh;

	/* --- The background scattering iteration (N-51) is not done in
		   2-D and 3-D (N-68) -- --                    -------------- */

	return "it is implemented in 1-D only (N-68)";
}
/* ------- end ---------------------------- bgSupported.c ----------- */

static bool_t bgLinearFallback(RHState *rh)
{
	(void) rh;
	return FALSE;
}

/* ------- begin -------------------------- solve_3D.c -------------- */

/* --- Unpolarized short characteristics along ray mu; no tridiagonal
	   operator and no linear fallback (Tri and lin are never set) -- */

static rh_status solve_3D(RHState *rh, int nspect, int mu, bool_t to_obs, double *chi,
						  double *S, double *I, double *Psi, double *Tri,
						  bool_t lin)
{
	(void) Tri;
	(void) lin;
	ShortChar(rh, rh->solver->geometry, nspect, mu, to_obs, chi, S, I, Psi);
	return RH_OK;
}
/* ------- end ---------------------------- solve_3D.c -------------- */

/* ------- begin -------------------------- solveStokes_3D.c -------- */

static rh_status solveStokes_3D(RHState *rh, int nspect, int mu, bool_t to_obs, double *chi,
								double **S, double **I, double *Psi)
{
	return ShortChar_Stokes(rh, rh->solver->geometry, nspect, mu, to_obs, chi, S, I, Psi);
}
/* ------- end ---------------------------- solveStokes_3D.c -------- */

/* ------- begin -------------------------- checkTau_3D.c ----------- */

static rh_status checkTau_3D(RHState *rh, int nspect, int mu, int to_obs, const double *chi,
							 enum negtau_quadrature quad, bool_t *negative)
{
	const Grid *grid = rh->atmos->grid;

	return negTauColumns(rh, nspect, mu, to_obs, grid->Nz, grid->Nplane, chi, grid->z,
						 rh->model->rays.muz[mu], quad, negative);
}
/* ------- end ---------------------------- checkTau_3D.c ----------- */

/* ------- begin -------------------------- emergent_3D.c ----------- */

/* --- The emergent intensity of ray mu at the top of each column -- */

static void emergent_3D(RHState *rh, int nspect, int mu, const double *I, double **Ipol)
{
	register int l;

	const Grid *grid = rh->atmos->grid;
	int         n    = nspect * rh->model->rays.Nrays + mu;

	for (l = 0; l < grid->Nplane; l++)
		rh->solver->radiation.I[n][l] = I[l];
	if (Ipol) {
		for (l = 0; l < grid->Nplane; l++) {
			rh->solver->radiation.Stokes_Q[n][l] = Ipol[1][l];
			rh->solver->radiation.Stokes_U[n][l] = Ipol[2][l];
			rh->solver->radiation.Stokes_V[n][l] = Ipol[3][l];
		}
	}
}
/* ------- end ---------------------------- emergent_3D.c ----------- */

static double muz_3D(RHState *rh, int mu)
{
	return rh->model->rays.muz[mu];
}
static double wmu_3D(RHState *rh, int mu)
{
	return rh->model->rays.wmu[mu];
}

/* --- The hydrostatic equilibrium iteration of a model atmosphere:
	   only the 1-D geometry has one -- ------------------------ */

static rh_status hydrostatic_3D(RHState *rh, int NmaxIter, double iterLimit)
{
	const char routineName[] = "Hydrostatic";

	(void) NmaxIter;
	(void) iterLimit;

	if (rh->model->hydrostatic) {
		RH_ASSERT(rh, FALSE, routineName, "Can only establish hydrostatic equilibrium in 1-D geometry");
	}
	return RH_OK;
}

/* --- The operations of the 3-D geometry for the driver -- -------- */

const GeometryOps geometryOps3D = {
	.name               = "3-D Cartesian",
	.muz                = muz_3D,
	.wmu                = wmu_3D,
	.solve              = solve_3D,
	.solve_stokes       = solveStokes_3D,
	.check_tau          = checkTau_3D,
	.negtau_bezier      = NEGTAU_BEZIER_SC,
	.emergent           = emergent_3D,
	.bg_supported       = bgSupported,
	.bg_linear_fallback = bgLinearFallback,
	.bg_max_albedo      = NULL,
	.bg_add_operator    = NULL,
	.rii                = RII_3D,
	.vproject           = vproject_3D,
	.vproject_dir       = vprojectDir_3D,
	.hydrostatic        = hydrostatic_3D};
