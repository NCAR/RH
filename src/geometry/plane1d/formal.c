/* ------- file: -------------------------- formal.c ----------------

	   Version:       rh1.0, 1-D plane-parallel
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Feb 20 15:18:13 2024 --

	   --------------------------                      ----------RH-- */

/* --- The transfer operations of the 1-D plane-parallel geometry for
	   the shared driver (Formal(), src/transfer/formal.c, Q-42): the
	   ray solvers, the negative optical depth check, the emergent
	   intensity, and the background scattering iteration -- ------ */

#include <stdlib.h>
#include <math.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h"
#include "spectrum.h"
#include "constant.h"
#include "background.h"
#include "inputs.h"
#include "error.h"
#include "xdr.h"
#include "bezier.h"
#include "negtau.h"
#include "bgscatter.h"
#include "geometryops.h"
#include "state.h"

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- Piecewise_1D.c ---------- */

/* --- Unpolarized formal solution along one ray with the method chosen
	   by S_INTERPOLATION, or the linear one where lin is set (N-52) - */

static rh_status Piecewise_1D(RHState *rh, int nspect, int mu, bool_t to_obs, double *chi,
							  double *S, double *I, double *Psi, double *Tri,
							  bool_t lin)
{
	const char routineName[] = "Piecewise_1D";

	/* --- Tri: NULL, or the row of the operator of the ray (N-51) -- */

	if (lin || rh->options->input.S_interpolation == S_LINEAR) {
		Piecewise_Linear_1D_tri(rh, nspect, mu, to_obs, chi, S, I, Psi, Tri);
	} else if (rh->options->input.S_interpolation == S_BEZIER3) {
		Piecewise_Bezier3_1D_tri(rh, nspect, mu, to_obs, chi, S, I, Psi, Tri);
	} else if (rh->options->input.S_interpolation == S_BEZIER2_PATH) {

		/* --- G2 (N-93) in the Bezier sweep. No operator row: the
			   iterated background scattering takes the linear solver
			   (bgLinearFallback, lin) -- --               -------------- */

		RH_ASSERT(rh, Tri == NULL, routineName, "no operator row for source = \"bezier2_path\"");
		Piecewise_Bezier3_1D_tri(rh, nspect, mu, to_obs, chi, S, I, Psi, NULL);
	} else {
		RH_ASSERT(rh, FALSE, routineName, "Unknown radiation solver: %d",
				  rh->options->input.S_interpolation);
	}
	return RH_OK;
}
/* ------- end ---------------------------- Piecewise_1D.c ---------- */

/* ------- begin -------------------------- bgSupported.c ----------- */

static const char *bgSupported(RHState *rh)
{
	/* --- The background scattering iteration (N-51) needs a positive
		   operator: the cubic Bezier solver's is not (N-52), nor is that
		   of G2 ("bezier2_path", N-93: its control point has the same
		   Steffen derivative), so with either the iterated wavelengths
		   are solved with the linear solver, unless
		   BACKGROUND_LINEAR_ALBEDO >= 1 turns that off -- ------------ */

	if (rh->options->input.S_interpolation == S_BEZIER2_PATH && rh->options->input.bg_linearAlbedo >= 1.0)
		return "with formal_solution.source = \"bezier2_path\" it needs"
			   " background.scattering.linear_albedo < 1 (the operator of the G2 step is"
			   " not positive, N-93)";
	if (rh->options->input.S_interpolation != S_LINEAR && rh->options->input.bg_linearAlbedo >= 1.0)
		return "with S_INTERPOLATION = S_BEZIER3 it needs"
			   " BACKGROUND_LINEAR_ALBEDO < 1 (the operator of S_BEZIER3 is"
			   " not positive, N-52)";
	return NULL;
}
/* ------- end ---------------------------- bgSupported.c ----------- */

/* ------- begin -------------------------- bgLinearFallback.c ------ */

static bool_t bgLinearFallback(RHState *rh)
{
	return rh->options->input.S_interpolation != S_LINEAR;
}
/* ------- end ---------------------------- bgLinearFallback.c ------ */

/* ------- begin -------------------------- maxAlbedo.c ------------- */

static double maxAlbedo(RHState *rh, const ActiveBuffers *ab)
{
	register int k;
	const Grid  *grid = rh->atmos->grid;
	double       a = 0.0, tau = 0.0, c, cprev = 0.0;

	/* --- Largest background scattering albedo sca_c / chi below the
		   vertical optical depth BACKGROUND_LINEAR_TAU (N-52): above it
		   the photons escape and the lambda iteration converges -- -- */

	for (k = 0; k < rh->atmos->Nspace; k++) {
		c = ab->chi[k] + ab->chi_c[k];
		if (k > 0)
			tau += 0.5 * (c + cprev) *
				   fabs(grid->height[k] - grid->height[k - 1]);
		cprev = c;
		if (tau >= rh->options->input.bg_linearTau && c > 0.0 && ab->sca_c[k] / c > a)
			a = ab->sca_c[k] / c;
	}
	return a;
}
/* ------- end ---------------------------- maxAlbedo.c ------------- */

/* ------- begin -------------------------- addTri.c ---------------- */

static void addTri(int Nspace, bool_t to_obs, double wmu, const double *Tri,
				   const double *sca_c, const double *chi, double *A)
{
	register int k;

	double dm, dp;

	/* --- Add the row of the operator of one ray (Tri: upwind, local,
		   downwind) to A[3k + i] = dJ_k / du_k-1+i, with S_j =
		   ... + sca_c,j u_j / chi_j (N-51). Upwind is k + 1 for rays to
		   the observer, k - 1 for the others -- --       -------------- */

	for (k = 0; k < Nspace; k++) {
		dm = (to_obs) ? Tri[3 * k + 2] : Tri[3 * k];
		dp = (to_obs) ? Tri[3 * k] : Tri[3 * k + 2];
		if (k > 0) A[3 * k] += wmu * dm * sca_c[k - 1] / chi[k - 1];
		A[3 * k + 1] += wmu * Tri[3 * k + 1] * sca_c[k] / chi[k];
		if (k < Nspace - 1) A[3 * k + 2] += wmu * dp * sca_c[k + 1] / chi[k + 1];
	}
}
/* ------- end ---------------------------- addTri.c ---------------- */

/* ------- begin -------------------------- solveStokes_1D.c -------- */

static rh_status solveStokes_1D(RHState *rh, int nspect, int mu, bool_t to_obs, double *chi,
								double **S, double **I, double *Psi)
{
	const char routineName[] = "solveStokes_1D";

	if (rh->options->input.S_interpolation_stokes == DELO_BEZIER3) {
		Piece_Stokes_Bezier3_1D(rh, nspect, mu, to_obs, chi, S, I, Psi);
	} else {
		RH_ASSERT(rh, FALSE, routineName, "Unknown polarization solver: %d",
				  rh->options->input.S_interpolation_stokes);
	}
	return RH_OK;
}
/* ------- end ---------------------------- solveStokes_1D.c -------- */

/* ------- begin -------------------------- checkTau_1D.c ----------- */

static rh_status checkTau_1D(RHState *rh, int nspect, int mu, int to_obs, const double *chi,
							 enum negtau_quadrature quad, bool_t *negative)
{
	return negTauColumns(rh, nspect, mu, to_obs, rh->atmos->Nspace, 1, chi,
						 rh->atmos->grid->height, rh->model->rays.muz[mu], quad, negative);
}
/* ------- end ---------------------------- checkTau_1D.c ----------- */

/* ------- begin -------------------------- emergent_1D.c ----------- */

static void emergent_1D(RHState *rh, int nspect, int mu, const double *I, double **Ipol)
{
	rh->solver->radiation.I[nspect][mu] = I[0];
	if (Ipol) {
		rh->solver->radiation.Stokes_Q[nspect][mu] = Ipol[1][0];
		rh->solver->radiation.Stokes_U[nspect][mu] = Ipol[2][0];
		rh->solver->radiation.Stokes_V[nspect][mu] = Ipol[3][0];
	}
}
/* ------- end ---------------------------- emergent_1D.c ----------- */

static double muz_1D(RHState *rh, int mu)
{
	return rh->model->rays.muz[mu];
}
static double wmu_1D(RHState *rh, int mu)
{
	return rh->model->rays.wmu[mu];
}

/* --- The operations of the 1-D geometry for the driver -- -------- */

const GeometryOps geometryOps1D = {
	.name               = "1-D plane",
	.muz                = muz_1D,
	.wmu                = wmu_1D,
	.solve              = Piecewise_1D,
	.solve_stokes       = solveStokes_1D,
	.check_tau          = checkTau_1D,
	.negtau_bezier      = NEGTAU_BEZIER3_1D,
	.emergent           = emergent_1D,
	.bg_supported       = bgSupported,
	.bg_linear_fallback = bgLinearFallback,
	.bg_max_albedo      = maxAlbedo,
	.bg_add_operator    = addTri,
	.rii                = RII_1D,
	.vproject           = vproject_1D,
	.vproject_dir       = vprojectDir_1D,
	.hydrostatic        = Hydrostatic_1D};
