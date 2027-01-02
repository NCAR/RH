/* ------- file: -------------------------- warmresample.c ----------

	   Resampling of the kept solution of a warm start onto the depth grid
	   of a new atmosphere (Q-173).

	   --------------------------                      ----------RH-- */

/* --- rhInit(RH_INIT_WARM) keeps b = n/nstar, the PRD rho and J of the
	   solve before, each by depth index. On the same grid they are used
	   as they are. On another (a column of a cube with its own depth
	   grid: a cut, a refinement) they are moved by column mass, which
	   exists after every set-up and increases strictly downwards: PCHIP
	   in log10 of it, so no new extrema; outside the old range the
	   end values (no extrapolation). b and J in log (they span many
	   decades; PCHIP_LOGY falls back to y for a zero node), the PRD rho
	   and the anisotropy J20 (which has either sign) as they are. The
	   populations, Jgas and the rest are rebuilt from them by initSolution
	   as for any warm start --                        -------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "geometryprogram.h"
#include "warmresample.h"

/* ------- begin -------------------------- scaleOf.c --------------- */

/* --- log10 of a column mass, which must be finite, above 0 and strictly increasing -- */

static rh_status scaleOf(RHState *rh, const char *which, int N, const double *cm, double *x)
{
	register int k;

	for (k = 0; k < N; k++) {
		if (!(cm[k] > 0.0 && isfinite(cm[k])))
			return Fail(rh, RH_E_DATA, "warmResample", "A warm start on another depth grid moves the kept solution by column mass: the column mass of the %s grid is %g at point %d", which, cm[k], k);
		x[k] = log10(cm[k]);
		if (k > 0 && !(x[k] > x[k - 1]))
			return Fail(rh, RH_E_DATA, "warmResample",
						"A warm start on another depth grid moves the kept solution by column mass: the column mass of the %s grid does not increase strictly (point %d: %g after %g)",
						which, k, cm[k], cm[k - 1]);
	}
	return RH_OK;
}
/* ------- end ---------------------------- scaleOf.c --------------- */

/* ------- begin -------------------------- warmResampleRows.c ------ */

static rh_status resampleRows(RHState *rh, int Nrows, int Nold, const double *xOld, double *const *in, int Nnew, const double *xNew, double **out, bool_t logValues)
{
	register int n;

	PchipTable pt;

	for (n = 0; n < Nrows; n++) {
		RH_TRY(pchipTableInit(rh, &pt, Nold, xOld, in[n], logValues ? PCHIP_LOGY : PCHIP_LINEAR));
		pchipTableEval(&pt, Nnew, xNew, out[n]);
		pchipTableFree(&pt);
	}
	return RH_OK;
}

rh_status warmResampleRows(RHState *rh, int Nrows, int Nold, const double *cmOld, double *const *in, int Nnew, const double *cmNew, double **out, bool_t logValues)
{
	double   *x = NULL, *xn = NULL;
	rh_status status;

	RH_TRY(RH_MALLOC(rh, x, Nold));
	if ((status = RH_MALLOC(rh, xn, Nnew)) != RH_OK) {
		free(x);
		return status;
	}
	if ((status = scaleOf(rh, "kept", Nold, cmOld, x)) == RH_OK && (status = scaleOf(rh, "new", Nnew, cmNew, xn)) == RH_OK)
		status = resampleRows(rh, Nrows, Nold, x, in, Nnew, xn, out, logValues);
	free(x);
	free(xn);
	return status;
}
/* ------- end ---------------------------- warmResampleRows.c ------ */

/* ------- begin -------------------------- resampleMatrix.c -------- */

/* --- A matrix [Nrows][Nold] replaced by one [Nrows][Nnew]; on a failure it is as it was -- */

static rh_status resampleMatrix(RHState *rh, int Nrows, int Nold, const double *cmOld, double ***m, int Nnew, const double *cmNew, bool_t logValues, bool_t own)
{
	double  **out = NULL;
	rh_status status;

	if (*m == NULL) return RH_OK;
	RH_TRY(allocMatrixDouble(rh, Nrows, Nnew, &out));
	if ((status = warmResampleRows(rh, Nrows, Nold, cmOld, *m, Nnew, cmNew, out, logValues)) != RH_OK) {
		freeMatrix(rh, (void **) out);
		return status;
	}
	if (own) freeMatrix(rh, (void **) *m);
	*m = out;
	return RH_OK;
}
/* ------- end ---------------------------- resampleMatrix.c -------- */

/* ------- begin -------------------------- resampleSpecies.c ------- */

static int prdRowsOf(RHState *rh, const AtomicLine *line)
{
	return (rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP) ? 2 * rh->model->rays.Nrays * line->Nlambda : line->Nlambda;
}

static rh_status resampleSpecies(RHState *rh, int Nnew, const double *cmNew)
{
	register int nact, kr;

	int           Nold  = rh->solver->warm.Nspace;
	const double *cmOld = rh->solver->warm.cmass;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		const Atom *atom = rh->model->activeatoms[nact];
		AtomState  *ast  = atomState(rh, atom);

		RH_TRY(resampleMatrix(rh, atom->Nlevel, Nold, cmOld, &ast->b_warm, Nnew, cmNew, TRUE, TRUE));
		for (kr = 0; kr < atom->Nline && ast->rho_warm != NULL; kr++)
			RH_TRY(resampleMatrix(rh, prdRowsOf(rh, &atom->line[kr]), Nold, cmOld, &ast->rho_warm[kr], Nnew, cmNew, FALSE, TRUE));
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		const Molecule *mol = rh->model->activemols[nact];

		RH_TRY(resampleMatrix(rh, mol->Nv, Nold, cmOld, &moleculeState(rh, mol)->b_warm, Nnew, cmNew, TRUE, TRUE));
	}
	return RH_OK;
}
/* ------- end ---------------------------- resampleSpecies.c ------- */

/* ------- begin -------------------------- warmResample.c ---------- */

/* --- J and J20 of the solve before (a J lent by another state is not ours to free: radiation.J_lent, Q-80 a; the
	   new ones are our own) -- */

static rh_status resampleJ(RHState *rh, int Nnew, const double *cmNew)
{
	Radiation *rad  = &rh->solver->radiation;
	int        Nold = rh->solver->warm.Nspace, Nspect = rh->model->spectrum.Nspect;
	bool_t     own = !rad->J_lent;
	double   **J20 = rad->J20;

	RH_TRY(resampleMatrix(rh, Nspect, Nold, rh->solver->warm.cmass, &rad->J, Nnew, cmNew, TRUE, own));
	if (J20 != NULL) {
		rh_status status = resampleMatrix(rh, Nspect, Nold, rh->solver->warm.cmass, &rad->J20, Nnew, cmNew, FALSE, own);

		if (status != RH_OK) return status; /* J is on the new grid, J20 on the old: the state is dropped by the caller */
	}
	rad->J_lent = FALSE;
	return RH_OK;
}

static bool_t sameGrid(const RHState *rh, const double *cmNew, int Nnew)
{
	if (rh->solver->warm.Nspace != Nnew) return FALSE;
	return rh->solver->warm.cmass == NULL || cmNew == NULL || memcmp(rh->solver->warm.cmass, cmNew, (size_t) Nnew * sizeof(double)) == 0;
}

rh_status warmResample(RHState *rh)
{
	const double *cmNew = NULL;
	int           Nnew  = rh->atmos->Nspace, n;
	double       *x     = NULL;
	rh_status     status;

	if (rh->solver->gprog->column_mass != NULL) (void) rh->solver->gprog->column_mass(rh, &cmNew);
	if (sameGrid(rh, cmNew, Nnew)) return RH_OK;
	if (rh->solver->warm.cmass == NULL || cmNew == NULL)
		return Fail(rh, RH_E_STATE, "rhInit", "A warm start on another number of depth points (kept %d, atmosphere %d) needs the column mass of both grids: there is none", rh->solver->warm.Nspace, Nnew);

	/* --- The scales are checked before anything is changed -- ---- */

	RH_TRY(RH_MALLOC(rh, x, (rh->solver->warm.Nspace > Nnew) ? rh->solver->warm.Nspace : Nnew));
	status = scaleOf(rh, "kept", rh->solver->warm.Nspace, rh->solver->warm.cmass, x);
	if (status == RH_OK) status = scaleOf(rh, "new", Nnew, cmNew, x);
	free(x);
	RH_TRY(status);

	/* --- What fails after that is an allocation: the kept solution is then dropped (a warm start needs it whole) -- */

	status = resampleSpecies(rh, Nnew, cmNew);
	if (status == RH_OK) status = resampleJ(rh, Nnew, cmNew);
	if (status == RH_OK) {
		double *cm = NULL;

		if ((status = RH_MALLOC(rh, cm, Nnew)) == RH_OK) {
			for (n = 0; n < Nnew; n++) cm[n] = cmNew[n];
			free(rh->solver->warm.cmass);
			rh->solver->warm.cmass  = cm;
			rh->solver->warm.Nspace = Nnew;
		}
	}
	if (status != RH_OK) warmRelease(rh);
	return status;
}
/* ------- end ---------------------------- warmResample.c ---------- */
