/* ------- file: -------------------------- scatter.c ---------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Feb 22 17:02:07 2024 --

	   --------------------------                      ----------RH-- */

/* --- Evaluate scattering integral for PRD transition pointed to
	   by transition pointer PRDline.

	   Adapted for Cross-Redistribution by:
		  Eliza Miller-Ricci (Middlebury College), Jun 29 2001


 Note: The redistribution weights are kept in a block store (store.h,
	   Q-76 b): in memory (the core's, runtime/blockstore.c), or, for
	   the legacy front end and PRD_STORE = file, in a scratch file per
	   line, PRD_<ID>_<j>-<i>.dat (the program's, io/prdfilestore.c).
	   The files are not automatically deleted. Careful, they can be
	   quite big.
	   --                                              -------------- */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>
#include <errno.h>
#include <sys/types.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "inputs.h"
#include "constant.h"
#include "error.h"
#include "statistics.h"
#include "parallel.h"
#include "prdfold.h"
#include "geometryops.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- prdInflow.c -------------- */

static void prdInflow(RHState *rh, Atom *atom, AtomicLine *PRDline, AtomicLine **XRD,
					  int Nsubordinate, double *Yj)
{
	register int k, kr, ip, kxrd;
	bool_t       subordinate;

	AtomicLine      *line;
	AtomicContinuum *continuum;

	/* --- Rate Yj into the upper level j of PRDline by every process
		   except radiative excitation in the subordinate lines XRD,
		   plus the elastic collisions n_j Q_elast. In statistical
		   equilibrium n_j P_j = Yj + sum_x n_i(x) B_ij(x) Jbar(x), so the
		   emission profile ratio

			 rho = (1 + sum_x g_x <J>_R(x)) / (1 + sum_x g_x Jbar(x)),
			 g_x = n_i(x) B_ij(x) / Yj,

		   equals the familiar 1 + sum_x gamma_x (<J>_R(x) - Jbar(x)),
		   gamma_x = n_i(x) B_ij(x) / (n_j P_j). Unlike that form it
		   stays positive when the populations lag the radiation field
		   during the PRD sub-iterations (B-29). --        -------------- */

	for (k = 0; k < rh->atmos->Nspace; k++)
		Yj[k] = atomState(rh, atom)->n[PRDline->j][k] * lineState(rh, PRDline)->Qelast[k];
	for (ip = 0; ip < atom->Nlevel; ip++) {
		if (ip == PRDline->j) continue;
		for (k = 0; k < rh->atmos->Nspace; k++)
			Yj[k] += atomState(rh, atom)->n[ip][k] * atomState(rh, atom)->C[PRDline->j * atom->Nlevel + ip][k];
	}
	for (kr = 0; kr < atom->Nline; kr++) {
		line = &atom->line[kr];
		if (line->j == PRDline->j) {
			subordinate = FALSE;
			for (kxrd = 0; kxrd < Nsubordinate; kxrd++)
				if (XRD[kxrd] == line) subordinate = TRUE;
			if (!subordinate)
				for (k = 0; k < rh->atmos->Nspace; k++)
					Yj[k] += atomState(rh, atom)->n[line->i][k] * lineState(rh, line)->Rij[k];
		}
		if (line->i == PRDline->j)
			for (k = 0; k < rh->atmos->Nspace; k++)
				Yj[k] += atomState(rh, atom)->n[line->j][k] * lineState(rh, line)->Rji[k];
	}
	for (kr = 0; kr < atom->Ncont; kr++) {
		continuum = &atom->continuum[kr];
		if (continuum->j == PRDline->j)
			for (k = 0; k < rh->atmos->Nspace; k++)
				Yj[k] += atomState(rh, atom)->n[continuum->i][k] * continuumState(rh, continuum)->Rij[k];
		if (continuum->i == PRDline->j)
			for (k = 0; k < rh->atmos->Nspace; k++)
				Yj[k] += atomState(rh, atom)->n[continuum->j][k] * continuumState(rh, continuum)->Rji[k];
	}
}
/* ------- end ---------------------------- prdInflow.c -------------- */

/* ------- begin -------------------------- folded weights ---------- */

/* --- The scattering integrals (P-8, P-14). For every emission
	   wavelength the integral

		 <J> = sum_q' g(q') J(q') / sum g

	   runs over a fine absorption grid q' (step PRD_DQ, see prdGrid),
	   with J linearly interpolated from the line's own wavelength grid
	   (constant beyond its ends, as in Linear). That makes it linear in
	   the J values on the line's grid:

		 <J> = sum_m W(m) J_m,   W(m) = sum_q' g(q') c(q', m) / sum g,

	   c(q', m) the interpolation coefficients. g and c do not change
	   between calls (the absorption grid of a location is fixed), so W
	   is built once, when the weights are first computed, and every
	   later call is one short dot product per emission wavelength
	   instead of an interpolation onto the fine grid. W(m) is non-zero
	   only for m in a range [m0, m0 + len) of the line's grid, which
	   prdFoldRange computes from the ends of the fine grid on every
	   call (two bisections), so only W itself is stored, plus the size
	   of each location's block (prd_block of the line's record).

	   W is kept in a block store per line in single precision (the
	   dot product is accumulated in double and divided by the sum of
	   the stored weights of the row, N-56). The store holds one block
	   per location; workers handle contiguous ranges of locations and
	   read or write their blocks through a cursor of their own.
	   --                                              -------------- */

/* --- The store of the weights of PRDline (store.h): made at the first
	   call for an atmosphere, in memory or, for a state that wants the
	   file, by the program's factory (rhAttachStores); *initialize is
	   TRUE when the weights still have to be computed. The name of the
	   scratch file and the label of the message of the memory store
	   are made here -- --------------------------------------------- */

static rh_status prdEnsureStore(RHState *rh, AtomicLine *PRDline, const char *routineName, int Nsub,
								bool_t *initialize)
{
	TransitionState *ls   = lineState(rh, PRDline);
	Atom            *atom = PRDline->atom;
	char             filename[MAX_LINE_SIZE], label[64];

	*initialize = FALSE;
	if (ls->prd_store == NULL) {
		if (rh->options->input.prd_store == PRD_STORE_MEMORY)
			ls->prd_store = memoryBlockStoreCreate();
		else if (rh->solver->factories.prd_weights != NULL)
			ls->prd_store = rh->solver->factories.prd_weights();
		else
			return Fail(rh, RH_E_STATE, routineName,
						"The PRD weights have no file store: the program makes it (rhAttachStores)");
	}
	if (ls->prd_store->begun) return RH_OK;
	sprintf(filename, (atom->ID[1] == ' ') ? "PRD_%.1s_%d-%d.dat" : "PRD_%s_%d-%d.dat", atom->ID, PRDline->j,
			PRDline->i);
	snprintf(label, sizeof(label), "PRD weights of %.2s %d-%d", atom->ID, PRDline->j, PRDline->i);
	RH_TRY(ls->prd_store->ops->begin(rh, ls->prd_store, routineName, filename, label, Nsub, rh->atmos->Nspace));
	ls->prd_store->begun = TRUE;
	*initialize          = TRUE;
	return RH_OK;
}

/* --- A location's rows do not add up to its block: the ranges
	   differ from when the weights were computed --    -------------- */

static rh_status prdBlockError(RHState *rh, const char *routineName, int k, long n, long size)
{
	return Fail(rh, RH_E_NUMERIC, routineName, "Inconsistent block of redistribution weights at"
											   " location %d: %ld instead of %ld",
				k, n, size);
}
/* ------- end ---------------------------- folded weights ---------- */

/* ------- begin -------------------------- PRDScatter.c ------------ */

/* --- After a failure in the call that began the store of the
	   weights: the store is reset (the file closed, the blocks freed)
	   and the block sizes dropped, so that the next call computes the
	   weights again -- ------------------------------------------- */

static void prdDropStore(RHState *rh, AtomicLine *PRDline)
{
	RHBlockStore *st = lineState(rh, PRDline)->prd_store;

	if (st != NULL) {
		st->ops->reset(st);
		st->begun = FALSE;
	}
	free(lineState(rh, PRDline)->prd_block);
	lineState(rh, PRDline)->prd_block = NULL;
	free(lineState(rh, PRDline)->prd_damp_b);
	free(lineState(rh, PRDline)->prd_vbroad_b);
	lineState(rh, PRDline)->prd_damp_b   = NULL;
	lineState(rh, PRDline)->prd_vbroad_b = NULL;
}

/* --- The damping a = (Grad + Qelast) cDop / vbroad of the line's
	   Voigt profile at every location, from its Qelast (made by
	   Profile) and the Doppler width: what the redistribution
	   weights are built from (F-31) -- ---------------------------- */

void PRDDampingOf(RHState *rh, const AtomicLine *PRDline, double *adamp)
{
	const double cDop = (NM_TO_M * PRDline->lambda0) / (4.0 * PI);
	long         k;

	for (k = 0; k < rh->atmos->Nspace; k++)
		adamp[k] = (PRDline->Grad + lineState(rh, PRDline)->Qelast[k]) * cDop / atomState(rh, PRDline->atom)->vbroad[k];
}

/* --- The weights of PRDline were built at this damping and Doppler
	   width (adamp is that of the build): kept to tell, at a refresh, how far
	   the damping has moved since (F-31) -- ---------------------- */

static rh_status prdRecordBuild(RHState *rh, AtomicLine *PRDline, const double *adamp)
{
	TransitionState *ls = lineState(rh, PRDline);
	const size_t     N  = (size_t) rh->atmos->Nspace;

	free(ls->prd_damp_b);
	free(ls->prd_vbroad_b);
	ls->prd_damp_b   = NULL;
	ls->prd_vbroad_b = NULL;
	RH_TRY(RH_MALLOC(rh, ls->prd_damp_b, N));
	RH_TRY(RH_MALLOC(rh, ls->prd_vbroad_b, N));
	memcpy(ls->prd_damp_b, adamp, N * sizeof(double));
	memcpy(ls->prd_vbroad_b, atomState(rh, PRDline->atom)->vbroad, N * sizeof(double));
	return RH_OK;
}

/* --- The weights of PRDline are stale: its profile and Qelast were
	   made again (refreshProfiles, B-155). The store is reset and begun
	   again by the next PRDScatter or PRDAngleScatter, which builds them
	   from the new damping and profile; nothing else reads them -- -- */

void PRDWeightsDrop(RHState *rh, AtomicLine *PRDline)
{
	prdDropStore(rh, PRDline);
}

/* --- Angle-averaged and hybrid (PRD_ANGLE_APPROX) PRD. The loop over
	   locations is threaded: the integral at one location uses only
	   that location's data and writes only rho_prd[.][k]. The file holds
	   the subordinate lines one after the other, and within each the
	   blocks of the locations, each with the rows of all emission
	   wavelengths in order. --                         -------------- */

typedef struct {
	Atom       *atom;
	AtomicLine *PRDline, *XRDline;
	bool_t      initialize;
	double      waveratio, *Yj, *adamp;
	long       *blocksize;
	int         sub; /* the subordinate line */
} PRDjob;

/* --- Absorption grid of XRDline at location k, in Doppler units -- */

static void prdAbsGrid(RHState *rh, Atom *atom, AtomicLine *XRDline, int k, double *q_abs)
{
	int la;

	for (la = 0; la < XRDline->Nlambda; la++)
		q_abs[la] = (XRDline->lambda[la] - XRDline->lambda0) * CLIGHT /
					(XRDline->lambda0 * atomState(rh, atom)->vbroad[k]);
}

/* ------- begin -------------------------- prdBlockSizes.c --------- */

static void prdBlockSizes(RHState *rh, int kbeg, int kend, int nt, void *arg)
{
	PRDjob     *job     = (PRDjob *) arg;
	AtomicLine *PRDline = job->PRDline, *XRDline = job->XRDline;
	int         la, k, Np, m0;
	long        n;
	double      q_emit, q0, qN, *q_abs;

	(void) nt;

	if (RH_MALLOC(rh, q_abs, XRDline->Nlambda) != RH_OK)
		return; /* recorded by RH_MALLOC; parallelFor returns it */
	for (k = kbeg; k < kend; k++) {
		prdAbsGrid(rh, job->atom, XRDline, k, q_abs);
		n = 0;
		for (la = 0; la < PRDline->Nlambda; la++) {
			q_emit = (PRDline->lambda[la] - PRDline->lambda0) * CLIGHT /
					 (PRDline->lambda0 * atomState(rh, job->atom)->vbroad[k]);
			Np = prdGrid(q_emit, job->waveratio, &q0, &qN);
			n += prdFoldRange(XRDline->Nlambda, q_abs, q0, Np, XRDline->symmetric, &m0);
		}
		job->blocksize[k] = n;
	}
	free(q_abs);
}
/* ------- end ---------------------------- prdBlockSizes.c --------- */

/* ------- begin -------------------------- prdIntegrate.c ---------- */

static rh_status prdIntegrateRange(RHState *rh, int kbeg, int kend, int nt, void *arg)
{
	const char routineName[] = "PRDScatter";

	PRDjob      *job     = (PRDjob *) arg;
	Atom        *atom    = job->atom;
	AtomicLine  *PRDline = job->PRDline, *XRDline = job->XRDline;
	register int la, k, lap;
	int          Np, m0, len, m;
	long         pos;
	double       q_emit, q0, qN, *q_abs = NULL, *qp = NULL, *qu = NULL, *gw = NULL, *W = NULL, *J_k = NULL,
						   gnorm, g, scatInt, wsum;
	prdw_t       *wbuf;
	RHBlockStore *st     = lineState(rh, job->PRDline)->prd_store;
	RHBlockRange *range  = NULL;
	rh_status     result = RH_OK;

	(void) nt;

	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, J_k, XRDline->Nlambda));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, q_abs, XRDline->Nlambda));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, W, XRDline->Nlambda));
	RH_TRY_GOTO(result, cleanup,
				st->ops->open_range(rh, st, job->sub, kbeg, kend, job->initialize, &range));

	for (k = kbeg; k < kend; k++) {
		RH_TRY_GOTO(result, cleanup, st->ops->block(rh, range, k, routineName, &wbuf));
		g = atomState(rh, atom)->n[XRDline->i][k] * XRDline->Bij / job->Yj[k];

		/* --- Local mean intensity (in the gas frame for hybrid PRD)
			   and absorption grid in Doppler units --     -------------- */

		for (la = 0; la < XRDline->Nlambda; la++)
			J_k[la] = (rh->options->input.PRD_angle_dep == PRD_ANGLE_APPROX)
						  ? rh->solver->radiation.Jgas[XRDline->Nblue + la][k]
						  : rh->solver->radiation.J[XRDline->Nblue + la][k];
		prdAbsGrid(rh, atom, XRDline, k, q_abs);

		/* --- Loop over emission wavelengths --         -------------- */

		pos = 0;
		for (la = 0; la < PRDline->Nlambda; la++) {
			q_emit = (PRDline->lambda[la] - PRDline->lambda0) * CLIGHT /
					 (PRDline->lambda0 * atomState(rh, atom)->vbroad[k]);
			Np  = prdGrid(q_emit, job->waveratio, &q0, &qN);
			len = prdFoldRange(XRDline->Nlambda, q_abs, q0, Np, XRDline->symmetric, &m0);
			if (pos + len > job->blocksize[k])
				RH_TRY_GOTO(result, cleanup, prdBlockError(rh, routineName, k, pos + len, job->blocksize[k]));

			if (job->initialize) {

				/* --- Redistribution weights on the fine grid, with
					   the integration weights of prdQuadWeight (see
					   prdfold.c), folded with the interpolation
					   coefficients and normalized -- ----------------- */

				RH_TRY_GOTO(result, cleanup, RH_REALLOC(rh, gw, Np));
				RH_TRY_GOTO(result, cleanup, RH_REALLOC(rh, qp, Np));
				RH_TRY_GOTO(result, cleanup, RH_REALLOC(rh, qu, Np));
				prdFineGrid(q0, Np, XRDline->symmetric, qp);
				prdFineGrid(q0, Np, FALSE, qu); /* GII: unfolded grid */
				gnorm = 0.0;
				for (lap = 0; lap < Np; lap++) {
					gw[lap] = GII(job->adamp[k], job->waveratio, q_emit, qu[lap]) *
							  prdQuadWeight(lap, Np);
					gnorm += gw[lap];
				}
				for (m = 0; m < len; m++) W[m] = 0.0;
				prdFold(rh, XRDline->Nlambda, q_abs, Np, qp, gw, m0, len, W);
				for (m = 0; m < len; m++) wbuf[pos + m] = (prdw_t) (W[m] / gnorm);
			}

			/* --- The integral: a dot product with J on the line's
				   grid, accumulated in double, divided by the sum of
				   the stored weights: the row is 1 to double
				   rounding, not to that of prdw_t (N-56) -- -------------- */

			scatInt = 0.0;
			wsum    = 0.0;
			for (m = 0; m < len; m++) {
				scatInt += (double) wbuf[pos + m] * J_k[m0 + m];
				wsum += (double) wbuf[pos + m];
			}
			lineState(rh, PRDline)->rho_prd[la][k] += g * scatInt / wsum;
			pos += len;
		}
		if (pos != job->blocksize[k])
			RH_TRY_GOTO(result, cleanup, prdBlockError(rh, routineName, k, pos, job->blocksize[k]));
	}
	result = st->ops->close_range(rh, &range, routineName, TRUE);

cleanup:
	(void) st->ops->close_range(rh, &range, routineName, FALSE);
	free(J_k);
	free(q_abs);
	free(W);
	free(qp);
	free(qu);
	free(gw);
	return result;
}

/* --- The work function of parallelFor: a failure is recorded (Fail)
	   and stops the loop --                            -------------- */

static void prdIntegrate(RHState *rh, int kbeg, int kend, int nt, void *arg)
{
	(void) prdIntegrateRange(rh, kbeg, kend, nt, arg);
}
/* ------- end ---------------------------- prdIntegrate.c ---------- */

rh_status PRDScatter(RHState *rh, AtomicLine *PRDline)
{
	const char   routineName[] = "PRDScatter";
	register int la, k, kxrd;
	char         label[MAX_MESSAGE_LENGTH];
	int          Nsubordinate;
	double       cDop, *adamp = NULL, *Yj = NULL, *denom = NULL;
	Atom        *atom;
	AtomicLine **XRD = NULL;
	PRDjob       job;
	rh_status    result  = RH_OK;
	double       t_start = wallClock();

	job.initialize = FALSE; /* until prdEnsureStore says: cleanup reads it */

	/* --- Routine for angle-averaged and hybrid angle-dependent
		   approximation. In the latter Jgas is used instead of J -- -- */

	atom = PRDline->atom;
	RH_ASSERT(rh, PRDline->PRD, routineName, "Line %d -> %d of %2s is not a PRD line",
			  PRDline->j, PRDline->i, atom->ID);
	RH_TRY(stageTimer(rh, 3, STAGE_START, NULL));

	/* --- Set XRD line array --                         -------------- */

	if (rh->options->input.XRD)
		Nsubordinate = 1 + PRDline->Nxrd;
	else
		Nsubordinate = 1;

	RH_TRY(RH_MALLOC(rh, XRD, Nsubordinate));
	XRD[0] = PRDline;
	if (rh->options->input.XRD) {
		for (kxrd = 0; kxrd < PRDline->Nxrd; kxrd++)
			XRD[kxrd + 1] = PRDline->xrd[kxrd];
	}

	/* --- Initialize the emission profile ratio rho --  -------------- */

	for (la = 0; la < PRDline->Nlambda; la++) {
		for (k = 0; k < rh->atmos->Nspace; k++) {
			lineState(rh, PRDline)->rho_prd[la][k] = 1.0;
		}
	}
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, Yj, rh->atmos->Nspace));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, denom, rh->atmos->Nspace));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, adamp, rh->atmos->Nspace));
	cDop = (NM_TO_M * PRDline->lambda0) / (4.0 * PI);

	prdInflow(rh, atom, PRDline, XRD, Nsubordinate, Yj);
	for (k = 0; k < rh->atmos->Nspace; k++) {
		adamp[k] = (PRDline->Grad + lineState(rh, PRDline)->Qelast[k]) * cDop / atomState(rh, atom)->vbroad[k];

		/* --- Denominator 1 + sum_x g_x Jbar(x) of rho (see prdInflow) - */

		denom[k] = 1.0;
		for (kxrd = 0; kxrd < Nsubordinate; kxrd++)
			denom[k] += atomState(rh, atom)->n[XRD[kxrd]->i][k] * lineState(rh, XRD[kxrd])->Rij[k] / Yj[k];
	}

	job.atom    = atom;
	job.PRDline = PRDline;
	job.Yj      = Yj;
	job.adamp   = adamp;
	RH_TRY_GOTO(result, cleanup, prdEnsureStore(rh, PRDline, routineName, Nsubordinate, &job.initialize));

	/* --- Sizes of the locations' blocks of weights, for each
		   subordinate line: computed with the weights, kept with the
		   line --                                       -------------- */

	if (job.initialize) {
		free(lineState(rh, PRDline)->prd_block);
		RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, lineState(rh, PRDline)->prd_block, (size_t) Nsubordinate * rh->atmos->Nspace));
	}

	/* --- Loop over subordinate lines --                -------------- */

	for (kxrd = 0; kxrd < Nsubordinate; kxrd++) {
		job.XRDline   = XRD[kxrd];
		job.waveratio = job.XRDline->lambda0 / PRDline->lambda0;
		job.blocksize = lineState(rh, PRDline)->prd_block + (size_t) kxrd * rh->atmos->Nspace;

		/* --- Where each location's block of weights sits in the file -- */

		if (job.initialize)
			RH_TRY_GOTO(result, cleanup,
						parallelFor(rh, rh->atmos->Nspace, rh->run.Nthreads, prdBlockSizes, &job));
		job.sub = kxrd;
		lineState(rh, PRDline)->prd_store->ops->set_sizes(lineState(rh, PRDline)->prd_store, kxrd, job.blocksize);

		/* --- Loop over all spatial locations --          -------------- */

		RH_TRY_GOTO(result, cleanup,
					parallelFor(rh, rh->atmos->Nspace, rh->run.Nthreads, prdIntegrate, &job));
	}
	if (job.initialize)
		lineState(rh, PRDline)->prd_store->ops->finish(rh, lineState(rh, PRDline)->prd_store);
	for (la = 0; la < PRDline->Nlambda; la++) {
		for (k = 0; k < rh->atmos->Nspace; k++) lineState(rh, PRDline)->rho_prd[la][k] /= denom[k];
	}

	if (job.initialize) workAdd(rh, WORK_PRDWEIGHTS, wallClock() - t_start); /* a call that builds the weights (B-155) */
	snprintf(label, sizeof(label), "Scatter Int %5.1f", PRDline->lambda0);
	RH_TRY_GOTO(result, cleanup, stageTimer(rh, 3, STAGE_POLL, label));

cleanup:
	if (result != RH_OK && job.initialize) prdDropStore(rh, PRDline);
	free(XRD);
	free(Yj);
	free(denom);
	free(adamp);
	return result;
}
/* ------- end ---------------------------- PRDScatter.c ------------ */

/* ------- begin -------------------------- PRDAngleScatter.c ------- */

/* --- Angle-dependent PRD (P-14). For every emission wavelength,
	   direction and location the integral runs over all absorption
	   directions and, on a fine grid, over absorption wavelength, with
	   the intensity of each direction linearly interpolated from the
	   line's grid. It is folded into weights on the line's grid as in
	   PRDScatter, normalized by the sum of the redistribution weights
	   over all absorption directions, and stored per location: rows in
	   the order emission wavelength, emission ray and direction,
	   absorption ray and direction. The intensities of all absorption
	   directions are read once per call (they used to be read again for
	   every emission wavelength and direction), and the loop over
	   locations is threaded. --                        -------------- */

typedef struct {
	Atom         *atom;
	AtomicLine   *PRDline;
	bool_t        initialize;
	int           Ndir;
	double       *g, *denom, *adamp, *sv, **v_los, **v_in, *Iall;
	RayDir       *dir_out, *dir_in; /* cosines of the outgoing (rays) and incoming (prd_in) directions */
	PRDQuadrature in;               /* the incoming directions (N-78); Ndir = 2 in.N */
	bool_t        borrowed;         /* in is the model's rays: v_in is v_los, a pair is the same by index */
	long         *blocksize;
} PRDAngleJob;

/* --- Two directions that are numerically the same, or opposite, which
	   2-D and 3-D leave out of the integral as the singular theta = 0 pair
	   (a ray run: its direction is one of the main run's, to the digits
	   of its input) -- ------------------------------------------- */

#define PRD_SAME_LIMIT 1.0e-12

static bool_t prdParallel(const RayDir *a, const RayDir *b)
{
	double c = a->mux * b->mux + a->muy * b->muy + a->muz * b->muz;

	return 1.0 - fabs(c) < PRD_SAME_LIMIT;
}

/* --- Pairs of outgoing and incoming directions that are nearly
	   parallel (2-D and 3-D; 1-D RII is azimuth averaged and handles
	   theta = 0): the kernel of RII is, in absorption frequency, a
	   Gaussian of sigma = sqrt(1 - |cos theta|) Doppler widths, which
	   the fine grid of spacing PRD_DQ resolves only for sigma > PRD_DQ / 2
	   (theta of about 10 degrees; the trapezoid error grows like
	   exp(-2 pi^2 sigma^2 / PRD_DQ^2), N-86). A WARNING, once per run,
	   naming the closest pair -- --------------------------------- */

static void prdWarnNearParallel(RHState *rh, const PRDAngleJob *job)
{
	const char routineName[] = "PRDAngleScatter";
	int        mu, mup, bmu = -1, bmup = -1;
	double     c, best = 2.0, limit = 0.25 * PRD_DQ * PRD_DQ;

	if (rh->atmos->Ndim < 2 || rh->solver->radiation.prd_near_warned) return;
	for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
		for (mup = 0; mup < job->in.N; mup++) {
			if (job->borrowed ? (mu == mup) : prdParallel(&job->dir_out[mu], &job->dir_in[mup])) continue;
			c = fabs(job->dir_out[mu].mux * job->dir_in[mup].mux + job->dir_out[mu].muy * job->dir_in[mup].muy +
					 job->dir_out[mu].muz * job->dir_in[mup].muz);
			if (1.0 - c < best) {
				best = 1.0 - c;
				bmu  = mu;
				bmup = mup;
			}
		}
	}
	if (bmu < 0 || best >= limit) return;
	rh->solver->radiation.prd_near_warned = TRUE;
	Warning(rh, routineName,
			"Angle-dependent PRD (prd.angle_dependence = \"full\"): the outgoing direction %d (mux = %g, muy = %g,"
			" muz = %g) and the incoming direction %d (mux = %g, muy = %g, muz = %g) of the quadrature are only"
			" %.2f degrees apart (1 - |cos| = %.3g < PRD_DQ^2 / 4 = %.3g). The angle-dependent redistribution of"
			" nearly parallel directions (about 10 degrees or less) is not resolved by the frequency grid of the"
			" integral (spacing PRD_DQ = %g Doppler widths) and is inaccurate for such pairs (N-86)",
			bmu, job->dir_out[bmu].mux, job->dir_out[bmu].muy, job->dir_out[bmu].muz, bmup, job->dir_in[bmup].mux,
			job->dir_in[bmup].muy, job->dir_in[bmup].muz, acos(fmin(1.0, 1.0 - best)) * 180.0 / PI, best, limit,
			PRD_DQ);
}

/* --- Emission wavelength in Doppler units for (la, mu, to_obs), and
	   absorption grid of direction d = 2 mup + to_obs_p, at location k */

static double prdAngleEmit(RHState *rh, PRDAngleJob *job, int k, int la, int mu, bool_t to_obs)
{
	AtomicLine *line = job->PRDline;
	double      q    = (line->lambda[la] - line->lambda0) * CLIGHT /
			   (line->lambda0 * atomState(rh, job->atom)->vbroad[k]);

	return (to_obs) ? q + job->v_los[mu][k] : q - job->v_los[mu][k];
}

static void prdAngleAbsGrid(RHState *rh, PRDAngleJob *job, int k, int d, double *v_abs)
{
	AtomicLine *line = job->PRDline;
	int         lap, mup = d / 2;
	bool_t      to_obs_p = d % 2;

	for (lap = 0; lap < line->Nlambda; lap++) {
		v_abs[lap] = (line->lambda[lap] - line->lambda0) * CLIGHT /
					 (line->lambda0 * atomState(rh, job->atom)->vbroad[k]);
		v_abs[lap] += (to_obs_p) ? job->v_in[mup][k] : -job->v_in[mup][k];
	}
}

static void prdAngleBlockSizes(RHState *rh, int kbeg, int kend, int nt, void *arg)
{
	PRDAngleJob *job  = (PRDAngleJob *) arg;
	AtomicLine  *line = job->PRDline;
	int          k, la, mu, to_obs, d, Np, m0;
	long         n;
	double       v_emit, v0, vN, *v_abs;

	(void) nt;

	if (RH_MALLOC(rh, v_abs, (size_t) job->Ndir * line->Nlambda) != RH_OK)
		return; /* recorded by RH_MALLOC; parallelFor returns it */
	for (k = kbeg; k < kend; k++) {
		for (d = 0; d < job->Ndir; d++) prdAngleAbsGrid(rh, job, k, d, v_abs + d * line->Nlambda);
		n = 0;
		for (la = 0; la < line->Nlambda; la++) {
			for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
				for (to_obs = 0; to_obs <= 1; to_obs++) {
					v_emit = prdAngleEmit(rh, job, k, la, mu, to_obs);
					Np     = prdGrid(v_emit, 1.0, &v0, &vN);
					for (d = 0; d < job->Ndir; d++)
						n += prdFoldRange(line->Nlambda, v_abs + d * line->Nlambda, v0, Np, FALSE,
										  &m0);
				}
			}
		}
		job->blocksize[k] = n;
	}
	free(v_abs);
}

static rh_status prdAngleIntegrateRange(RHState *rh, int kbeg, int kend, int nt, void *arg)
{
	const char routineName[] = "PRDAngleScatter";

	PRDAngleJob *job  = (PRDAngleJob *) arg;
	AtomicLine  *line = job->PRDline;
	int          Nl = line->Nlambda, k, la, mu, mup, to_obs, d, lap, lamu, Np, m, *m0 = NULL, *len = NULL,
		Nrow;
	long   pos, start;
	double v_emit, v0, vN, *vp = NULL, *v_abs = NULL, *rii = NULL, *W = NULL, norm, wmup, s, wsum,
						   *I_d, phi;
	bool_t        same;
	prdw_t       *wbuf;
	RHBlockStore *st     = lineState(rh, job->PRDline)->prd_store;
	RHBlockRange *range  = NULL;
	rh_status     result = RH_OK;

	(void) nt;

	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, v_abs, (size_t) job->Ndir * Nl));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, W, (size_t) job->Ndir * Nl));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, m0, job->Ndir));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, len, job->Ndir));
	RH_TRY_GOTO(result, cleanup, st->ops->open_range(rh, st, 0, kbeg, kend, job->initialize, &range));

	for (k = kbeg; k < kend; k++) {
		RH_TRY_GOTO(result, cleanup, st->ops->block(rh, range, k, routineName, &wbuf));
		for (d = 0; d < job->Ndir; d++) prdAngleAbsGrid(rh, job, k, d, v_abs + d * Nl);

		pos = 0;
		for (la = 0; la < Nl; la++) {
			for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
				for (to_obs = 0; to_obs <= 1; to_obs++) {
					lamu   = 2 * (rh->model->rays.Nrays * la + mu) + to_obs;
					v_emit = prdAngleEmit(rh, job, k, la, mu, to_obs);
					Np     = prdGrid(v_emit, 1.0, &v0, &vN);

					Nrow = 0;
					for (d = 0; d < job->Ndir; d++) {
						len[d] = prdFoldRange(Nl, v_abs + d * Nl, v0, Np, FALSE, &m0[d]);
						Nrow += len[d];
					}
					if (pos + Nrow > job->blocksize[k])
						RH_TRY_GOTO(result, cleanup,
									prdBlockError(rh, routineName, k, pos + Nrow, job->blocksize[k]));
					if (job->initialize) {

						/* --- RII(x, mu, x', mu') / phi(x, mu) on the fine
							   grid, with the integration weights of
							   prdQuadWeight and the weight of the absorption direction; folded
							   per direction, normalized over all of them -- */

						phi = (rh->atmos->moving || (line->polarizable && stokesMode(rh) == FULL_STOKES))
								  ? lineState(rh, line)->phi[lamu][k]
								  : lineState(rh, line)->phi[la][k];
						RH_TRY_GOTO(result, cleanup, RH_REALLOC(rh, rii, Np));
						RH_TRY_GOTO(result, cleanup, RH_REALLOC(rh, vp, Np));
						prdFineGrid(v0, Np, FALSE, vp);
						norm = 0.0;
						for (m = 0; m < Nrow; m++) W[m] = 0.0;
						for (d = 0, start = 0; d < job->Ndir; start += len[d], d++) {
							mup  = d / 2;
							wmup = 0.5 * job->in.wmu[mup];
							same = (job->borrowed) ? (mu == mup) : prdParallel(&job->dir_out[mu], &job->dir_in[mup]);
							for (lap = 0; lap < Np; lap++) {
								rii[lap] = rh->ops->rii(rh, v_emit, vp[lap], job->adamp[k], &job->dir_out[mu],
														&job->dir_in[mup], same) *
										   (job->sv[k] / phi) * prdQuadWeight(lap, Np) * wmup;
								norm += rii[lap];
							}
							prdFold(rh, Nl, v_abs + d * Nl, Np, vp, rii, m0[d], len[d], W + start);
						}
						if (norm == 0.0) {
							result = Fail(rh, RH_E_INPUT, routineName,
										  "No incoming direction of the angle-dependent PRD integral differs from the"
										  " outgoing direction %d (mux = %g, muy = %g, muz = %g): the quadrature of the main"
										  " run has this direction only. Use a main run with more directions, or"
										  " prd.angle_dependence = \"averaged\" or \"approximate\"",
										  mu, job->dir_out[mu].mux, job->dir_out[mu].muy, job->dir_out[mu].muz);
							goto cleanup;
						}
						for (m = 0; m < Nrow; m++) wbuf[pos + m] = (prdw_t) (W[m] / norm);
					}

					/* --- Sum over absorption directions of the dot
						   products with the intensity --     -------------- */

					s    = 0.0;
					wsum = 0.0;
					for (d = 0, start = pos; d < job->Ndir; start += len[d], d++) {
						I_d = job->Iall + ((size_t) k * job->Ndir + d) * Nl;
						for (m = 0; m < len[d]; m++) {
							s += (double) wbuf[start + m] * I_d[m0[d] + m];
							wsum += (double) wbuf[start + m];
						}
					}
					s /= wsum; /* the row sums to 1 in double (N-56) */
					lineState(rh, line)->rho_prd[lamu][k] = (1.0 + job->g[k] * s) / job->denom[k];
					pos += Nrow;
				}
			}
		}
		if (pos != job->blocksize[k])
			RH_TRY_GOTO(result, cleanup, prdBlockError(rh, routineName, k, pos, job->blocksize[k]));
	}
	result = st->ops->close_range(rh, &range, routineName, TRUE);

cleanup:
	(void) st->ops->close_range(rh, &range, routineName, FALSE);
	free(v_abs);
	free(W);
	free(m0);
	free(len);
	free(vp);
	free(rii);
	return result;
}

/* --- The work function of parallelFor: a failure is recorded (Fail)
	   and stops the loop --                            -------------- */

static void prdAngleIntegrate(RHState *rh, int kbeg, int kend, int nt, void *arg)
{
	(void) prdAngleIntegrateRange(rh, kbeg, kend, nt, arg);
}

rh_status PRDAngleScatter(RHState *rh, AtomicLine *PRDline)
{
	const char   routineName[] = "PRDAngleScatter";
	register int k, mu, lap, d;
	char         label[MAX_MESSAGE_LENGTH];
	double       cDop, Jbar, *Yj = NULL, *Irow;
	Atom        *atom;
	PRDAngleJob  job;
	rh_status    result  = RH_OK;
	double       t_start = wallClock();

	/* --- Calculate the angle-dependent scattering integral when
		   angle-dependent scattering is requested. --   -------------- */

	atom = PRDline->atom;

	RH_ASSERT(rh, PRDline->PRD, routineName, "Line %d -> %d of %2s is not a PRD line",
			  PRDline->j, PRDline->i, atom->ID);
	RH_TRY(stageTimer(rh, 3, STAGE_START, NULL));

	cDop = (NM_TO_M * PRDline->lambda0) / (4.0 * PI);

	job.atom = atom;
	RH_TRY(prdEnsureStore(rh, PRDline, routineName, 1, &job.initialize));
	job.PRDline  = PRDline;
	job.in       = prdIncoming(rh);
	job.borrowed = (job.in.mux == rh->model->rays.mux);
	job.Ndir     = 2 * job.in.N;
	job.Iall     = NULL;
	job.g        = NULL;
	job.denom    = NULL;
	job.adamp    = NULL;
	job.sv       = NULL;
	job.v_los    = NULL;
	job.v_in     = NULL;
	job.dir_out  = NULL;
	job.dir_in   = NULL;
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, job.g, rh->atmos->Nspace));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, job.denom, rh->atmos->Nspace));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, job.adamp, rh->atmos->Nspace));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, job.sv, rh->atmos->Nspace));
	RH_TRY_GOTO(result, cleanup, allocMatrixDouble(rh, rh->model->rays.Nrays, rh->atmos->Nspace, &job.v_los));
	if (job.borrowed)
		job.v_in = job.v_los;
	else
		RH_TRY_GOTO(result, cleanup, allocMatrixDouble(rh, job.in.N, rh->atmos->Nspace, &job.v_in));
	if (job.initialize) {
		free(lineState(rh, PRDline)->prd_block);
		RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, lineState(rh, PRDline)->prd_block, rh->atmos->Nspace));
	}
	job.blocksize = lineState(rh, PRDline)->prd_block;
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, Yj, rh->atmos->Nspace));

	/* --- Inflow Yj into the upper level and the weight g of the
		   scattering integral (see prdInflow) --         -------------- */

	prdInflow(rh, atom, PRDline, &PRDline, 1, Yj);
	for (k = 0; k < rh->atmos->Nspace; k++) {
		job.g[k]     = atomState(rh, atom)->n[PRDline->i][k] * PRDline->Bij / Yj[k];
		Jbar         = lineState(rh, PRDline)->Rij[k] / PRDline->Bij;
		job.denom[k] = 1.0 + job.g[k] * Jbar;
		job.sv[k]    = 1.0 / (SQRTPI * atomState(rh, atom)->vbroad[k]);
		job.adamp[k] = (PRDline->Grad + lineState(rh, PRDline)->Qelast[k]) * cDop / atomState(rh, atom)->vbroad[k];
	}

	/* --- Line-of-sight velocity in Doppler units --    -------------- */

	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, job.dir_out, (size_t) rh->model->rays.Nrays));
	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, job.dir_in, (size_t) job.in.N));
	for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
		job.dir_out[mu].mux = rh->model->rays.mux[mu];
		job.dir_out[mu].muy = rh->model->rays.muy[mu];
		job.dir_out[mu].muz = rh->model->rays.muz[mu];
		for (k = 0; k < rh->atmos->Nspace; k++)
			job.v_los[mu][k] = rh->ops->vproject_dir(rh, k, &job.dir_out[mu]) / atomState(rh, atom)->vbroad[k];
	}
	for (mu = 0; mu < job.in.N; mu++) {
		job.dir_in[mu].mux = job.in.mux[mu];
		job.dir_in[mu].muy = job.in.muy[mu];
		job.dir_in[mu].muz = job.in.muz[mu];
		if (!job.borrowed)
			for (k = 0; k < rh->atmos->Nspace; k++)
				job.v_in[mu][k] = rh->ops->vproject_dir(rh, k, &job.dir_in[mu]) / atomState(rh, atom)->vbroad[k];
	}

	/* --- Specific intensity of every absorption direction d = 2 mup
		   + to_obs_p and wavelength of the line, read once, and stored
		   per location (Iall[k][d][lap]), so that each location's
		   intensities are contiguous. That is 2 Nrays times what the
		   old code held (one direction at a time), the same order as
		   the line's per-ray profiles --                 -------------- */

	RH_TRY_GOTO(result, cleanup, RH_MALLOC(rh, job.Iall, (size_t) job.Ndir * PRDline->Nlambda * rh->atmos->Nspace));
	Irow = (double *) malloc(rh->atmos->Nspace * sizeof(double));
	if (Irow == NULL) {
		result = Fail(rh, RH_E_NOMEM, routineName, "Out of memory");
		goto cleanup;
	}
	for (d = 0; d < job.Ndir; d++)
		for (lap = 0; lap < PRDline->Nlambda; lap++) {
			if ((result = readImu(rh, PRDline->Nblue + lap, d / 2, d % 2, Irow)) != RH_OK) {
				free(Irow);
				goto cleanup;
			}
			for (k = 0; k < rh->atmos->Nspace; k++)
				job.Iall[((size_t) k * job.Ndir + d) * PRDline->Nlambda + lap] = Irow[k];
		}
	free(Irow);

	/* --- RII is called from several threads; a geometry that does not
		   implement it stops here, in this thread --     -------------- */

	if (job.initialize) prdWarnNearParallel(rh, &job);
	if (job.initialize) (void) rh->ops->rii(rh, 0.0, 0.0, job.adamp[0], &job.dir_out[0], &job.dir_out[0], TRUE);

	if (job.initialize)
		RH_TRY_GOTO(result, cleanup,
					parallelFor(rh, rh->atmos->Nspace, rh->run.Nthreads, prdAngleBlockSizes, &job));
	lineState(rh, PRDline)->prd_store->ops->set_sizes(lineState(rh, PRDline)->prd_store, 0, job.blocksize);
	RH_TRY_GOTO(result, cleanup,
				parallelFor(rh, rh->atmos->Nspace, rh->run.Nthreads, prdAngleIntegrate, &job));
	if (job.initialize)
		lineState(rh, PRDline)->prd_store->ops->finish(rh, lineState(rh, PRDline)->prd_store);

	if (job.initialize) {
		RH_TRY_GOTO(result, cleanup, prdRecordBuild(rh, PRDline, job.adamp));
		workAdd(rh, WORK_PRDWEIGHTS, wallClock() - t_start); /* a call that builds the weights (B-155) */
		rh->solver->work.prd_angle_builds++;                 /* of the angle-dependent kind (F-33) */
	}
	snprintf(label, sizeof(label), "Scatter Int %5.1f", PRDline->lambda0);
	RH_TRY_GOTO(result, cleanup, stageTimer(rh, 3, STAGE_POLL, label));

cleanup:
	if (result != RH_OK && job.initialize) prdDropStore(rh, PRDline);
	free(job.Iall);
	free(job.g);
	free(job.denom);
	free(job.adamp);
	free(job.sv);
	if (!job.borrowed && job.v_in != NULL) freeMatrix(rh, (void **) job.v_in);
	freeMatrixClear(rh, (void ***) &job.v_los);
	free(job.dir_out);
	free(job.dir_in);
	free(Yj);
	return result;
}
/* ------- end ---------------------------- PRDAngleScatter.c ------- */
