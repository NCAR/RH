/* ------- file: -------------------------- opacity.c ---------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Feb 22 16:59:47 2024 --

	   --------------------------                      ----------RH-- */

/* --- Evaluate the total opacity and emissivity due to the active set
	   of transitions at the wavelength pointed to by structure as->
	   In addition, fill the matrices ->Vij[Nactive][Nspace],
	   ->gij[Nactive][Nspace], and ->wla[Nactive][Nspace].

 Note: In moving atmospheres check whether the opacity along the ray
	   (to_obs == TRUE) or in the opposite direction
	   (to_obs == FALSE) is required.

 Note: If bool initialize is set the gij and Vij of all members of the
	   active set are updated. Otherwise, only the bound-bound
	   transitions are updated. This prevents unnecessary duplicate
	   calculations for bound-free transitions in moving atmospheres.

 Note: If rt->polarized is set the diagonal elements \phi_I of the
	   absorption matrix \Phi (see for instance: J.O. Stenflo, 1994,
	   in "Solar Magnetic Fields", p. 115.) are used to calculate the
	   opacity and emissivity. This allows also a solution in the
	   "Polarization-free" approximation.

  See: J. Trujillo Bueno & E. Landi. Degli'Innocenti 1996,
	   Solar Physics 164, pp 135-153.
	   --                                              -------------- */

#include <stdlib.h>
#include <math.h>
#include <pthread.h>

#include "rh.h"
#include "simd.h"
#include "error.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "inputs.h"
#include "prdh.h"
#include "constant.h"
#include "geometryops.h"
#include "state.h"

/* --- The row of rho of angle-dependent PRD for wavelength la and direction (mu, to_obs): while the PRD is still
	   angle-averaged (F-33) the one row of the wavelength, afterwards the row of the direction -- ------- */

static int prdRhoRow(const RHState *rh, int la, int mu, int to_obs)
{
	if (rh->solver->outer.prdStage == PRD_STAGE_AVERAGED) return la;
	return 2 * (rh->model->rays.Nrays * la + mu) + to_obs;
}

/* --- Function prototypes --                          -------------- */

double MolProfile(RHState *rh, MolecularLine *mrt, int k, int mu, bool_t to_obs,
				  double  lambda,
				  double *phi_Q, double *phi_U, double *phi_V,
				  double *psi_Q, double *psi_U, double *psi_V);

/* --- Global variables --                             -------------- */

/* --- Loops over depth of the active opacity, factored out so that
	   their arrays are restrict (they do not overlap) and the loops
	   vectorize (P-7, see simd.h). The arithmetic is that of the loops
	   they replace, operation for operation. --        -------------- */

static void lineVij(int Nspace, double gijk, double Bijxhc_4PI,
					const float *restrict phi, double *restrict gij,
					double *restrict Vij)
{
	int k;

	RH_SIMD
	for (k = 0; k < Nspace; k++) {
		gij[k] = gijk;
		Vij[k] = Bijxhc_4PI * phi[k];
	}
}

static void addOpacity(int Nspace, double twohnu3_c2, const double *restrict Vij,
					   const double *restrict gij, const double *restrict n_i,
					   const double *restrict n_j, double *restrict chi,
					   double *restrict eta)
{
	int k;

	RH_SIMD
	for (k = 0; k < Nspace; k++) {
		chi[k] += Vij[k] * (n_i[k] - gij[k] * n_j[k]);
		eta[k] += twohnu3_c2 * gij[k] * Vij[k] * n_j[k];
	}
}

/* --- Stokes Q, U, V opacity and emissivity of one line, plus the
	   magneto-optical terms when psi_Q != NULL, in one pass over depth
	   as in the loop they replace --                   -------------- */

static void addStokesOpacity(int Nspace, double Bijxhc_4PI, double twohnu3_c2,
							 const double *restrict gij, const double *restrict n_i,
							 const double *restrict n_j, const float *restrict phi_Q,
							 const float *restrict phi_U, const float *restrict phi_V,
							 const float *restrict psi_Q, const float *restrict psi_U,
							 const float *restrict psi_V, double *restrict chi_Q,
							 double *restrict chi_U, double *restrict chi_V,
							 double *restrict chip_Q, double *restrict chip_U,
							 double *restrict chip_V, double *restrict eta_Q,
							 double *restrict eta_U, double *restrict eta_V)
{
	int k;

#define STOKES_OPACITY(MAGNETO_OPTICAL)                                \
	RH_SIMD                                                            \
	for (k = 0; k < Nspace; k++) {                                     \
		double chi_l = Bijxhc_4PI * (n_i[k] - gij[k] * n_j[k]), eta_l; \
                                                                       \
		chi_Q[k] += chi_l * phi_Q[k];                                  \
		chi_U[k] += chi_l * phi_U[k];                                  \
		chi_V[k] += chi_l * phi_V[k];                                  \
		if (MAGNETO_OPTICAL) {                                         \
			chip_Q[k] += chi_l * psi_Q[k];                             \
			chip_U[k] += chi_l * psi_U[k];                             \
			chip_V[k] += chi_l * psi_V[k];                             \
		}                                                              \
		eta_l = Bijxhc_4PI * twohnu3_c2 * gij[k] * n_j[k];             \
		eta_Q[k] += eta_l * phi_Q[k];                                  \
		eta_U[k] += eta_l * phi_U[k];                                  \
		eta_V[k] += eta_l * phi_V[k];                                  \
	}

	if (psi_Q != NULL) {
		STOKES_OPACITY(1)
	} else {
		STOKES_OPACITY(0)
	}
#undef STOKES_OPACITY
}

/* ------- begin -------------------------- Opacity.c --------------- */

rh_status Opacity(RHState *rh, int nspect, int mu, bool_t to_obs, bool_t initialize)
{
	const char   routineName[] = "Opacity";
	register int k, n, nact;

	int    la, i, j, vi, vj, lamu, nt, NrecStokes, id0, id1;
	double gijk, twohnu3_c2, twohc, hc_4PI, hc_k, hc, fourPI,
		*n_i, *n_j, Bijxhc_4PI = 0.0, wlambda,
					*chi_Q = NULL, *chi_U = NULL, *chi_V = NULL,
					*eta_Q, *eta_U, *eta_V,
					*chip_Q = NULL, *chip_U = NULL, *chip_V = NULL,
					rho_int, frac;
	float *phi = NULL, *phi_Q = NULL, *phi_U = NULL, *phi_V = NULL,
		  *psi_Q = NULL, *psi_U = NULL, *psi_V = NULL;
	bool_t solveStokes = FALSE;

	Atom            *atom;
	Molecule        *molecule;
	AtomicLine      *line;
	AtomicContinuum *continuum;
	MolecularLine   *mrt;
	ActiveSet       *as;
	ActiveBuffers   *ab;

	/* --- Some useful constants --                          ---------- */

	hc     = HPLANCK * CLIGHT;
	fourPI = 4.0 * PI;
	hc_4PI = hc / fourPI;
	twohc  = 2.0 * hc / CUBE(NM_TO_M);
	hc_k   = hc / (KBOLTZMANN * NM_TO_M);

	as = &rh->model->spectrum.as[nspect];
	ab = &rh->solver->opacity.buf[nspect];
	nt = nspect % rh->run.Nthreads;

	/* --- If polarized transition is present and we solve for polarized
		   radiation we need to fill all four Stokes components -- ---- */

	if (stokesMode(rh) == FULL_STOKES && containsPolarized(rh, as)) {
		NrecStokes = 4;

		chi_Q = ab->chi + rh->atmos->Nspace;
		chi_U = ab->chi + 2 * rh->atmos->Nspace;
		chi_V = ab->chi + 3 * rh->atmos->Nspace;

		if (rh->options->input.magneto_optical) {
			for (k = 0; k < 3 * rh->atmos->Nspace; k++) ab->chip[k] = 0.0;

			chip_Q = ab->chip;
			chip_U = ab->chip + rh->atmos->Nspace;
			chip_V = ab->chip + 2 * rh->atmos->Nspace;
		}
	} else
		NrecStokes = 1;

	for (k = 0; k < NrecStokes * rh->atmos->Nspace; k++) {
		ab->chi[k] = 0.0;
		ab->eta[k] = 0.0;
	}

	/* --- Loop over set of active transitions at current wavelength -- */

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom           = rh->model->activeatoms[nact];
		AtomState *ast = atomState(rh, atom); /* looked up once (Q-66) */

		/* --- Zero the emissivities for each active atom,
			   and the proper thread --                    -------------- */

		if (as->Nactiveatomrt[nact] > 0) {
			for (k = 0; k < NrecStokes * rh->atmos->Nspace; k++)
				ast->rhth[nt].eta[k] = 0.0;
		}

		for (n = 0; n < as->Nactiveatomrt[nact]; n++) {
			switch (as->art[nact][n].type) {
			case ATOMIC_LINE:
				line = as->art[nact][n].ptype.line;
				i    = line->i;
				j    = line->j;
				n_i  = ast->n[i];
				n_j  = ast->n[j];

				/* --- Relative position in line profile --    -------------- */

				la = nspect - line->Nblue;

				/* --- Need all four (or seven) Stokes components -- -------- */

				solveStokes =
					(line->polarizable && stokesMode(rh) == FULL_STOKES);

				if (rh->atmos->moving || solveStokes) {
					lamu = 2 * (rh->model->rays.Nrays * la + mu) + to_obs;

					phi = lineState(rh, line)->phi[lamu];

					if (solveStokes) {
						phi_Q = lineState(rh, line)->phi_Q[lamu];
						phi_U = lineState(rh, line)->phi_U[lamu];
						phi_V = lineState(rh, line)->phi_V[lamu];

						if (rh->options->input.magneto_optical) {
							psi_Q = lineState(rh, line)->psi_Q[lamu];
							psi_U = lineState(rh, line)->psi_U[lamu];
							psi_V = lineState(rh, line)->psi_V[lamu];
						}
					}
				} else {
					phi = lineState(rh, line)->phi[la];
				}

				twohnu3_c2 = line->Aji / line->Bji;
				gijk       = line->Bji / line->Bij;
				Bijxhc_4PI = hc_4PI * line->Bij * line->isotope_frac;
				lineVij(rh->atmos->Nspace, gijk, Bijxhc_4PI, phi, ast->rhth[nt].gij[n],
						ast->rhth[nt].Vij[n]);

				/* --- PRD correction to emission profile --   -------------- */

				if (line->PRD) {
					switch (rh->options->input.PRD_angle_dep) {
					case PRD_ANGLE_AVER:
						for (k = 0; k < rh->atmos->Nspace; k++)
							ast->rhth[nt].gij[n][k] *= lineState(rh, line)->rho_prd[la][k];

						break;

					case PRD_ANGLE_DEP:

						/* --- F-33: while the PRD is angle-averaged, rho is that of row la for every direction -- */

						lamu = prdRhoRow(rh, la, mu, to_obs);
						for (k = 0; k < rh->atmos->Nspace; k++)
							ast->rhth[nt].gij[n][k] *= lineState(rh, line)->rho_prd[lamu][k];

						break;

					case PRD_ANGLE_APPROX:

						/* --- rho interpolated to the gas-frame wavelength,
							   with the weights of the table or, with
							   PRDH_LIMIT_MEM, the same weights computed here
							   (P-17) --                         -------------- */

						lamu = 2 * (rh->model->rays.Nrays * la + mu) + to_obs;
						for (k = 0; k < rh->atmos->Nspace; k++) {
							if (rh->options->input.prdh_limit_mem)
								prdhRhoWeights(line, line->lambda[la] * prdhShift(rh, mu, to_obs, k),
											   &id0, &id1, &frac);
							else {
								id0  = lineState(rh, line)->id0[lamu][k];
								id1  = lineState(rh, line)->id1[lamu][k];
								frac = lineState(rh, line)->frac[lamu][k];
							}
							rho_int = (1.0 - frac) * lineState(rh, line)->rho_prd[id0][k] +
									  frac * lineState(rh, line)->rho_prd[id1][k];
							ast->rhth[nt].gij[n][k] *= rho_int;
						}

						break;
					}
				}

				/* --- Store wavelength integration weights -- -------------- */

				if (initialize) {
					wlambda = getwlambda_line(line, la);
					for (k = 0; k < rh->atmos->Nspace; k++)
						ast->rhth[nt].wla[n][k] = wlambda * lineState(rh, line)->wphi[k] / hc_4PI;
				}

				break;

			case ATOMIC_CONTINUUM:
				continuum = as->art[nact][n].ptype.continuum;
				la        = nspect - continuum->Nblue;
				i         = continuum->i;
				j         = continuum->j;
				n_i       = ast->n[i];
				n_j       = ast->n[j];

				twohnu3_c2 = twohc / CUBE(continuum->lambda[la]);

				/* --- Do not update gij and Vij of bound-free transitions
					   if set has already been initialized --  -------------- */

				if (initialize) {
					wlambda = getwlambda_cont(continuum, la);
					for (k = 0; k < rh->atmos->Nspace; k++) {
						ast->rhth[nt].Vij[n][k] = continuum->alpha[la];
						ast->rhth[nt].gij[n][k] =
							ast->nstar[i][k] / ast->nstar[j][k] *
							exp(-hc_k / (continuum->lambda[la] * rh->atmos->T[k]));

						ast->rhth[nt].wla[n][k] =
							fourPI / HPLANCK * (wlambda / continuum->lambda[la]);
					}
				}

				break;

			default:
				RH_ASSERT(rh, FALSE, routineName, "Invalid transition type");
				twohnu3_c2 = 0.0;
			}
			/* --- Always calculate total opacity and emissivity of set - - */

			if (twohnu3_c2) {
				addOpacity(rh->atmos->Nspace, twohnu3_c2, ast->rhth[nt].Vij[n],
						   ast->rhth[nt].gij[n], n_i, n_j, ab->chi, ast->rhth[nt].eta);
				/* --- Emission coefficients for Stokes Q, U, V -- ---------- */

				if (as->art[nact][n].type == ATOMIC_LINE && solveStokes) {
					lamu = 2 * (rh->model->rays.Nrays * la + mu) + to_obs;

					eta_Q = ast->rhth[nt].eta + rh->atmos->Nspace;
					eta_U = ast->rhth[nt].eta + 2 * rh->atmos->Nspace;
					eta_V = ast->rhth[nt].eta + 3 * rh->atmos->Nspace;

					if (rh->options->input.magneto_optical)
						addStokesOpacity(rh->atmos->Nspace, Bijxhc_4PI, twohnu3_c2,
										 ast->rhth[nt].gij[n], n_i, n_j, phi_Q, phi_U, phi_V,
										 psi_Q, psi_U, psi_V, chi_Q, chi_U, chi_V, chip_Q,
										 chip_U, chip_V, eta_Q, eta_U, eta_V);
					else
						addStokesOpacity(rh->atmos->Nspace, Bijxhc_4PI, twohnu3_c2,
										 ast->rhth[nt].gij[n], n_i, n_j, phi_Q, phi_U, phi_V,
										 NULL, NULL, NULL, chi_Q, chi_U, chi_V, NULL, NULL,
										 NULL, eta_Q, eta_U, eta_V);
				}
			}
		}
	}

	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];

		if (as->Nactivemolrt[nact] > 0) {
			for (k = 0; k < rh->atmos->Nspace; k++)
				moleculeState(rh, molecule)->rhth[nt].eta[k] = 0.0;
		}

		for (n = 0; n < as->Nactivemolrt[nact]; n++) {
			switch (as->mrt[nact][n].type) {
			case VIBRATION_ROTATION:
				mrt = as->mrt[nact][n].ptype.vrline;
				vi  = mrt->vi;
				vj  = mrt->vj;
				n_i = moleculeState(rh, molecule)->nv[vi];
				n_j = moleculeState(rh, molecule)->nv[vj];

				la = nspect - mrt->Nblue;
				if (rh->atmos->moving) {
					lamu = 2 * (rh->model->rays.Nrays * la + mu) + to_obs;
					phi  = molLineState(rh, mrt)->phi[lamu];
				} else
					phi = molLineState(rh, mrt)->phi[la];

				if (initialize) {
					wlambda = getwlambda_mrt(mrt, la);
					for (k = 0; k < rh->atmos->Nspace; k++)
						moleculeState(rh, molecule)->rhth[nt].wla[n][k] = wlambda * molLineState(rh, mrt)->wphi[k] / hc_4PI;
				}

				twohnu3_c2 = mrt->Aji / mrt->Bji;
				Bijxhc_4PI = hc_4PI * mrt->Bij * mrt->gi * mrt->isotope_frac;

				for (k = 0; k < rh->atmos->Nspace; k++) {
					if (moleculeState(rh, molecule)->n[k]) {
						moleculeState(rh, molecule)->rhth[nt].Vij[n][k] =
							Bijxhc_4PI * phi[k] / moleculeState(rh, molecule)->pfv[vi][k] *
							exp(-mrt->Ei / (KBOLTZMANN * rh->atmos->T[k]));
						moleculeState(rh, molecule)->rhth[nt].gij[n][k] =
							moleculeState(rh, molecule)->nvstar[vi][k] / moleculeState(rh, molecule)->nvstar[vj][k] *
							exp(-hc_k / (mrt->lambda0 * rh->atmos->T[k]));
					}
				}
				break;

			default:
				RH_ASSERT(rh, FALSE, routineName, "Invalid transition type");
				twohnu3_c2 = 0.0;
			}
			/* --- Always calculate total opacity and emissivity of set - - */

			if (twohnu3_c2) {
				for (k = 0; k < rh->atmos->Nspace; k++) {
					ab->chi[k] += moleculeState(rh, molecule)->rhth[nt].Vij[n][k] *
								  (n_i[k] - moleculeState(rh, molecule)->rhth[nt].gij[n][k] * n_j[k]);

					moleculeState(rh, molecule)->rhth[nt].eta[k] +=
						twohnu3_c2 * moleculeState(rh, molecule)->rhth[nt].gij[n][k] *
						moleculeState(rh, molecule)->rhth[nt].Vij[n][k] * n_j[k];
				}
			}
		}
	}

	/* --- Add all the active contributions into the total
		   emissivities of this active set --            -------------- */

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];
		if (as->Nactiveatomrt[nact] > 0) {
			for (k = 0; k < NrecStokes * rh->atmos->Nspace; k++)
				ab->eta[k] += atomState(rh, atom)->rhth[nt].eta[k];
		}
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];
		if (as->Nactivemolrt[nact] > 0) {
			for (k = 0; k < rh->atmos->Nspace; k++)
				ab->eta[k] += moleculeState(rh, molecule)->rhth[nt].eta[k];
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- Opacity.c --------------- */

/* ------- begin -------------------------- alloc_as.c -------------- */

/* ------- begin -------------------------- freeOpacityPool.c ------- */

void freeOpacityPool(RHState *rh)
{
	register int nt;

	AsPool *pool;

	/* --- The pool is sized by the thread count and, per slot, by the
		   atmosphere: a solve makes it again (freshSolve, Q-67). Not
		   while threads run --                          -------------- */

	free(rh->solver->opacity.buf); /* pointers into the pool */
	rh->solver->opacity.buf  = NULL;
	rh->solver->opacity.Nbuf = 0;
	if (rh->solver->opacity.as_pool == NULL) return;
	for (nt = 0; nt < rh->solver->opacity.as_pool_size; nt++) {
		pool = &rh->solver->opacity.as_pool[nt];
		free(pool->chi_c);
		free(pool->eta_c);
		free(pool->sca_c);
		free(pool->chip_c);
		free(pool->chi);
		free(pool->eta);
		free(pool->chip);
	}
	free(rh->solver->opacity.as_pool);
	rh->solver->opacity.as_pool      = NULL;
	rh->solver->opacity.as_pool_size = 0;
}
/* ------- end ---------------------------- freeOpacityPool.c ------- */

/* --- Background/active opacity buffers are pooled per thread slot
	   (nt = nspect % Nthreads), not per wavelength: a slot's buffers
	   are only live between one alloc_as()/free_as() pair, and a
	   thread handles one wavelength at a time, so Nthreads sets are
	   enough. Pooling per wavelength would grow memory as
	   Nspect * Nspace.  --                            -------------- */

/* --- Q-103: a failed allocation returns RH_E_NOMEM. What the call made
	   for the slot and could not finish is freed and set to NULL, with
	   its counter, so that every pointer of the pool is NULL or whole
	   and the next call makes it again --              -------------- */

static rh_status allocVijSet(RHState *rh, rhthread *th, int Nrt, int Nspace)
{
	rh_status status;

	if (th->Nrt_alloc > 0) {
		freeMatrixClear(rh, (void ***) &th->Vij);
		freeMatrixClear(rh, (void ***) &th->gij);
		freeMatrixClear(rh, (void ***) &th->wla);
		th->Nrt_alloc = 0;
	}
	if ((status = allocMatrixDouble(rh, Nrt, Nspace, &th->Vij)) != RH_OK || (status = allocMatrixDouble(rh, Nrt, Nspace, &th->gij)) != RH_OK ||
		(status = allocMatrixDouble(rh, Nrt, Nspace, &th->wla)) != RH_OK) {
		freeMatrixClear(rh, (void ***) &th->Vij);
		freeMatrixClear(rh, (void ***) &th->gij);
		freeMatrixClear(rh, (void ***) &th->wla);
		return status;
	}
	th->Nrt_alloc = Nrt;
	return RH_OK;
}

rh_status alloc_as(RHState *rh, int nspect, bool_t crosscoupling)
{
	register int nact;

	int            i, NrecStokes, NrecStokes_as, nt, Nrt;
	Atom          *atom;
	Molecule      *molecule;
	ActiveSet     *as;
	ActiveBuffers *ab;
	AsPool        *pool;

	as = &rh->model->spectrum.as[nspect];
	nt = nspect % rh->run.Nthreads;

	pthread_mutex_lock(&rh->solver->opacity.as_pool_lock);
	if (rh->solver->opacity.as_pool != NULL && rh->solver->opacity.as_pool_generation != rh->atmos->generation)
		freeOpacityPool(rh); /* sized for another atmosphere (Q-67); the
								first call on a new atmosphere, so no slot
								is in use */
	if (rh->solver->opacity.as_pool == NULL) {
		rh->solver->opacity.as_pool            = (AsPool *) callocOrAbort(rh->run.Nthreads, sizeof(AsPool));
		rh->solver->opacity.as_pool_size       = rh->run.Nthreads;
		rh->solver->opacity.as_pool_generation = rh->atmos->generation;
	}
	if (rh->solver->opacity.buf == NULL) { /* freeOpacityPool frees it with the pool */
		rh_status status = RH_CALLOC(rh, rh->solver->opacity.buf, rh->model->spectrum.Nspect);

		if (status != RH_OK) {
			pthread_mutex_unlock(&rh->solver->opacity.as_pool_lock);
			return status;
		}
		rh->solver->opacity.Nbuf = rh->model->spectrum.Nspect;
	}
	/* --- buf is sized once and only re-made with the pool; a model
		   with another Nspect and no freeOpacityPool in between would
		   index past its end --                         -------------- */
	RH_ASSERT(rh, rh->solver->opacity.Nbuf == rh->model->spectrum.Nspect, "alloc_as", "opacity buffers made for %d wavelengths, model has %d", rh->solver->opacity.Nbuf, rh->model->spectrum.Nspect);
	pthread_mutex_unlock(&rh->solver->opacity.as_pool_lock);
	pool = &rh->solver->opacity.as_pool[nt];
	ab   = &rh->solver->opacity.buf[nspect];

	/* --- Space for background opacities and emissivity. The pooled
		   buffers only grow, when a wavelength needs more Stokes
		   records than any earlier one in this slot.
		   --                                             -------------- */

	if (rh->solver->background.backgrflags[nspect].ispolarized &&
		stokesMode(rh) == FULL_STOKES) {
		NrecStokes = 4;

		if (rh->options->input.magneto_optical) {
			if (pool->chip_c == NULL)
				RH_TRY(RH_MALLOC(rh, pool->chip_c, 3 * rh->atmos->Nspace));
			ab->chip_c = pool->chip_c;
		}
	} else
		NrecStokes = 1;

	if (NrecStokes > pool->Nrec_c) {
		free(pool->chi_c);
		free(pool->eta_c);
		pool->chi_c  = NULL;
		pool->eta_c  = NULL;
		pool->Nrec_c = 0; /* the buffers are gone: a failure below must not leave a count that vouches for them */
		RH_TRY(RH_MALLOC(rh, pool->chi_c, NrecStokes * rh->atmos->Nspace));
		RH_TRY(RH_MALLOC(rh, pool->eta_c, NrecStokes * rh->atmos->Nspace));
		pool->Nrec_c = NrecStokes;
	}
	if (pool->sca_c == NULL)
		RH_TRY(RH_MALLOC(rh, pool->sca_c, rh->atmos->Nspace));

	ab->chi_c = pool->chi_c;
	ab->eta_c = pool->eta_c;
	ab->sca_c = pool->sca_c;

	/* --- Now for the active part --                    -------------- */

	if (stokesMode(rh) == FULL_STOKES && containsPolarized(rh, as)) {
		NrecStokes_as = 4;

		if (rh->options->input.magneto_optical) {
			if (pool->chip == NULL)
				RH_TRY(RH_MALLOC(rh, pool->chip, 3 * rh->atmos->Nspace));
			ab->chip = pool->chip;
		}
	} else
		NrecStokes_as = 1;

	if (NrecStokes_as > pool->Nrec_as) {
		free(pool->chi);
		free(pool->eta);
		pool->chi     = NULL;
		pool->eta     = NULL;
		pool->Nrec_as = 0; /* as for Nrec_c */
		RH_TRY(RH_MALLOC(rh, pool->chi, NrecStokes_as * rh->atmos->Nspace));
		RH_TRY(RH_MALLOC(rh, pool->eta, NrecStokes_as * rh->atmos->Nspace));
		pool->Nrec_as = NrecStokes_as;
	}
	ab->chi = pool->chi;
	ab->eta = pool->eta;

	/* --- Allocate memory for the emissivity in each active
		   atom seperately. The contributions are needed individually
		   in the approximate operator --                -------------- */

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];

		if (as->Nactiveatomrt[nact] > 0) {
			/* --- The record count can change between calls: FIELD_FREE
				   iterations use 1 record, the final FULL_STOKES solution
				   needs 4 at wavelengths with polarized lines. Size for the
				   maximum whenever a magnetic field is present.
				   --                                         -------------- */

			if (atomState(rh, atom)->rhth[nt].eta == NULL)
				RH_TRY(RH_MALLOC(rh, atomState(rh, atom)->rhth[nt].eta, (rh->atmos->Stokes ? 4 : 1) * rh->atmos->Nspace));

			/* --- Per-thread rate-matrix accumulator. addtoGamma() writes
				   only here (no locking needed, each thread owns its own
				   slot); the per-thread contributions get merged into
				   atom->Gamma once per iteration, after the wavelength
				   sweep completes (see iterate.c). Replaces a shared
				   atom->Gamma protected by a mutex that was the dominant
				   cost of threaded runs: profiling showed threads spending
				   far more time waiting for that lock than doing the work
				   it protected. With a single thread there is no copy: the
				   shared Gamma is accumulated into directly. --  -------- */

			if (rh->run.Nthreads > 1 && atomState(rh, atom)->rhth[nt].Gamma == NULL)
				RH_TRY(allocMatrixDouble(rh, SQ(atom->Nlevel), rh->atmos->Nspace, &atomState(rh, atom)->rhth[nt].Gamma));

			/* --- Vij/gij/wla are sized by the number of this atom's
				   transitions active AT THIS WAVELENGTH, which varies from
				   wavelength to wavelength, unlike everything else here.
				   Keep a per-thread high-water mark (Nrt_alloc) and only
				   grow the buffers when a wavelength needs more room than
				   any seen before by this thread; never shrink/free them
				   in between --                               -------------- */

			Nrt = as->Nactiveatomrt[nact];
			if (Nrt > atomState(rh, atom)->rhth[nt].Nrt_alloc) RH_TRY(allocVijSet(rh, &atomState(rh, atom)->rhth[nt], Nrt, rh->atmos->Nspace));

			/* --- Allocate pointer space for cross-coupling coefficients,
				   once per thread, sized for every level of the atom so it
				   never needs to grow or be freed again --     -------------- */

			if (crosscoupling && atomState(rh, atom)->rhth[nt].Uji_down == NULL) {
				rh_status status = RH_CALLOC(rh, atomState(rh, atom)->rhth[nt].Uji_down, atom->Nlevel);

				if (status != RH_OK) return status;

				for (i = 0; i < atom->Nlevel; i++) {
					status = RH_MALLOC(rh, atomState(rh, atom)->rhth[nt].Uji_down[i], rh->atmos->Nspace);

					if (status != RH_OK) {

						/* --- Not left half-made: the non-NULL test above
							   would skip it on a retry --  ------------ */

						while (i-- > 0) free(atomState(rh, atom)->rhth[nt].Uji_down[i]);
						free(atomState(rh, atom)->rhth[nt].Uji_down);
						atomState(rh, atom)->rhth[nt].Uji_down = NULL;
						return status;
					}
				}
			}
		}
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];

		if (as->Nactivemolrt[nact] > 0) {
			if (moleculeState(rh, molecule)->rhth[nt].eta == NULL)
				RH_TRY(RH_MALLOC(rh, moleculeState(rh, molecule)->rhth[nt].eta, rh->atmos->Nspace));

			if (rh->run.Nthreads > 1 && moleculeState(rh, molecule)->rhth[nt].Gamma == NULL)
				RH_TRY(allocMatrixDouble(rh, SQ(molecule->Nv), rh->atmos->Nspace, &moleculeState(rh, molecule)->rhth[nt].Gamma));

			Nrt = as->Nactivemolrt[nact];
			if (Nrt > moleculeState(rh, molecule)->rhth[nt].Nrt_alloc) RH_TRY(allocVijSet(rh, &moleculeState(rh, molecule)->rhth[nt], Nrt, rh->atmos->Nspace));
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- alloc_as.c -------------- */

/* ------- begin -------------------------- free_as.c --------------- */

void free_as(RHState *rh, int nspect, bool_t crosscoupling)
{
	ActiveBuffers *ab;

	(void) crosscoupling;
	if (rh->solver->opacity.buf == NULL) return; /* no alloc_as yet */
	ab = &rh->solver->opacity.buf[nspect];

	/* --- The buffers belong to the per-thread pools in alloc_as() and
		   are reused for the rest of the run; only detach them here so
		   nothing can touch them between calls.  --      -------------- */

	ab->chi_c = ab->eta_c = ab->sca_c = ab->chip_c = NULL;
	ab->chi = ab->eta = ab->chip = NULL;
}
/* ------- end ---------------------------- free_as.c --------------- */

/* ------- begin -------------------------- containsPolarized.c ----- */

bool_t containsPolarized(RHState *rh, ActiveSet *as)
{
	register int n, nact;

	if (!rh->atmos->Stokes || stokesMode(rh) == FIELD_FREE) return FALSE;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		for (n = 0; n < as->Nactiveatomrt[nact]; n++) {
			if (as->art[nact][n].type == ATOMIC_LINE &&
				as->art[nact][n].ptype.line->polarizable) {
				return TRUE;
			}
		}
	}
	return FALSE;
}
/* ------- end ---------------------------- containsPolarized.c ----- */

/* ------- begin -------------------------- containsBoundBound.c ---- */

bool_t containsBoundBound(RHState *rh, ActiveSet *as)
{
	register int n, nact;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		for (n = 0; n < as->Nactiveatomrt[nact]; n++) {
			if (as->art[nact][n].type == ATOMIC_LINE) {
				return TRUE;
			}
		}
	}
	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		for (n = 0; n < as->Nactivemolrt[nact]; n++) {
			if (as->mrt[nact][n].type == VIBRATION_ROTATION) {
				return TRUE;
			}
		}
	}
	return FALSE;
}
/* ------- end ---------------------------- containsBoundBound.c ---- */

/* ------- begin -------------------------- containsActive.c -------- */

bool_t containsActive(RHState *rh, ActiveSet *as)
{
	register int nact;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		if (as->Nactiveatomrt[nact] > 0)
			return TRUE;
	}

	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		if (as->Nactivemolrt[nact] > 0)
			return TRUE;
	}

	return FALSE;
}
/* ------- end ---------------------------- containsActive.c -------- */

/* ------- begin -------------------------- containsPRDline.c ------- */

bool_t containsPRDline(RHState *rh, ActiveSet *as)
{
	register int n, nact;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		for (n = 0; n < as->Nactiveatomrt[nact]; n++) {
			if (as->art[nact][n].type == ATOMIC_LINE &&
				as->art[nact][n].ptype.line->PRD) {
				return TRUE;
			}
		}
	}
	return FALSE;
}
/* ------- end ---------------------------- containsPRDline.c ------- */

/* ------- begin -------------------------- mrt_locate.c ------------ */

void mrt_locate(int N, MolecularLine *lines, double lambda, int *low)
{
	int high, index, increment;

	if ((*low <= 0) || (*low > N - 1)) {

		/* --- Input guess not useful here, go to bisection --  --------- */

		*low = 0;
		high = N;
	} else {

		/* --- Else hunt up or down to bracket value --    -------------- */

		increment = 1;
		if (lambda >= lines[*low].lambda0) {
			high = *low + increment;
			if (*low == N - 1) return;

			/* --- Hunt up --                                -------------- */

			while (lambda >= lines[high].lambda0) {
				*low = high;
				increment += increment;
				high = *low + increment;
				if (high >= N) {
					high = N;
					break;
				}
			}
		} else {
			high = *low;
			if (*low == 0) return;

			/* --- Hunt down --                              -------------- */

			while (lambda <= lines[*low].lambda0) {
				high = *low;
				increment += increment;
				*low = high - increment;
				if (*low <= 0) {
					*low = 0;
					break;
				}
			}
		}
	}
	/* --- Bisection algorithm --                        -------------- */

	while (high - *low > 1) {
		index = (high + *low) >> 1;
		if (lambda >= lines[index].lambda0)
			*low = index;
		else
			high = index;
	}
}
/* ------- end ---------------------------- mrt_locate.c ------------ */

/* ------- begin -------------------------- molecularZeeman.c ----- */

rh_status molecularZeeman(RHState *rh)
{
	register int n, kr, la;

	double         lamin, lamax, w, ratio;
	Molecule      *molecule;
	MolecularLine *mrt;

	/* --- One-time setup for MolecularOpacity, so that it only reads
		   the Zeeman multiplets, and can be called from several
		   threads. The multiplets are set up for the polarizable lines
		   of passive molecules that can fall within the wing of any
		   wavelength of the spectrum. The criterion is a superset of
		   the one in MolecularOpacity (it uses the range of the
		   spectrum, not the individual wavelengths). Made with the
		   model, once (Q-85 a3: after SortLambda, by
		   buildBackgroundLines; the model's grid flag says what the
		   atmosphere's field did before) -- ----------------------- */

	if (!rh->model->grid_polarized || rh->model->spectrum.Nspect < 1) return RH_OK;

	lamin = lamax = rh->model->spectrum.lambda[0];
	for (la = 1; la < rh->model->spectrum.Nspect; la++) {
		lamin = MIN(lamin, rh->model->spectrum.lambda[la]);
		lamax = MAX(lamax, rh->model->spectrum.lambda[la]);
	}
	for (n = 0; n < rh->model->Nmolecule; n++) {
		molecule = &rh->model->molecules[n];
		if (molecule->Nrt > 0 && !molecule->active) {
			for (kr = 0; kr < molecule->Nrt; kr++) {
				mrt = &molecule->mrt[kr];
				if (mrt->polarizable && mrt->zm == NULL) {
					w     = mrt->qwing * (rh->model->vmicro_char / CLIGHT);
					ratio = (w < 1.0) ? 1.0 / (1.0 - w) : 1.0E+300;
					if (mrt->lambda0 / (1.0 + w) <= lamax &&
						mrt->lambda0 * ratio >= lamin)
						RH_TRY(MolZeeman(rh, mrt));
				}
			}
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- molecularZeeman.c ----- */

/* ------- begin -------------------------- MolecularOpacity.c ------ */

/* --- The window tests of MolecularOpacity, shared with MolecularFlags
	   (Q-98): the one of the molecule (first and last line) and the one
	   of a line. --                                    -------------- */

static bool_t molInWindow(const RHState *rh, const Molecule *molecule, double lambda)
{
	double dlamb_char0 = lambda * molecule->mrt[0].qwing * (rh->model->vmicro_char / CLIGHT);
	double dlamb_charN = lambda * molecule->mrt[molecule->Nrt - 1].qwing *
						 (rh->model->vmicro_char / CLIGHT);

	return lambda >= molecule->mrt[0].lambda0 - dlamb_char0 &&
		   lambda <= molecule->mrt[molecule->Nrt - 1].lambda0 + dlamb_charN;
}

static bool_t molLineInWindow(const RHState *rh, const MolecularLine *mrt, double lambda)
{
	double dlamb_char0 = lambda * mrt->qwing * (rh->model->vmicro_char / CLIGHT);

	return fabs(mrt->lambda0 - lambda) <= dlamb_char0;
}

/* --- Flag-only version of MolecularOpacity. A polarizable line without
	   a Zeeman multiplet is the failure MolecularOpacity reports; here
	   it is reported the same way. --                  -------------- */

rh_status MolecularFlags(RHState *rh, double lambda, flags *result)
{
	const char routineName[] = "MolecularFlags";
	int        n, kr;
	flags      backgrflags;

	backgrflags.hasline     = FALSE;
	backgrflags.ispolarized = FALSE;

	for (n = 0; n < rh->model->Nmolecule; n++) {
		const Molecule *molecule = &rh->model->molecules[n];

		if (molecule->Nrt > 0 && !molecule->active && molInWindow(rh, molecule, lambda)) {
			for (kr = 0; kr < molecule->Nrt; kr++) {
				const MolecularLine *mrt = &molecule->mrt[kr];

				if (molLineInWindow(rh, mrt, lambda)) {
					backgrflags.hasline = TRUE;
					if (mrt->polarizable) {
						backgrflags.ispolarized = TRUE;
						if (mrt->zm == NULL) {
							return Fail(rh, RH_E_STATE, routineName, "Zeeman multiplet not set up "
																	 "(call buildBackgroundLines first)");
						}
					}
				}
			}
		}
	}
	*result = backgrflags;
	return RH_OK;
}

rh_status MolecularOpacity(RHState *rh, double lambda, int nspect, int mu, bool_t to_obs,
						   double *chi, double *eta, double *chip, flags *result)
{
	const char routineName[] = "MolecularOpacity";

	register int n, k, kr;

	/* --- Opacity due to molecular lines in the background. LTE
		   populations are assumed. If magnetic fields are present
		   the Stokes emission coefficients eta_{Q,U,V} are also
		   calculated. The flags go to result. Called from the
		   background workers: a failure is recorded and returned -- */

	int    NrecStokes;
	double kT, hc_la, hc, fourPI, hc_4PI,
		Bijhc_4PI, ni_gi, nj_gj, twohnu3_c2, phi, phi_Q, phi_U, phi_V,
		psi_Q, psi_U, psi_V, chi_l, *chi_Q = NULL, *chi_U = NULL, *chi_V = NULL,
									eta_l, *eta_Q = NULL, *eta_U = NULL, *eta_V = NULL,
									*chip_Q = NULL, *chip_U = NULL, *chip_V = NULL;
	Molecule      *molecule;
	MolecularLine *mrt;
	flags          backgrflags;

	(void) nspect;

	backgrflags.hasline     = FALSE;
	backgrflags.ispolarized = FALSE;

	hc     = HPLANCK * CLIGHT;
	fourPI = 4.0 * PI;
	hc_4PI = hc / fourPI;

	/* --- Initialize the contributions for this wavelength/angle -- -- */

	if (rh->atmos->Stokes) {
		NrecStokes = 4;

		/* --- Use pointers to sub-arrays for Q, U, and V -- ------------ */

		chi_Q = chi + rh->atmos->Nspace;
		chi_U = chi + 2 * rh->atmos->Nspace;
		chi_V = chi + 3 * rh->atmos->Nspace;

		eta_Q = eta + rh->atmos->Nspace;
		eta_U = eta + 2 * rh->atmos->Nspace;
		eta_V = eta + 3 * rh->atmos->Nspace;

		if (rh->options->input.magneto_optical) {
			chip_Q = chip;
			chip_U = chip + rh->atmos->Nspace;
			chip_V = chip + 2 * rh->atmos->Nspace;

			for (k = 0; k < 3 * rh->atmos->Nspace; k++) chip[k] = 0.0;
		}
	} else
		NrecStokes = 1;

	for (k = 0; k < NrecStokes * rh->atmos->Nspace; k++) {
		chi[k] = 0.0;
		eta[k] = 0.0;
	}

	/* --- Loop through the list of molecules and their lines -- ------ */

	for (n = 0; n < rh->model->Nmolecule; n++) {
		molecule = &rh->model->molecules[n];

		if ((molecule->Nrt > 0 && !molecule->active)) {
			if (molInWindow(rh, molecule, lambda)) {

				for (kr = 0; kr < molecule->Nrt; kr++) {
					mrt = &molecule->mrt[kr];

					if (molLineInWindow(rh, mrt, lambda)) {
						hc_la      = (HPLANCK * CLIGHT) / (mrt->lambda0 * NM_TO_M);
						Bijhc_4PI  = hc_4PI * mrt->Bij * mrt->isotope_frac * mrt->gi;
						twohnu3_c2 = mrt->Aji / mrt->Bji;

						backgrflags.hasline = TRUE;
						if (mrt->polarizable) {
							backgrflags.ispolarized = TRUE;
							if (mrt->zm == NULL) {
								return Fail(rh, RH_E_STATE, routineName, "Zeeman multiplet not set up "
																		 "(call buildBackgroundLines first)");
							}
						}

						for (k = 0; k < rh->atmos->Nspace; k++) {
							if (moleculeState(rh, molecule)->n[k] > 0.0) {
								phi = MolProfile(rh, mrt, k, mu, to_obs, lambda,
												 &phi_Q, &phi_U, &phi_V,
												 &psi_Q, &psi_U, &psi_V);

								kT    = 1.0 / (KBOLTZMANN * rh->atmos->T[k]);
								ni_gi = moleculeState(rh, molecule)->n[k] * exp(-mrt->Ei * kT) /
										moleculeState(rh, molecule)->pf[k];
								nj_gj = ni_gi * exp(-hc_la * kT);

								chi_l = Bijhc_4PI * (ni_gi - nj_gj);
								eta_l = Bijhc_4PI * twohnu3_c2 * nj_gj;

								chi[k] += chi_l * phi;
								eta[k] += eta_l * phi;

								if (mrt->zm != NULL) {
									chi_Q[k] += chi_l * phi_Q;
									chi_U[k] += chi_l * phi_U;
									chi_V[k] += chi_l * phi_V;

									eta_Q[k] += eta_l * phi_Q;
									eta_U[k] += eta_l * phi_U;
									eta_V[k] += eta_l * phi_V;

									if (rh->options->input.magneto_optical) {
										chip_Q[k] += chi_l * psi_Q;
										chip_U[k] += chi_l * psi_U;
										chip_V[k] += chi_l * psi_V;
									}
								}
							}
						}
					}
				}
			}
		}
	}
	*result = backgrflags;
	return RH_OK;
}
/* ------- end ---------------------------- MolecularOpacity.c ------ */

/* ------- begin -------------------------- MolProfile.c ------------ */

double MolProfile(RHState *rh, MolecularLine *mrt, int k, int mu, bool_t to_obs,
				  double  lambda,
				  double *phi_Q, double *phi_U, double *phi_V,
				  double *psi_Q, double *psi_U, double *psi_V)
{
	register int nz;

	double v, phi_sm, phi_sp, phi_pi, psi_sm, psi_sp, psi_pi, adamp,
		vB, H, F, sv, phi_sigma, phi_delta, sign, sin2_gamma, phi,
		psi_sigma, psi_delta;
	Molecule *molecule = mrt->molecule;

	/* --- Returns the normalized profile for a molecular line,
		   and calculates the Stokes profile components if necessary -- */

	adamp = mrt->Aji * (mrt->lambda0 * NM_TO_M) / (4.0 * PI * moleculeState(rh, molecule)->vbroad[k]);
	v     = (lambda / mrt->lambda0 - 1.0) * CLIGHT / moleculeState(rh, molecule)->vbroad[k];
	if (rh->atmos->moving) {
		if (to_obs)
			v += rh->ops->vproject(rh, k, mu) / moleculeState(rh, molecule)->vbroad[k];
		else
			v -= rh->ops->vproject(rh, k, mu) / moleculeState(rh, molecule)->vbroad[k];
	}
	sv = 1.0 / (SQRTPI * moleculeState(rh, molecule)->vbroad[k]);

	if (mrt->polarizable) {
		sin2_gamma = 1.0 - SQ(rh->solver->cos_gamma[mu][k]);
		vB         = (LARMOR * mrt->lambda0) * rh->atmos->B[k] / moleculeState(rh, molecule)->vbroad[k];
		sign       = (to_obs) ? 1.0 : -1.0;

		phi_sm = phi_pi = phi_sp = 0.0;
		psi_sm = psi_pi = psi_sp = 0.0;

		for (nz = 0; nz < mrt->zm->Ncomponent; nz++) {
			H = Voigt(adamp, v - mrt->zm->shift[nz] * vB, &F);

			switch (mrt->zm->q[nz]) {
			case -1:
				phi_sm += mrt->zm->strength[nz] * H;
				psi_sm += mrt->zm->strength[nz] * F;
				break;
			case 0:
				phi_pi += mrt->zm->strength[nz] * H;
				psi_pi += mrt->zm->strength[nz] * F;
				break;
			case 1:
				phi_sp += mrt->zm->strength[nz] * H;
				psi_sp += mrt->zm->strength[nz] * F;
			}
		}
		phi_sigma = phi_sp + phi_sm;
		phi_delta = 0.5 * phi_pi - 0.25 * phi_sigma;

		phi = (phi_delta * sin2_gamma + 0.5 * phi_sigma) * sv;

		*phi_Q = sign * phi_delta * sin2_gamma * rh->solver->cos_2chi[mu][k] * sv;
		*phi_U = phi_delta * sin2_gamma * rh->solver->sin_2chi[mu][k] * sv;
		*phi_V = sign * 0.5 * (phi_sp - phi_sm) * rh->solver->cos_gamma[mu][k] * sv;

		if (rh->options->input.magneto_optical) {
			psi_sigma = psi_sp + psi_sm;
			psi_delta = 0.5 * psi_pi - 0.25 * psi_sigma;

			*psi_Q = sign * psi_delta * sin2_gamma * rh->solver->cos_2chi[mu][k] * sv;
			*psi_U = psi_delta * sin2_gamma * rh->solver->sin_2chi[mu][k] * sv;
			*psi_V = sign * 0.5 * (psi_sp - psi_sm) * rh->solver->cos_gamma[mu][k] * sv;
		}
	} else
		phi = Voigt(adamp, v, NULL) * sv;

	return phi;
}
/* ------- end ---------------------------- MolProfile.c ------------ */
