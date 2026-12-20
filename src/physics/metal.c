/* ------- file: -------------------------- metal.c -----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Jul  7 16:01:45 2009 --

	   --------------------------                      ----------RH-- */

/* --- Bound-free and bound-bound opacity and emissivity due to elements
	   in the array metals (struct Atom *). Also opacity due to hydrogen
	   bound-bound transitions is calculated in passive_bb.

	   Active atoms are skipped: their transitions are in the active
	   set, and their opacity is not counted twice.

	   Global variables:
		  atmos -- Atmos structure for atmospheric data.
		   atom -- Atom structure with the active atom.

	   Input:
		 lambda -- Wavelength [nm] for which opacity and emissivity
				   are to be calculated.
		 Nmetal -- Number of entries in metals array.
		 metals -- Pointer to array of Atom structures containing atomic
				   data for metals.

	   Additional input for passive_bb:
		 nspect -- Index of spectrum (needed to set atmos.backgrflags[]).
			 mu -- Index of ray.
		 to_obs -- Boolean set to TRUE is ray is followed in direction
				   towards observer.

	   Output:
		 chi[Nspace] -- Array for opacities [m^2].
		 eta[Nspace] -- Array for emissivities [J s^-1 Hz^-1 sr^-1].

	   --                                              -------------- */

#include <stdlib.h>
#include <math.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "constant.h"
#include "background.h"
#include "inputs.h"
#include "geometryops.h"
#include "state.h"

#define N_MAX_METAL_OVERLAP 10

/* --- Function prototypes --                          -------------- */

/* --- Cache of line damping parameters kept by passive_bb across
	   wavelengths. Created by the caller with passiveBBCacheCreate and
	   freed with passiveBBCacheFree, so that every thread can have its
	   own. --                                         -------------- */

struct PassiveBBCache {
	int              Nlist;
	struct Linelist *linelist[N_MAX_METAL_OVERLAP];
};

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- metalPrepare.c ---------- */

rh_status metalPrepare(RHState *rh)
{
	register int m, kr;

	Atom            *metal;
	AtomicContinuum *continuum;

	/* --- Set up the interpolation tables of the tabulated bound-free
		   cross-sections of the passive atoms once (monotone cubic
		   Hermite in log lambda and log alpha, pchip.c, N-32), so that
		   Metal_bf only reads them and can be called from several
		   threads. The tables live in, and are freed with, the
		   continuum. --                               -------------- */

	for (m = 1; m < rh->model->Natom; m++) {
		metal = rh->model->atoms + m;
		if (!metal->active) {
			for (kr = 0; kr < metal->Ncont; kr++) {
				continuum = metal->continuum + kr;
				if (!continuum->hydrogenic && continuum->bftable.x == NULL)
					RH_TRY(pchipTableInit(rh, &continuum->bftable, continuum->Nlambda,
										  continuum->lambda, continuum->alpha, PCHIP_LOGLOG));
			}
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- metalPrepare.c ---------- */

/* ------- begin -------------------------- Metal_bf.c -------------- */

rh_status Metal_bf(RHState *rh, double lambda, int Nmetal, struct Atom *metals,
				   double *chi, double *eta, bool_t *added)
{
	const char   routineName[] = "Metal_bf";
	register int m, k, kr;

	int    i, j, Z;
	double lambdaEdge, alpha_la, twohnu3_c2, twohc, gijk, hc_k, hc_kla,
		**n, *expla = NULL, n_eff, gbf_0;
	Atom            *metal;
	AtomicContinuum *continuum;

	*added = FALSE;
	twohc  = (2.0 * HPLANCK * CLIGHT) / CUBE(NM_TO_M);
	hc_k   = (HPLANCK * CLIGHT) / (KBOLTZMANN * NM_TO_M);
	for (k = 0; k < rh->atmos->Nspace; k++) {
		chi[k] = 0.0;
		eta[k] = 0.0;
	}

	/* --- Go through the bound-free transitions of the metals and add
		   the opacity and emissivity for each transition for which the
		   current wavelength falls below treshold and above the
		   minimum wavelength --                         -------------- */

	for (m = 0, metal = metals; m < Nmetal; m++, metal++) {
		AtomState *ast = atomState(rh, metal); /* looked up once (Q-66) */
		if (!metal->active) {

			/* --- Use LTE or NonLTE population numbers ? -- -------------- */

			n = (ast->n != ast->nstar) ? ast->n : ast->nstar;

			for (kr = 0; kr < metal->Ncont; kr++) {
				continuum  = metal->continuum + kr;
				i          = continuum->i;
				j          = continuum->j;
				lambdaEdge = continuum->lambda0;

				if (lambda <= lambdaEdge && lambda >= continuum->lambda[0]) {
					hc_kla     = hc_k / lambda;
					twohnu3_c2 = twohc / CUBE(lambda);

					/* --- Evaluate the exponential only once at wavelength lambda,
					   not for each transition seperately -- ------------ */

					if (expla == NULL) {
						RH_TRY(RH_MALLOC(rh, expla, rh->atmos->Nspace));
						for (k = 0; k < rh->atmos->Nspace; k++)
							expla[k] = exp(-hc_kla / rh->atmos->T[k]);
					}

					if (continuum->hydrogenic) {
						Z     = metal->stage[continuum->j];
						n_eff = Z * sqrt(E_RYDBERG / (metal->E[continuum->j] -
													  metal->E[continuum->i]));
						gbf_0 = Gaunt_bf(continuum->lambda0, n_eff, Z);

						alpha_la = continuum->alpha0 * CUBE(lambda / continuum->lambda0) *
								   Gaunt_bf(lambda, n_eff, Z) / gbf_0;
					} else {
						RH_ASSERT(rh, continuum->bftable.x != NULL, routineName,
								  "Cross-section table not set up (the model build makes it, buildBackgroundLines)");
						pchipTableEval(&continuum->bftable, 1, &lambda, &alpha_la);
					}

					for (k = 0; k < rh->atmos->Nspace; k++) {
						gijk = ast->nstar[i][k] / ast->nstar[j][k] * expla[k];
						chi[k] += alpha_la * (1.0 - expla[k]) * n[i][k];
						eta[k] += twohnu3_c2 * gijk * alpha_la * n[j][k];
					}
				}
			}
		}
	}
	if (expla != NULL) {
		free(expla);
		*added = TRUE;
	}
	return RH_OK;
}
/* ------- end ---------------------------- Metal_bf.c -------------- */

/* ------- begin -------------------------- passive_bb.c ------------ */

PassiveBBCache *passiveBBCacheCreate(void)
{
	return (PassiveBBCache *) callocOrAbort(1, sizeof(PassiveBBCache));
}

void passiveBBCacheFree(PassiveBBCache *cache)
{
	register int l;

	if (cache == NULL) return;
	for (l = 0; l < N_MAX_METAL_OVERLAP; l++) {
		if (cache->linelist[l]) {
			if (cache->linelist[l]->adamp) free(cache->linelist[l]->adamp);
			free(cache->linelist[l]);
		}
	}
	free(cache);
}

/* --- The window test of passive_bb, shared with passive_bb_flags -- */

static bool_t passiveLineInWindow(const RHState *rh, const AtomicLine *line, double lambda)
{
	double dlambda = line->lambda0 * line->qwing * (rh->model->vmicro_char / CLIGHT);

	return fabs(lambda - line->lambda0) <= dlambda;
}

/* --- Flag-only version of passive_bb: touches no shared state and
	   does not look at the line cache. passive_bb never sets
	   ispolarized. --                                 -------------- */

flags passive_bb_flags(RHState *rh, double lambda)
{
	flags backgrflags;
	int   m, kr;

	backgrflags.hasline     = FALSE;
	backgrflags.ispolarized = FALSE;

	for (m = 0; m < rh->model->Natom; m++) {
		const Atom *atom = rh->model->atoms + m;

		if (atom->active) continue;
		for (kr = 0; kr < atom->Nline; kr++) {
			if (passiveLineInWindow(rh, atom->line + kr, lambda)) {
				backgrflags.hasline = TRUE;
				return backgrflags;
			}
		}
	}
	return backgrflags;
}

rh_status passive_bb(RHState *rh, PassiveBBCache *cache, double lambda, int nspect, int mu,
					 bool_t to_obs, double *chi, double *eta, double *chip, flags *result)
{
	const char   routineName[] = "passive_bb";
	register int k, kr, l, m, nc;

	int              *Nlist    = &cache->Nlist;
	struct Linelist **linelist = cache->linelist;

	bool_t add_to_list;
	int    i, j, entry;
	double phi, v, twohnu3_c2, hc, fourPI, hc_4PI,
		gij, Vij, **n;
	Atom       *atom;
	AtomicLine *line;
	flags       backgrflags;

	/* --- Calculate contribution of bound-bound transitions in the
		   background atoms (including hydrogen) to the opacity and
		   emissivity.

	 Note: A list of lines is maintained to prevent recalculation of
		   the damping parameter of the lines for successive wavelengths
		   and angles.
		   --                                            -------------- */

	backgrflags.hasline     = FALSE;
	backgrflags.ispolarized = FALSE;

	hc     = HPLANCK * CLIGHT;
	fourPI = 4.0 * PI;
	hc_4PI = hc / fourPI;

	for (k = 0; k < rh->atmos->Nspace; k++) {
		chi[k] = 0.0;
		eta[k] = 0.0;
	}
	if (rh->atmos->Stokes) {
		for (k = rh->atmos->Nspace; k < 4 * rh->atmos->Nspace; k++) {
			chi[k] = 0.0;
			eta[k] = 0.0;
		}
		if (rh->options->input.magneto_optical)
			for (k = 0; k < 3 * rh->atmos->Nspace; k++) chip[k] = 0.0;
	}
	/* --- Reset the used tags in the linelist --        -------------- */

	for (l = 0; l < *Nlist; l++) linelist[l]->used = FALSE;

	/* --- Go through the bound-bound transitions, First hydrogen, then
		   the metals, and add the opacity and emissivity for each
		   transition for which the current wavelength falls within the
		   limits of the line. --                        -------------- */

	for (m = 0; m < rh->model->Natom; m++) {
		atom           = rh->model->atoms + m;
		AtomState *ast = atomState(rh, atom); /* looked up once (Q-66) */
		if (!atom->active) {

			/* --- Use LTE or NonLTE population numbers ? -- -------------- */

			n = (ast->n != ast->nstar) ? ast->n : ast->nstar;

			for (kr = 0; kr < atom->Nline; kr++) {
				line = atom->line + kr;
				i    = line->i;
				j    = line->j;

				if (passiveLineInWindow(rh, line, lambda)) {
					backgrflags.hasline                                = TRUE;
					rh->solver->background.backgrflags[nspect].hasline = TRUE;

					/* --- Add line to list if not yet present -- ----------- */

					add_to_list = TRUE;
					for (l = 0; l < *Nlist; l++) {
						if (line == linelist[l]->line) {
							add_to_list = FALSE;
							entry       = l;
							break;
						}
					}
					if (add_to_list) {
						if (*Nlist == N_MAX_METAL_OVERLAP) {
							return Fail(rh, RH_E_DATA, routineName, "Too many overlapping transitions");
						}
						/* --- Create a new entry in the list -- -------------- */

						linelist[*Nlist] =
							(struct Linelist *) mallocOrAbort(sizeof(struct Linelist));
						entry                 = (*Nlist)++;
						linelist[entry]->line = line;

						/* --- Calculate and store the line's damping parameter.

							   Note: Damping stores the elastic collision rate in
							   the line record's Qelast if line->PRD and Qelast != NULL. That
							   array is only allocated in Profile, for lines of
							   active atoms, and this loop only visits passive
							   atoms, so passive_bb never writes shared state
							   here and can run concurrently. --   ----------- */

						if (line->Voigt) {
							rh_status status = RH_MALLOC(rh, linelist[entry]->adamp, rh->atmos->Nspace);

							if (status == RH_OK) status = Damping(rh, line, linelist[entry]->adamp);
							if (status != RH_OK) {

								/* --- Take the new entry out of the list -- */

								free(linelist[entry]->adamp);
								free(linelist[entry]);
								linelist[entry] = NULL;
								(*Nlist)--;
								return status;
							}
						} else
							linelist[entry]->adamp = NULL;
					}
					linelist[entry]->used = TRUE;

					gij        = line->Bji / line->Bij;
					twohnu3_c2 = line->Aji / line->Bji;

					/* --- Evaluate absorption and emission coefficients -- - */

					for (nc = 0; nc < line->Ncomponent; nc++) {
						for (k = 0; k < rh->atmos->Nspace; k++) {
							v = (lambda - line->lambda0 - line->c_shift[nc]) *
								CLIGHT / (line->lambda0 * ast->vbroad[k]);
							if (rh->atmos->moving) {
								if (to_obs)
									v += rh->ops->vproject(rh, k, mu) / ast->vbroad[k];
								else
									v -= rh->ops->vproject(rh, k, mu) / ast->vbroad[k];
							}
							if (line->Voigt)
								phi = Voigt(linelist[entry]->adamp[k], v, NULL) *
									  line->c_fraction[nc];
							else
								phi = exp(-SQ(v));

							Vij = hc_4PI * line->Bij * phi / (SQRTPI * ast->vbroad[k]);
							chi[k] += Vij * (n[i][k] - gij * n[j][k]);
							eta[k] += twohnu3_c2 * gij * Vij * n[j][k];
						}
					}
				}
			}
		}
	}
	/* --- Remove lines from the line list that have not been used at this
		   wavelength, and sort list --                  -------------- */

	for (l = 0; l < *Nlist; l++) {
		if (!linelist[l]->used) {
			if (linelist[l]->adamp) free(linelist[l]->adamp);
			free(linelist[l]);
			linelist[l] = NULL;
		}
	}
	for (l = 0; l < N_MAX_METAL_OVERLAP; l++) {
		if (linelist[l] == NULL) {
			for (m = l + 1; m < N_MAX_METAL_OVERLAP; m++) {
				if (linelist[m] != NULL) {
					linelist[l] = linelist[m];
					linelist[m] = NULL;
					break;
				}
			}
		}
	}
	/* --- Count number of entries in the list --        -------------- */

	*Nlist = 0;
	for (l = 0; l < N_MAX_METAL_OVERLAP; l++)
		if (linelist[l]) (*Nlist)++;

	*result = backgrflags;
	return RH_OK;
}
/* ------- end ---------------------------- passive_bb.c ------------ */
