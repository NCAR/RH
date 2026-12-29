/* ------- file: -------------------------- sortlambda.c ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri Dec  6 09:35:11 2019 --

	   Modifications by Chris Osborne (CMO), Glasgow University,
		to prevent interpolation problems at ACTIVE Bound-free edges.

	   --------------------------                      ----------RH-- */

/* --- Sorts wavelengths and determines what transitions are active at
	   which wavelength. --                            -------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "constant.h"
#include "inputs.h"
#include "error.h"
#include "statistics.h"
#include "tables.h"
#include "modelfiles.h"
#include "state.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- SortLambda.c ------------ */

rh_status SortLambda(RHState *rh)
{
	const char   routineName[] = "SortLambda";
	register int kr, n, m, nspect, la, nact;

	bool_t unique;
	int    Nred, Nspectrum, Nlambda_original, Z, i = 0, j = 0, Nwave,
											  Nchanged;
	double          *alpha_original, *alpha_new = NULL, gbf_0, n_eff;
	rh_status        status;
	const double    *wavetable = NULL;
	const WaveTable *wt        = &rh->model->files.wave;
	PchipTable       bftable;
	ActiveSet       *as;
	Atom            *atom;
	Molecule        *molecule;
	AtomicLine      *line;
	AtomicContinuum *continuum;
	MolecularLine   *mrt;

	RH_TRY(stageTimer(rh, 2, STAGE_START, NULL));

	/* --- The wavelength table, if specified, as the program read it
		   (rhReadData). Named and not there: this is where it is
		   first needed --                               -------------- */

	if (wt->file.path[0] != '\0' && !wt->file.present)
		return tableAbsent(rh, routineName, &wt->file, "wavelength table", "wavelengths.table_file",
						   "Unable to open input file", "");
	Nwave     = wt->N;
	wavetable = wt->lambda;

	/* --- Add reference wavelength if necessary --      -------------- */

	Nspectrum = (rh->model->lambda_ref > 0.0) ? Nwave + 1 : Nwave;

	/* --- Symmetric lines with wavelengths of other transitions, of
		   the table or the reference wavelength in their blue half get
		   full profiles (N-55) --                       -------------- */

	if (rh->model->Natom > 0) {
		double *extra = NULL;

		RH_TRY(RH_MALLOC(rh, extra, Nwave + 1));
		for (kr = 0; kr < Nwave; kr++) extra[kr] = wavetable[kr];
		if (rh->model->lambda_ref > 0.0) extra[Nwave] = rh->model->lambda_ref;
		status = asymmetricBlends(rh, extra, Nspectrum, &Nchanged);
		free(extra);
		if (status != RH_OK) return status;
	}

	/* --- Go through the active atoms to collect number of wavelengths
		   for the lines and continua treated in detail -- ------------ */

	rh->model->Nactiveatom = 0;
	for (n = 0; n < rh->model->Natom; n++) {
		atom = &rh->model->atoms[n];
		if (atom->active) {
			for (kr = 0; kr < atom->Ncont; kr++) {
				Nspectrum += atom->continuum[kr].Nlambda;

				/* --- Add one more for edge wavelength (CMO) -- ------------ */

				Nspectrum++;
			}
			for (kr = 0; kr < atom->Nline; kr++)
				Nspectrum += atom->line[kr].Nlambda;

			atom->activeindex = rh->model->Nactiveatom;
			rh->model->Nactiveatom++;
		}
	}
	/* --- Store the pointers to the active atoms, so that they can be
		   enumerated --                                 -------------- */

	if (rh->model->Nactiveatom > 0) {
		status = RH_MALLOC(rh, rh->model->activeatoms, rh->model->Nactiveatom); /* freeModel frees it */
		if (status != RH_OK) {
			rh->model->Nactiveatom = 0; /* the teardown loops over the activeatoms */
			return status;
		}
		for (n = 0; n < rh->model->Natom; n++) {
			atom = &rh->model->atoms[n];
			if (atom->active)
				rh->model->activeatoms[atom->activeindex] = atom;
		}
	} else
		rh->model->activeatoms = NULL;

	/* --- Add number of wavelengths for lines in active molecules -- - */

	rh->model->Nactivemol = 0;
	for (n = 0; n < rh->model->Nmolecule; n++) {
		molecule = &rh->model->molecules[n];
		if (molecule->active) {
			for (kr = 0; kr < molecule->Nrt; kr++)
				Nspectrum += molecule->mrt[kr].Nlambda;

			molecule->activeindex = rh->model->Nactivemol;
			rh->model->Nactivemol++;
		}
	}
	/* --- Store the pointers to the active molecules, so that they can be
		  enumerated --                                  -------------- */

	if (rh->model->Nactivemol > 0) {
		status = RH_MALLOC(rh, rh->model->activemols, rh->model->Nactivemol); /* freeModel frees it */
		if (status != RH_OK) {
			rh->model->Nactivemol = 0; /* the teardown loops over the activemols */
			return status;
		}
		for (n = 0; n < rh->model->Nmolecule; n++) {
			molecule = &rh->model->molecules[n];
			if (molecule->active)
				rh->model->activemols[molecule->activeindex] = molecule;
		}
	} else
		rh->model->activemols = NULL;

	/* --- A model with no wavelength has nothing to compute: no active
		   atom or molecule with lines or continua, no wavelength table and no
		   reference wavelength. The count of unique wavelengths below
		   starts at 1, so that an empty list would be taken for one
		   wavelength, whatever the array holds (B-93: the zero that
		   Planck divided by) -- ------------------------------------- */

	if (Nspectrum == 0) {
		return Fail(rh, RH_E_INPUT, routineName,
					"There is no wavelength to compute: no active atom or molecule with transitions, "
					"no wavelength table (wavelengths.table_file) and no reference wavelength "
					"(wavelengths.reference_nm = %g; none is 0 in 2-D and 3-D)",
					rh->model->lambda_ref);
	}

	/* --- Fill the wavelength array --                  -------------- */

	nspect = 0;
	RH_TRY(RH_MALLOC(rh, rh->model->spectrum.lambda, Nspectrum));

	/* --- First the referenece wavelength if specified -- ------------ */

	if (rh->model->lambda_ref > 0.0)
		rh->model->spectrum.lambda[nspect++] = rh->model->lambda_ref;

	/* --- Then the wavelength table --                  -------------- */

	for (kr = 0; kr < Nwave; kr++)
		rh->model->spectrum.lambda[nspect++] = wavetable[kr];

	/* --- Finally, all the detailed radiative transitions -- --------- */

	rh->model->NPRDactive = 0;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];
		for (kr = 0; kr < atom->Ncont; kr++) {
			continuum = &atom->continuum[kr];

			/* --- NOTE(CMO): Modified the following to insert multiple copies
			   of lambdaEdge if we go over it --         -------------- */

			rh->model->spectrum.lambda[nspect++] = continuum->lambda0;
			for (la = 0; la < continuum->Nlambda; la++)
				if (continuum->lambda[la] <= continuum->lambda0)
					rh->model->spectrum.lambda[nspect++] = continuum->lambda[la];
				else
					rh->model->spectrum.lambda[nspect++] = continuum->lambda0;
		}
		for (kr = 0; kr < atom->Nline; kr++) {
			line = &atom->line[kr];
			for (la = 0; la < line->Nlambda; la++)
				rh->model->spectrum.lambda[nspect++] = line->lambda[la];

			if (line->PRD)
				rh->model->NPRDactive++;
		}
	}
	/* --- Active molecular lines --                     -------------- */

	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];
		for (kr = 0; kr < molecule->Nrt; kr++) {
			mrt = &molecule->mrt[kr];
			for (la = 0; la < mrt->Nlambda; la++)
				rh->model->spectrum.lambda[nspect++] = mrt->lambda[la];
		}
	}
	/* --- Sort the wavelengths in ascending order --    -------------- */

	qsort(rh->model->spectrum.lambda, Nspectrum, sizeof(double), qsascend);

	/* --- Check for duplicate wavelengths --            -------------- */

	rh->model->spectrum.Nspect = 1;
	for (nspect = 1; nspect < Nspectrum; nspect++) {
		if (rh->model->spectrum.lambda[nspect] > rh->model->spectrum.lambda[nspect - 1] + 1e-10) {
			rh->model->spectrum.lambda[rh->model->spectrum.Nspect] = rh->model->spectrum.lambda[nspect];
			rh->model->spectrum.Nspect++;
		}
	}
	Message(rh, "\n %s: Found %d unique wavelengths\n",
			routineName, rh->model->spectrum.Nspect);
	if (rh->model->spectrum.Nspect < Nspectrum) {
		Message(rh, " %s: Eliminated %d duplicate wavelengths\n\n",
				routineName, Nspectrum - rh->model->spectrum.Nspect);
	}
	/* --- Allocate space for wavelength array and active sets -- ----- */

	RH_TRY(RH_REALLOC(rh, rh->model->spectrum.lambda, rh->model->spectrum.Nspect));
	RH_TRY(RH_CALLOC(rh, rh->model->spectrum.as, rh->model->spectrum.Nspect)); /* all that the function holds belongs to the model */

	/* --- Go through each established wavelength and gather active
		   transitions --                                -------------- */

	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
		as = &rh->model->spectrum.as[nspect];

		/* --- as->art and as->mrt store the arrays of active
			   transitions for each active atom
			   and molecule at this wavelength seperately -- ------------ */

		if (rh->model->Nactiveatom > 0) {
			/* --- freeModel frees what is in as; a failure leaves the
				   entries not yet allocated NULL --         -------------- */

			RH_TRY(RH_MALLOC(rh, as->Nactiveatomrt, rh->model->Nactiveatom));
			RH_TRY(RH_MALLOC(rh, as->art, rh->model->Nactiveatom));
			for (nact = 0; nact < rh->model->Nactiveatom; nact++) as->art[nact] = NULL;

			for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
				as->Nactiveatomrt[nact] = 0;
				RH_TRY(RH_MALLOC(rh, as->art[nact], N_MAX_OVERLAP));
			}
		} else {
			as->Nactiveatomrt = NULL;
			as->art           = NULL;
		}

		if (rh->model->Nactivemol > 0) {
			RH_TRY(RH_MALLOC(rh, as->Nactivemolrt, rh->model->Nactivemol));
			RH_TRY(RH_MALLOC(rh, as->mrt, rh->model->Nactivemol));
			for (nact = 0; nact < rh->model->Nactivemol; nact++) as->mrt[nact] = NULL;

			for (nact = 0; nact < rh->model->Nactivemol; nact++) {
				as->Nactivemolrt[nact] = 0;
				RH_TRY(RH_MALLOC(rh, as->mrt[nact], N_MAX_OVERLAP));
			}
		} else {
			as->Nactivemolrt = NULL;
			as->mrt          = NULL;
		}
	}
	/* --- Determine what transitions are active at which
		   wavelengths and store the pointers to those transitions. - - */

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		atom = rh->model->activeatoms[nact];

		/*--- Go through the continua first --             -------------- */

		Nred = 0;
		for (kr = 0; kr < atom->Ncont; kr++) {
			continuum = &atom->continuum[kr];

			/* --- Store the original wavelength array size -- ------------ */

			Nlambda_original = continuum->Nlambda;

			/* --- Find the indices of the lowest (Nblue) and highest (Nred)
				   wavelength of the current transition --     ------------ */

			Hunt(rh->model->spectrum.Nspect, rh->model->spectrum.lambda,
				 continuum->lambda[0], &continuum->Nblue);

			/* --- NOTE(CMO): Changed from lambda[Nlambda-1] -- ----------- */

			Hunt(rh->model->spectrum.Nspect, rh->model->spectrum.lambda,
				 continuum->lambda0, &Nred);
			continuum->Nlambda = Nred - continuum->Nblue + 1;

			/* --- Store the pointer to the current transition in the
			   active set (as) at each wavelength covered by the current
				   transition. Calculate wavelength integration weights - - */

			for (nspect = continuum->Nblue; nspect <= Nred; nspect++) {
				as   = &rh->model->spectrum.as[nspect];
				nact = atom->activeindex;

				as->art[nact][as->Nactiveatomrt[nact]].type            = ATOMIC_CONTINUUM;
				as->art[nact][as->Nactiveatomrt[nact]].ptype.continuum = continuum;
				as->Nactiveatomrt[nact]++;

				if (as->Nactiveatomrt[nact] == N_MAX_OVERLAP) {
					return Fail(rh, RH_E_DATA, routineName, "\n Too many overlapping transitions (> %d) "
															"for atom %s and nspect = %d\n",
								as->Nactiveatomrt[nact], atom->ID, nspect);
				}
			}
			/* --- In case of Bound-Free transition compute absorption
				   cross-section if wavelength dependence is hydrogenic,
			   interpolate if wavelength dependence is given
				   explicitly --                             -------------- */

			if (continuum->hydrogenic) {
				free(continuum->lambda);
				continuum->lambda = rh->model->spectrum.lambda + continuum->Nblue;
				RH_TRY(RH_REALLOC(rh, continuum->alpha, continuum->Nlambda));

				Z     = atom->stage[continuum->j];
				n_eff = Z * sqrt(E_RYDBERG /
								 (atom->E[continuum->j] - atom->E[continuum->i]));
				gbf_0 = Gaunt_bf(continuum->lambda0, n_eff, Z);

				for (la = 0; la < continuum->Nlambda; la++) {
					continuum->alpha[la] = continuum->alpha0 *
										   Gaunt_bf(continuum->lambda[la], n_eff, Z) / gbf_0 *
										   CUBE(continuum->lambda[la] / continuum->lambda0);
				}
			} else {
				/* --- Monotone cubic Hermite in log lambda and log alpha
					   (pchip.c, N-32): positive, no new extrema. A spline
					   went negative around resonances --  -------------- */

				alpha_original = continuum->alpha;
				RH_TRY(pchipTableInit(rh, &bftable, Nlambda_original, continuum->lambda,
									  alpha_original, PCHIP_LOGLOG));

				/* --- A failure keeps alpha_original in the continuum,
					   which its teardown frees --           -------------- */

				status = RH_MALLOC(rh, alpha_new, continuum->Nlambda);
				if (status != RH_OK) {
					pchipTableFree(&bftable);
					return status;
				}
				continuum->alpha = alpha_new;
				pchipTableEval(&bftable, continuum->Nlambda,
							   rh->model->spectrum.lambda + continuum->Nblue, continuum->alpha);
				pchipTableFree(&bftable);

				free(continuum->lambda);
				continuum->lambda = rh->model->spectrum.lambda + continuum->Nblue;
				free(alpha_original);
			}
		}
		/* --- Then go through the bound-bound transitions -- ----------- */

		for (kr = 0; kr < atom->Nline; kr++) {
			line = &atom->line[kr];

			/* --- Store the original wavelength array size --  ----------- */

			Nlambda_original = line->Nlambda;

			/* --- Find the indices of the lowest (Nblue) and highest (Nred)
				   wavelength of the current transition --      ----------- */

			Hunt(rh->model->spectrum.Nspect, rh->model->spectrum.lambda, line->lambda[0],
				 &line->Nblue);
			Hunt(rh->model->spectrum.Nspect, rh->model->spectrum.lambda,
				 line->lambda[line->Nlambda - 1], &Nred);
			line->Nlambda = Nred - line->Nblue + 1;

			/* --- Store the pointer to the current transition in the
				   active set (as) at each wavelength covered by the current
				   transition. Calculate wavelength integration weights - - */

			for (nspect = line->Nblue; nspect <= Nred; nspect++) {
				as   = &rh->model->spectrum.as[nspect];
				nact = atom->activeindex;

				as->art[nact][as->Nactiveatomrt[nact]].type       = ATOMIC_LINE;
				as->art[nact][as->Nactiveatomrt[nact]].ptype.line = line;
				as->Nactiveatomrt[nact]++;

				if (as->Nactiveatomrt[nact] == N_MAX_OVERLAP) {
					return Fail(rh, RH_E_DATA, routineName, "\n Too many overlapping transitions (> %d) "
															"for atom %s and nspect = %d\n",
								as->Nactiveatomrt[nact], atom->ID, nspect);
				}
			}
			free(line->lambda);
			line->lambda = rh->model->spectrum.lambda + line->Nblue;
		}
	}

	for (nact = 0; nact < rh->model->Nactivemol; nact++) {
		molecule = rh->model->activemols[nact];

		Nred = 0;
		for (kr = 0; kr < molecule->Nrt; kr++) {
			mrt = &molecule->mrt[kr];

			/* --- Find the indices of the lowest (Nblue) and highest
				   wavelength of the current transition and allocate memory
				   for the wavelength integration weights -- -------------- */

			Hunt(rh->model->spectrum.Nspect, rh->model->spectrum.lambda,
				 mrt->lambda[0], &mrt->Nblue);
			Hunt(rh->model->spectrum.Nspect, rh->model->spectrum.lambda,
				 mrt->lambda[mrt->Nlambda - 1], &Nred);
			mrt->Nlambda = Nred - mrt->Nblue + 1;

			/* --- Repoint to proper position in wavelength array -- ------ */

			free(mrt->lambda);
			mrt->lambda = rh->model->spectrum.lambda + mrt->Nblue;

			/* --- Store the transition number of the current transition
				   in the active molecular set (as) at each wavelength
				   covered by the current transition. Calculate wavelength
				   integration weights --                      ------------ */

			for (nspect = mrt->Nblue;
				 nspect < mrt->Nblue + mrt->Nlambda; nspect++) {
				as   = &rh->model->spectrum.as[nspect];
				nact = molecule->activeindex;

				as->mrt[nact][as->Nactivemolrt[nact]].type         = mrt->type;
				as->mrt[nact][as->Nactivemolrt[nact]].ptype.vrline = mrt;
				as->Nactivemolrt[nact]++;

				if (as->Nactivemolrt[nact] == N_MAX_OVERLAP) {
					return Fail(rh, RH_E_DATA, routineName, "\n Too many overlapping transitions (> %d) "
															"for molecule %s and nspect = %d\n",
								as->Nactivemolrt[nact], molecule->ID, nspect);
				}
			}
		}
	}

	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
		as = &rh->model->spectrum.as[nspect];

		/* --- For each wavelength in the spectrum gather the unique set of
			   lower and upper levels involved in active atomic transitions at that
			   wavelength. These are needed in the calculation of the cross
			   coupling coefficients in the approximate lambda iteration -- */

		RH_TRY(RH_MALLOC(rh, as->Nlower, rh->model->Nactiveatom));
		RH_TRY(RH_MALLOC(rh, as->Nupper, rh->model->Nactiveatom));

		RH_TRY(RH_MALLOC(rh, as->upper_levels, rh->model->Nactiveatom));
		for (nact = 0; nact < rh->model->Nactiveatom; nact++) as->upper_levels[nact] = NULL; /* for freeModel */
		RH_TRY(RH_MALLOC(rh, as->lower_levels, rh->model->Nactiveatom));
		for (nact = 0; nact < rh->model->Nactiveatom; nact++) as->lower_levels[nact] = NULL;

		for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
			atom = rh->model->activeatoms[nact];

			/* --- First, for each wavelength in the spectrum gather
		   the unique set of lower levels of active transitions
		   within each atomic model --               -------------- */

			as->Nlower[nact] = 0;
			as->Nupper[nact] = 0;
			if (as->Nactiveatomrt[nact] > 0) {
				RH_TRY(RH_MALLOC(rh, as->lower_levels[nact], as->Nactiveatomrt[nact]));
				RH_TRY(RH_MALLOC(rh, as->upper_levels[nact], as->Nactiveatomrt[nact]));
			} else {
				as->lower_levels[nact] = NULL;
				as->upper_levels[nact] = NULL;
			}

			for (n = 0; n < as->Nactiveatomrt[nact]; n++) {
				unique = TRUE;
				switch (as->art[nact][n].type) {
				case ATOMIC_LINE:
					i = as->art[nact][n].ptype.line->i;
					j = as->art[nact][n].ptype.line->j;
					break;
				case ATOMIC_CONTINUUM:
					i = as->art[nact][n].ptype.continuum->i;
					j = as->art[nact][n].ptype.continuum->j;
					break;
				default:;
				}
				for (m = 0; m < as->Nlower[nact]; m++) {
					if (i == as->lower_levels[nact][m]) {
						unique = FALSE;
						break;
					}
				}
				if (unique) {
					as->lower_levels[nact][as->Nlower[nact]] = i;
					as->Nlower[nact]++;
				}

				/* --- Then add the upper level if unique --   -------------- */

				unique = TRUE;
				for (m = 0; m < as->Nupper[nact]; m++) {
					if (j == as->upper_levels[nact][m]) {
						unique = FALSE;
						break;
					}
				}
				if (unique) {
					as->upper_levels[nact][as->Nupper[nact]] = j;
					as->Nupper[nact]++;
				}
			}
		}
		/* --- Reallocate space for the atomic transition arrays -- ------- */

		for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
			if (as->Nactiveatomrt[nact] > 0) {
				RH_TRY(RH_REALLOC(rh, as->art[nact], as->Nactiveatomrt[nact]));
				RH_TRY(RH_REALLOC(rh, as->lower_levels[nact], as->Nlower[nact]));
				RH_TRY(RH_REALLOC(rh, as->upper_levels[nact], as->Nupper[nact]));
			}
		}
		/* --- Reallocate space for the molecular transition arrays -- -- */

		for (nact = 0; nact < rh->model->Nactivemol; nact++) {
			if (as->Nactivemolrt[nact] > 0) {
				RH_TRY(RH_REALLOC(rh, as->mrt[nact], as->Nactivemolrt[nact]));
			}
		}
	}

	/* --- Transitions that span the blue half of a symmetric line
		   integrate across it with the red half mirrored (N-62) -- */

	{
		int Npairs; /* (only the message of mirrorQuadrature uses it) */

		RH_TRY(mirrorQuadrature(rh, &Npairs));
	}

	RH_TRY(stageTimer(rh, 2, STAGE_POLL, "SortLambda"));
	return RH_OK;
}
/* ------- end ---------------------------- SortLambda.c ------------ */
