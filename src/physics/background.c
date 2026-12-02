/* ------- file: -------------------------- background.c ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu May 20 13:55:29 2021 --

	   --------------------------                      ----------RH-- */

/* Driving subroutine for background opacity sources.

 * Included at the moment:

  ++ Thomson scattering by free electrons

  ++ Hydrogen:
	-- Bound-free absorption and emission by neutral Hydrogen
	-- Free-free absorption and emission by neutral Hydrogen
	-- Rayleigh scattering by neutral Hydrogen and Helium
	-- Rayleigh scattering by molecular Hydrogen (H2)
	-- Bound-free absorption and emission by Hminus (H^-)
	-- Free-free absorption and emission by Hminus (H + e)
	-- Free-free absorption and emission by H2minus (H2 + e)
	-- Free-free absorption and emission by H2plus (H + H^+)

  ++ Metals:
	-- Bound-free absorption and emission from metals specified in
	   file background.input.
	-- Bound-bound absorption and emission from metals specified in
	   file background.input.
	-- LTE Bound-bound absorption and emission all elements from
	   a Kurucz line list.

  ++ Molecules:
	-- Chemical equilibrium is calculated for molecules specified
	   in file background.input and populations of constituent atoms
	   are reduced accordingly.
	-- molecular opacities (LTE) may be taken into account by specifying
	   data files with transition lists in the molecular input files.
	-- Bound-free absorption and emission by OH and CH molecules.

 * Atomic models are specified in atoms.input, molecules in
   molecules.input

 * Entries for the atoms.input and molecules.input files should have
   the form, respectively:

	-------------------------------------------------------------------
   |                                                                  |
   |   Nmetal                                                         |
   |                                                                  |
   |   model file ACTIVE/PASSIVE  INITIAL_SOLUTION   population file  |
   |                          .                                       |
   |                          .                                       |
   |                                                                  |
   |   Nmolecule                                                      |
   |                                                                  |
   |   model file ACTIVE/PASSIVE  INITIAL_SOLUTION                    |
   |                 .                                                |
   |                 .                                                |
	-------------------------------------------------------------------


   Nmetal and Nmolecule are the number of metal and molecule entries.
   metalID is the two-character atomID, the next entry is either
   set to LTE or NLTE, model_file is the input file containing atomic
   data for this metal (generic atomic input data format), and
   population_file is the input file containing the NLTE population
   numbers from a previous calculation. This last entry is only read when
   the second entry is set to NLTE.

   -- Units:
	  Wavelengths are given in nm, densities in m^-3, opacities in m^2,
	  and emissivities in J s^-1 Hz^-1 sr^-1.

 Note: The model atom file for hydrogen is specified in keyword.input.
	   If H_LTE = TRUE is specified there LTE hydrogen populations are
	   used. See: distribute_nH in the file hydrogen.c

 Note: Scattering opacity is added to total opacity after all
	   contributions have been computed.

 Note: The quantities chi_ai and eta_ai store the angle-inpendent
	   opacities and emissivities in case atmos.moving == TRUE.
	   In static atmospheres these quantities are just mapped to
	   atmos.chi_c and atmos.eta_c to save memory space.

 Note: If write_analyze_output == FALSE the auxiliary output files for
	   the Background Record Structure (BRS), metals, and molecules
	   are NOT written. This option is used when Background is called
	   from programs like solveray (formal solution along one specific
	   ray) in cases with moving atmospheres (angle-dependent opacity).

 Note: If equilibria_only is set to TRUE only the electron density,
	   LTE populations and collisions, and chemical equilibria are
	   evaluated.

 Note: Record numbers stored in atmos.backgrrecno refer to records
	   of the size atmos.Nspace. If a polarized line is present 9
	   (4 + 4 + 1, no magneto-optical effects), or 12 (7 + 4 +1, with
	   magneto-optical effects) records are used, otherwise 3 (1 + 1 + 1)
	   records.
	   If the atmosphere is moving, or if a polarized line is present
	   data is stored for each angle and wavelength, otherwise data
	   is stored once for each wavelength only.
	   --                                              -------------- */

#include <fcntl.h>
#include <limits.h>
#include <math.h>
#include <stdatomic.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "constant.h"
#include "background.h"
#include "error.h"
#include "statistics.h"
#include "inputs.h"
#include "xdr.h"
#include "parallel.h"
#include "state.h"

#define COMMENT_CHAR "#"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- backgroundRange.c ------- */

/* --- Per-worker scratch space of the main loop in Background(). The
	   quantities have the roles described in Background(). In the static
	   unpolarized case chi_ai, eta_ai, and sca_ai alias chi_c, eta_c, and
	   sca_c. pending holds the indices into atmos.backgrrecno of the
	   (mu, to_obs) entries of the current wavelength that have not been
	   written yet. Memory per worker, in units of Nspace doubles:
	   7 for a static unpolarized atmosphere, 10 if it is moving, 22 with
	   Stokes (28 with magneto-optical effects), plus the PassiveBBCache
	   and 2 * Nrays ints. --                          -------------- */

typedef struct {
	double *chi, *eta, *scatt, *chip, *chi_c, *eta_c, *sca_c, *chip_c,
		*chi_ai, *eta_ai, *sca_ai, *Bnu;
	PassiveBBCache *passivecache;
	int            *pending, Npending;
} BackgroundScratch;

/* --- Data shared by the workers: read-only inputs, the scratch space
	   per worker, and the counter of records in background.dat. -- --- */

typedef struct {
	BackgroundScratch **scratch;
	bool_t              do_fudge;
	int                 Nfudge;
	double             *lambda_fudge, **fudge, *thomson;
	Atom               *He;
	atomic_llong        backgrrecno;
} BackgroundJob;

static BackgroundScratch *backgroundScratchCreate(RHState *rh)
{
	int                NrecStokes;
	BackgroundScratch *sc;

	/* --- Allocate the temporary storage space of one worker. See
		   Background() for what the quantities are used for -- ------- */

	NrecStokes = (rh->atmos.Stokes) ? 4 : 1;

	sc = (BackgroundScratch *) mallocOrAbort(sizeof(BackgroundScratch));

	sc->chi_c = (double *) mallocOrAbort(NrecStokes * rh->atmos.Nspace * sizeof(double));
	sc->eta_c = (double *) mallocOrAbort(NrecStokes * rh->atmos.Nspace * sizeof(double));
	sc->sca_c = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));

	sc->chi   = (double *) mallocOrAbort(NrecStokes * rh->atmos.Nspace * sizeof(double));
	sc->eta   = (double *) mallocOrAbort(NrecStokes * rh->atmos.Nspace * sizeof(double));
	sc->scatt = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));

	if (rh->atmos.Stokes && rh->input.magneto_optical) {
		sc->chip   = (double *) mallocOrAbort(3 * rh->atmos.Nspace * sizeof(double));
		sc->chip_c = (double *) mallocOrAbort(3 * rh->atmos.Nspace * sizeof(double));
	} else {
		sc->chip   = NULL;
		sc->chip_c = NULL;
	}

	if (rh->atmos.moving || rh->atmos.Stokes) {
		sc->chi_ai = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));
		sc->eta_ai = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));
		sc->sca_ai = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));
	} else {
		sc->chi_ai = sc->chi_c;
		sc->eta_ai = sc->eta_c;
		sc->sca_ai = sc->sca_c;
	}
	sc->Bnu = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));

	sc->passivecache = passiveBBCacheCreate();
	sc->pending      = (int *) mallocOrAbort(2 * rh->atmos.Nrays * sizeof(int));
	sc->Npending     = 0;

	return sc;
}

static void backgroundScratchFree(RHState *rh, BackgroundScratch *sc)
{
	free(sc->chi);
	free(sc->eta);
	free(sc->scatt);
	free(sc->Bnu);
	free(sc->chi_c);
	free(sc->eta_c);
	free(sc->sca_c);

	if (rh->atmos.moving || rh->atmos.Stokes) {
		free(sc->chi_ai);
		free(sc->eta_ai);
		free(sc->sca_ai);
	}
	if (rh->atmos.Stokes && rh->input.magneto_optical) {
		free(sc->chip);
		free(sc->chip_c);
	}
	passiveBBCacheFree(sc->passivecache);
	free(sc->pending);
	free(sc);
}

static rh_status reserveRecords(RHState *rh, BackgroundJob *job, int nspect, int *first)
{
	const char routineName[] = "reserveRecords";

	long long recno;
	int       Nrec;

	/* --- Reserve the records for a block of background data of
		   wavelength nspect and give the number of the first. The
		   counter is 64-bit, but atmos.backgrrecno is int. With one
		   worker the blocks follow each other in wavelength order. -- */

	Nrec  = backgroundRecords(rh, nspect);
	recno = atomic_fetch_add(&job->backgrrecno, Nrec);
	if (recno + Nrec > INT_MAX)
		return Fail(rh, RH_E_INPUT, routineName,
					"Record number of background data exceeds INT_MAX");

	*first = (int) recno;
	return RH_OK;
}

static void backgroundRange(RHState *rh, int begin, int end, int nt, void *arg)
{
	const char   routineName[] = "backgroundRange";
	register int k, nspect, n, mu, to_obs;

	int                index, recno = 0, Nwrite, NrecStokes;
	double             wavelength, Hmin_fudge, scatt_fudge, metal_fudge;
	flags              backgrflags;
	BackgroundJob     *job = (BackgroundJob *) arg;
	BackgroundScratch *sc  = job->scratch[nt];

	bool_t  do_fudge     = job->do_fudge;
	int     Nfudge       = job->Nfudge;
	double *lambda_fudge = job->lambda_fudge, **fudge = job->fudge,
		   *thomson = job->thomson;
	Atom   *He      = job->He;
	double *chi = sc->chi, *eta = sc->eta, *scatt = sc->scatt, *chip = sc->chip,
		   *chi_c = sc->chi_c, *eta_c = sc->eta_c, *sca_c = sc->sca_c,
		   *chip_c = sc->chip_c, *chi_ai = sc->chi_ai, *eta_ai = sc->eta_ai,
		   *sca_ai = sc->sca_ai, *Bnu = sc->Bnu;

	/* --- After a failure (recorded by Fail) the worker returns, and no
		   more work is handed out --                      -------------- */

	for (nspect = begin; nspect < end; nspect++) {
		sc->Npending = 0;
		wavelength   = rh->spectrum.lambda[nspect];

		/* --- The Planck function at this wavelength --   -------------- */

		Planck(rh->atmos.Nspace, rh->atmos.T, wavelength, Bnu);

		/* --- Initialize the flags for this wavelength -- -------------- */

		rh->atmos.backgrflags[nspect].hasline     = FALSE;
		rh->atmos.backgrflags[nspect].ispolarized = FALSE;

		/* --- Initialize angle-independent quantities --  -------------- */

		for (k = 0; k < rh->atmos.Nspace; k++) {
			chi_ai[k] = 0.0;
			eta_ai[k] = 0.0;
			sca_ai[k] = thomson[k];
		}
		/* --- Negative hydrogen ion, bound-free and free-free -- ------- */

		if (Hminus_bf(rh, wavelength, chi, eta)) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += eta[k];
			}
		}
		if (Hminus_ff(rh, wavelength, chi)) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += chi[k] * Bnu[k];
			}
		}
		/* --- Opacity fudge factors, applied to Hminus opacity -- ------ */

		if (do_fudge) {
			Linear(Nfudge, lambda_fudge, fudge[0],
				   1, &wavelength, &Hmin_fudge, FALSE);
			for (k = 0; k < rh->atmos.Nspace; k++) {
				chi_ai[k] *= Hmin_fudge;
				eta_ai[k] *= Hmin_fudge;
			}
		}
		/* --- Opacities from bound-free transitions in OH and CH -- ---- */

		if (OH_bf_opac(rh, wavelength, chi, eta)) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += eta[k];
			}
		}
		if (CH_bf_opac(rh, wavelength, chi, eta)) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += eta[k];
			}
		}
		/* --- Neutral Hydrogen Bound-Free and Free-Free --  ------------ */

		if (Hydrogen_bf(rh, wavelength, chi, eta)) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += eta[k];
			}
		}
		if (Hydrogen_ff(rh, wavelength, chi) != RH_OK) return;
		for (k = 0; k < rh->atmos.Nspace; k++) {
			chi_ai[k] += chi[k];
			eta_ai[k] += chi[k] * Bnu[k];
		}
		/* --- Rayleigh scattering by neutral hydrogen --  -------------- */

		if (Rayleigh(rh, wavelength, rh->atmos.H, scatt)) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				sca_ai[k] += scatt[k];
			}
		}
		/* --- Rayleigh scattering by neutral helium --    -------------- */

		if (He && Rayleigh(rh, wavelength, He, scatt)) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				sca_ai[k] += scatt[k];
			}
		}
		/* --- Absorption by H + H^+ (referred to as H2plus free-free) -- */

		if (H2plus_ff(rh, wavelength, chi)) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += chi[k] * Bnu[k];
			}
		}
		/* --- Rayleigh scattering and free-free absorption by
			   molecular hydrogen --                       -------------- */

		if (Rayleigh_H2(rh, wavelength, scatt)) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				sca_ai[k] += scatt[k];
			}
		}
		if (H2minus_ff(rh, wavelength, chi)) {
			for (k = 0; k < rh->atmos.Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += chi[k] * Bnu[k];
			}
		}
		/* --- Bound-Free opacities due to ``metals'' --   -------------- */

		if (do_fudge) {
			Linear(Nfudge, lambda_fudge, fudge[2],
				   1, &wavelength, &metal_fudge, FALSE);
		} else {
			metal_fudge = 1.0;
		}
		/* --- Note: Hydrogen bound-free opacities are calculated in
			   routine Hydrogen_bf --                      -------------- */

		Metal_bf(rh, wavelength, rh->atmos.Natom - 1, rh->atmos.atoms + 1, chi, eta);
		for (k = 0; k < rh->atmos.Nspace; k++) {
			chi_ai[k] += chi[k] * metal_fudge;
			eta_ai[k] += eta[k] * metal_fudge;
		}
		/* --- Add the scattering opacity to the absorption part to store
			   the total opacity --                        -------------- */

		if (do_fudge) {
			Linear(Nfudge, lambda_fudge, fudge[1],
				   1, &wavelength, &scatt_fudge, FALSE);
		} else {
			scatt_fudge = 1.0;
		}
		for (k = 0; k < rh->atmos.Nspace; k++) {
			sca_ai[k] *= scatt_fudge;
			chi_ai[k] += sca_ai[k];
		}
		/* --- Now the contributions that may be angle-dependent due to the
			   presence of atomic or molecular lines --    -------------- */

		if (rh->atmos.moving || rh->atmos.Stokes) {
			for (mu = 0; mu < rh->atmos.Nrays; mu++) {
				for (to_obs = 0; to_obs <= 1; to_obs++) {
					index = 2 * (nspect * rh->atmos.Nrays + mu) + to_obs;

					/* --- First, copy the angle-independent parts -- --------- */

					for (k = 0; k < rh->atmos.Nspace; k++) {
						chi_c[k] = chi_ai[k];
						eta_c[k] = eta_ai[k];
						sca_c[k] = sca_ai[k];
					}

					/* --- Zero the polarized quantities, if necessary -- ----- */

					if (rh->atmos.Stokes) {
						for (k = rh->atmos.Nspace; k < 4 * rh->atmos.Nspace; k++) {
							chi_c[k] = 0.0;
							eta_c[k] = 0.0;
						}
						if (rh->input.magneto_optical)
							for (k = 0; k < 3 * rh->atmos.Nspace; k++) chip_c[k] = 0.0;
					}
					/* --- Add opacity from passive atomic lines (including
						   hydrogen) --                          -------------- */

					if (rh->input.allow_passive_bb) {
						if (passive_bb(rh, sc->passivecache, wavelength, nspect, mu, to_obs, chi, eta,
									   chip, &backgrflags) != RH_OK)
							return;
						if (backgrflags.hasline) {
							rh->atmos.backgrflags[nspect].hasline = TRUE;
							if (backgrflags.ispolarized) {
								NrecStokes                                = 4;
								rh->atmos.backgrflags[nspect].ispolarized = TRUE;
								if (rh->input.magneto_optical) {
									for (k = 0; k < 3 * rh->atmos.Nspace; k++)
										chip_c[k] += chip[k];
								}
							} else
								NrecStokes = 1;

							for (k = 0; k < NrecStokes * rh->atmos.Nspace; k++) {
								chi_c[k] += chi[k];
								eta_c[k] += eta[k];
							}
						}
					}
					/* --- Add opacity from Kurucz line list --  -------------- */

					if (rh->atmos.Nrlk > 0) {
						backgrflags = rlk_opacity(rh, wavelength, nspect, mu, to_obs,
												  chi, eta, scatt, chip);
						if (backgrflags.hasline) {
							rh->atmos.backgrflags[nspect].hasline = TRUE;
							if (backgrflags.ispolarized) {
								NrecStokes                                = 4;
								rh->atmos.backgrflags[nspect].ispolarized = TRUE;
								if (rh->input.magneto_optical) {
									for (k = 0; k < 3 * rh->atmos.Nspace; k++)
										chip_c[k] += chip[k];
								}
							} else
								NrecStokes = 1;

							for (k = 0; k < NrecStokes * rh->atmos.Nspace; k++) {
								chi_c[k] += chi[k];
								eta_c[k] += eta[k];
							}
							if (rh->input.rlkscatter) {
								for (k = 0; k < rh->atmos.Nspace; k++) {
									sca_c[k] += scatt[k];
									chi_c[k] += scatt[k];
								}
							}
						}
					}
					/* --- Add opacity from molecular lines --   -------------- */

					if (MolecularOpacity(rh, wavelength, nspect, mu, to_obs, chi, eta, chip,
										 &backgrflags) != RH_OK)
						return;
					if (backgrflags.hasline) {
						rh->atmos.backgrflags[nspect].hasline = TRUE;
						if (backgrflags.ispolarized) {
							NrecStokes                                = 4;
							rh->atmos.backgrflags[nspect].ispolarized = TRUE;
							if (rh->input.magneto_optical) {
								for (k = 0; k < 3 * rh->atmos.Nspace; k++)
									chip_c[k] += chip[k];
							}
						} else
							NrecStokes = 1;

						for (k = 0; k < NrecStokes * rh->atmos.Nspace; k++) {
							chi_c[k] += chi[k];
							eta_c[k] += eta[k];
						}
					}
					/* --- Store angle-dependent results only if at least one
							   line was found at this wavelength --  -------------- */

					if ((mu == rh->atmos.Nrays - 1 && to_obs) ||
						(rh->atmos.backgrflags[nspect].hasline &&
						 (rh->atmos.moving || rh->atmos.backgrflags[nspect].ispolarized))) {

						/* --- Reserve the records of this block. Entries
							   that were not written since the previous
							   block of this wavelength point to this one,
							   as they did when the counter ran in
							   wavelength order -- --------------------- */

						if (reserveRecords(rh, job, nspect, &recno) != RH_OK) return;
						for (n = 0; n < sc->Npending; n++)
							rh->atmos.backgrrecno[sc->pending[n]] = recno;
						sc->Npending                 = 0;
						rh->atmos.backgrrecno[index] = recno;
						if (writeBackground(rh, nspect, mu, to_obs, chi_c, eta_c, sca_c, chip_c,
											&Nwrite) != RH_OK)
							return;
						RH_ASSERT(rh, Nwrite == backgroundRecords(rh, nspect), routineName,
								  "Reserved and written number of records differ");
					} else
						sc->pending[sc->Npending++] = index;
				}
			}
		} else {
			/* --- Angle-independent case. First, add opacity from passive
			   atomic lines (including hydrogen) --      -------------- */

			if (rh->input.allow_passive_bb) {
				if (passive_bb(rh, sc->passivecache, wavelength, nspect, 0, TRUE, chi, eta, NULL,
							   &backgrflags) != RH_OK)
					return;
				if (backgrflags.hasline) {
					rh->atmos.backgrflags[nspect].hasline = TRUE;
					for (k = 0; k < rh->atmos.Nspace; k++) {
						chi_c[k] += chi[k];
						eta_c[k] += eta[k];
					}
				}
			}
			/* --- Add opacity from Kurucz line list --      -------------- */

			if (rh->atmos.Nrlk > 0) {
				backgrflags = rlk_opacity(rh, wavelength, nspect, 0, TRUE,
										  chi, eta, scatt, NULL);
				if (backgrflags.hasline) {
					rh->atmos.backgrflags[nspect].hasline = TRUE;
					for (k = 0; k < rh->atmos.Nspace; k++) {
						chi_c[k] += chi[k];
						eta_c[k] += eta[k];
					}
					if (rh->input.rlkscatter) {
						for (k = 0; k < rh->atmos.Nspace; k++) {
							sca_c[k] += scatt[k];
							chi_c[k] += scatt[k];
						}
					}
				}
			}
			/* --- Add opacity from molecular lines --       -------------- */

			if (MolecularOpacity(rh, wavelength, nspect, 0, TRUE, chi, eta, NULL,
								 &backgrflags) != RH_OK)
				return;
			if (backgrflags.hasline) {
				rh->atmos.backgrflags[nspect].hasline = TRUE;
				for (k = 0; k < rh->atmos.Nspace; k++) {
					chi_c[k] += chi[k];
					eta_c[k] += eta[k];
				}
			}
			/* --- Store results --                          -------------- */

			if (reserveRecords(rh, job, nspect, &recno) != RH_OK) return;
			rh->atmos.backgrrecno[nspect] = recno;
			if (writeBackground(rh, nspect, 0, 0, chi_c, eta_c, sca_c, NULL, &Nwrite) != RH_OK)
				return;
			RH_ASSERT(rh, Nwrite == backgroundRecords(rh, nspect), routineName,
					  "Reserved and written number of records differ");
		}
	}
}
/* ------- end ---------------------------- backgroundRange.c ------- */

/* ------- begin -------------------------- Background.c ------------ */

/* --- Whether background.dat is open, kept between calls of
	   Background() --                                 -------------- */

static bool_t fd_open = FALSE;

static rh_status backgroundOpacities(RHState *rh, bool_t write_analyze_output);

/* --- Background() runs more than once with SOLVE_NE = ITERATION, in
	   hydrostatic equilibrium and in the map G with ne in the state:
	   close the file of the previous call before opening it again
	   (B-39) --                                       -------------- */

static void closeBackgroundFile(RHState *rh)
{
	if (fd_open) {
		unmapBackground();
		close(rh->atmos.fd_background);
		fd_open = FALSE;
	}
}

static void      freePassiveDepthArrays(RHState *rh);
static rh_status computeBackground(RHState *rh, bool_t write_analyze_output, bool_t equilibria_only)
{
	const char routineName[] = "Background";

	rh_status status;

	bool_t fromscratch;
	int    n;

	getCPU(rh, 2, TIME_START, NULL);

	/* --- The arrays of hydrogen, the active species, H2 and the H^-
		   densities must have been made for the current atmosphere
		   (Q-65); those of the passive atoms and molecules that the
		   previous Background() freed (Q-64) are made again here, and
		   kept when made for it --                       -------------- */

	RH_TRY(atmosArraysCurrent(rh));

	for (n = 1; n < rh->atmos.Natom; n++)
		if (!rh->atmos.atoms[n].active)
			RH_TRY(atomAtmosArrays(rh, &rh->atmos.atoms[n], FALSE));
	for (n = 1; n < rh->atmos.Nmolecule; n++)
		if (!rh->atmos.molecules[n].active)
			moleculeAtmosArrays(rh, &rh->atmos.molecules[n], FALSE);

	if (rh->input.solve_ne == ONCE || rh->input.solve_ne == ITERATION) {
		if (rh->background.ne_generation != rh->atmos.generation) {
			rh->background.ne_generation = rh->atmos.generation;
			rh->background.ne_iter       = 0; /* a new atmosphere (Q-67) */
		}
		fromscratch = (rh->input.solve_ne == ONCE ||
					   (rh->input.solve_ne == ITERATION && rh->background.ne_iter == 0))
						  ? TRUE
						  : FALSE;
		Solve_ne(rh, rh->atmos.ne, fromscratch);
		rh->background.ne_iter++;
	}
	RH_TRY(SetLTEQuantities(rh));

	if (rh->input.NonICE)
		RH_TRY(readMolecules(rh, MOLECULAR_CONCENTRATION_FILE));
	else
		RH_TRY(ChemicalEquilibrium(rh, N_MAX_CHEM_ITER, CHEM_ITER_LIMIT));

	if (equilibria_only) {

		/* --- If we only need ne, LTE populations and collisions, and
			   chemical equilibrium leave here --          -------------- */

		getCPU(rh, 2, TIME_POLL, "Total Background");
		return RH_OK;
	}

	/* --- Background() runs more than once with SOLVE_NE = ITERATION
		   and in hydrostatic equilibrium: close the file of the
		   previous call before opening it again (B-39) -- ------------ */

	closeBackgroundFile(rh);

	if (rh->input.old_background) {
		if ((rh->atmos.fd_background =
				 open(rh->input.background_File, O_RDONLY, 0)) == -1) {
			return Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s",
						rh->input.background_File);
		}
		fd_open = TRUE;
		if ((status = readBRS(rh)) != RH_OK) {
			closeBackgroundFile(rh);
			return status;
		}
		mapBackground(rh);
		return RH_OK;
	}

	return backgroundOpacities(rh, write_analyze_output);
}

/* ------- begin -------------------------- backgroundOpacities.c --- */

static rh_status backgroundOpacities(RHState *rh, bool_t write_analyze_output)
{
	const char   routineName[] = "Background";
	register int nspect, n;

	char          inputLine[MAX_LINE_SIZE];
	bool_t        do_fudge;
	int           Nfudge, Nworker = 0, chunk;
	double       *thomson = NULL, *lambda_fudge = NULL, **fudge = NULL;
	Atom         *He;
	FILE         *fp_fudge = NULL;
	BackgroundJob job;
	rh_status     result = RH_OK;
	bool_t        written;

	/* --- The opacities, emissivities and scattering of the background
		   at every wavelength, from the current ne, LTE populations and
		   chemical equilibrium, into background.dat --  -------------- */

	closeBackgroundFile(rh);
	getCPU(rh, 3, TIME_START, NULL);

	job.scratch = NULL;
	do_fudge    = FALSE;

	if (strcmp(rh->input.fudgeData, "none")) {
		do_fudge = TRUE;

		/* --- Read wavelength-dependent fudge factors to compensate for
			   missing UV backround line haze --           -------------- */

		if ((fp_fudge = fopen(rh->input.fudgeData, "r")) == NULL) {
			result = Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s", rh->input.fudgeData);
			goto failed;
		}
		Message(rh, "\n-Fudging background opacities with file\n  %s\n\n",
				rh->input.fudgeData);

		/* --- The table is interpolated with Linear (at least two
			   wavelengths, strictly monotonic), and each value is the
			   factor minus 1 for the H-minus, scattering and metal
			   opacities, so it must be at least -1 (a factor >= 0).
			   Anything else stops here (B-65): one wavelength made
			   Linear read past the table, a repeated one divided by
			   zero, a value below -1 gave a negative opacity -- ----- */

		RH_TRY_GOTO(result, failed, getLine(rh, fp_fudge, COMMENT_CHAR, inputLine));
		if (sscanf(inputLine, "%d", &Nfudge) != 1 || Nfudge < 2) {
			result = Fail(rh, RH_E_DATA, routineName, "Opacity fudge file %.200s: the first line must give the number"
													  " of wavelengths, at least 2 (read \"%.40s\")",
						  rh->input.fudgeData, inputLine);
			goto failed;
		}
		lambda_fudge = (double *) mallocOrAbort(Nfudge * sizeof(double));
		fudge        = matrix_double(rh, 3, Nfudge);
		for (n = 0; n < Nfudge; n++) {
			RH_TRY_GOTO(result, failed, getLine(rh, fp_fudge, COMMENT_CHAR, inputLine));
			if (sscanf(inputLine, "%lf %lf %lf %lf", &lambda_fudge[n],
					   &fudge[0][n], &fudge[1][n], &fudge[2][n]) != 4 ||
				!isfinite(lambda_fudge[n]) || !isfinite(fudge[0][n]) ||
				!isfinite(fudge[1][n]) || !isfinite(fudge[2][n])) {
				result = Fail(rh, RH_E_DATA, routineName, "Opacity fudge file %.200s, wavelength %d of %d: need four"
														  " numbers, wavelength and three factors minus 1 (read \"%.60s\")",
							  rh->input.fudgeData, n + 1, Nfudge, inputLine);
				goto failed;
			}
			for (int i = 0; i < 3; i++) {
				if (fudge[i][n] < -1.0) {
					result = Fail(rh, RH_E_DATA, routineName, "Opacity fudge file %.200s, wavelength %g nm: value %g"
															  " below -1 (the file gives factor - 1, and the factor"
															  " multiplies an opacity: it must be >= 0)",
								  rh->input.fudgeData, lambda_fudge[n], fudge[i][n]);
					goto failed;
				}
			}
			if (n >= 2 && (lambda_fudge[n] - lambda_fudge[n - 1]) *
								  (lambda_fudge[1] - lambda_fudge[0]) <=
							  0.0) {
				result = Fail(rh, RH_E_DATA, routineName, "Opacity fudge file %.200s: wavelengths must be strictly"
														  " increasing or decreasing (%g nm after %g nm)",
							  rh->input.fudgeData, lambda_fudge[n], lambda_fudge[n - 1]);
				goto failed;
			}
		}
		if (lambda_fudge[1] == lambda_fudge[0]) {
			result = Fail(rh, RH_E_DATA, routineName, "Opacity fudge file %.200s: wavelengths must be strictly"
													  " increasing or decreasing (%g nm repeated)",
						  rh->input.fudgeData, lambda_fudge[0]);
			goto failed;
		}
		for (n = 0; n < 3 * Nfudge; n++) fudge[0][n] += 1.0;
		fclose(fp_fudge);
		fp_fudge = NULL;
	}

	/* --- The temporary storage space is allocated per worker, further
		   down, in backgroundScratchCreate. The quantities are used
		   for the following purposes:

		 - chi, eta, scatt: Get contributions to opacity, emissivity,
		   and scattering opacity, respectively, from a specific process
		   for a given wavelength and possibly angle.

		 - chi_c, eta_c, sca_c: Collect the total opacity, emissivity
		   and scattering opacity for a given wavelength and possibly
		   angle.

		 - chi_ai, eta_ai: Collect the angle-independent part of
		   opacity and emissivity for each wavelength so that these
		   need not be recalculated in an angle-dependent case.
		   When the atmosphere is not moving and has no magnetic fields
		   these just point to the total quantities chi_c and eta_c.

	 Note: In case of magnetic fields in the atmosphere chi, eta and
		   chip, and chi_c, eta_c and chip_c contain all four Stokes
		   parameters, and should be allocated a 4 and 3 times larger
		   storage space, respectively.
		   --                                            -------------- */

	/* --- Thomson scattering by free electrons is wavelength independent
		   in non-relativistic limit so we compute it only once -- ---- */

	thomson = (double *) mallocOrAbort(rh->atmos.Nspace * sizeof(double));
	Thomson(rh, thomson);

	/* --- Check whether an atomic model is present for He -- --------- */

	He = (rh->atmos.elements[1].model) ? rh->atmos.elements[1].model : NULL;

	/* --- Read background files from Kurucz data file. The list does
		   not depend on the atmosphere: when Background() is called
		   again it is kept from the first call (B-39) -- -------------- */

	if (!rh->background.rlk_read) {
		rh->atmos.Nrlk = 0;
		RH_TRY_GOTO(result, failed, readKuruczLines(rh, rh->input.KuruczData));
		if (rh->atmos.Nrlk > 0) {
			qsort(rh->atmos.rlk_lines, rh->atmos.Nrlk, sizeof(RLK_Line), rlk_ascend);
		}
		rh->background.rlk_read = TRUE;
	}
	/* --- Allocate memory for the boolean array that stores whether
		   a wavelength overlaps with a Bound-Bound transition in the
		   background, or whether it is polarized --     -------------- */

	/* --- Background() runs more than once with SOLVE_NE = ITERATION
		   and in hydrostatic equilibrium: free the arrays of the
		   previous call (B-11) --                        -------------- */

	free(rh->atmos.backgrflags);
	free(rh->atmos.backgrrecno);
	rh->atmos.backgrflags = (flags *) mallocOrAbort(rh->spectrum.Nspect * sizeof(flags));
	for (nspect = 0; nspect < rh->spectrum.Nspect; nspect++) {
		rh->atmos.backgrflags[nspect].hasline     = FALSE;
		rh->atmos.backgrflags[nspect].ispolarized = FALSE;
	}
	/* --- Allocate memory for the list of record numbers that specifies
		   for each wavelength where to find the background opacity,
		   scattering opacity, and emissivity --         -------------- */

	if (rh->atmos.moving || rh->atmos.Stokes) {
		rh->atmos.backgrrecno =
			(int *) mallocOrAbort(2 * rh->spectrum.Nspect * rh->atmos.Nrays * sizeof(int));
	} else
		rh->atmos.backgrrecno = (int *) mallocOrAbort(rh->spectrum.Nspect * sizeof(int));

	/* --- Open output file for background opacity, emissivity,
		   scattering. The values are stored as float (M-1); truncate,
		   so that a file left by an earlier run (possibly in double)
		   does not keep its size --                     -------------- */

	/* --- Float by default (M-1); BACKGROUND_DOUBLE = TRUE stores
		   double, without the emissivity scale (docs/SOLVER.md 3.7:
		   the float rounding is noise when Background() runs inside
		   the iteration) --                              -------------- */

	if (rh->input.background_double) {
		rh->atmos.backgrbytes  = sizeof(double);
		rh->atmos.backgretaexp = 0;
	} else {
		rh->atmos.backgrbytes  = sizeof(float);
		rh->atmos.backgretaexp = BACKGR_ETA_EXP;
	}
	if ((rh->atmos.fd_background =
			 open(rh->input.background_File, O_RDWR | O_CREAT | O_TRUNC,
				  PERMISSIONS)) == -1) {
		result = Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s",
					  rh->input.background_File);
		goto failed;
	}
	fd_open = TRUE;

	/* --- One-time setup for the opacity routines called in the main
		   loop, and the cache for passive_bb --         -------------- */

	RH_TRY_GOTO(result, failed, backgroundPrepare(rh));
	if (rh->atmos.Nrlk > 0) RH_TRY_GOTO(result, failed, rlk_prepare(rh));

	/* --- Go through the spectrum and add the different opacity and
		   emissivity contributions. This is the main loop, over
		   wavelengths. Each worker has its own scratch space, and the
		   wavelengths are handed out in chunks with dynamic scheduling,
		   because the cost per wavelength varies a lot (dense line
		   forests versus continuum). The chunk is about 1/8 of a
		   thread's share of the spectrum, at most 32 wavelengths: small
		   enough to balance the load, large enough to keep the counter
		   uncontended. With input.Nthreads <= 1 everything runs in this
		   thread, in wavelength order, and the layout of background.dat
		   is the sequential one. With more threads the order of the
		   blocks in the file varies from run to run; readers find them
		   through atmos.backgrrecno. --                 -------------- */

	Nworker = (rh->input.Nthreads > 1) ? rh->input.Nthreads : 1;
	chunk   = rh->spectrum.Nspect / (8 * Nworker);
	if (chunk > 32) chunk = 32;
	if (chunk < 1) chunk = 1;

	job.scratch      = (BackgroundScratch **) mallocOrAbort(Nworker * sizeof(BackgroundScratch *));
	job.do_fudge     = do_fudge;
	job.Nfudge       = Nfudge;
	job.lambda_fudge = lambda_fudge;
	job.fudge        = fudge;
	job.thomson      = thomson;
	job.He           = He;
	atomic_init(&job.backgrrecno, 0);
	for (n = 0; n < Nworker; n++) job.scratch[n] = backgroundScratchCreate(rh);

	RH_TRY_GOTO(result, failed,
				parallelForDynamic(rh, rh->spectrum.Nspect, chunk, Nworker, backgroundRange, &job));

	if (rh->atmos.Nrlk > 0) rlk_cleanup(rh);

	if (write_analyze_output) {
		/* --- Write background record structure --          ------------ */

		RH_TRY_GOTO(result, failed, writeBRS(rh));

		/* --- Write out the metals and molecules --         ------------ */

		/* --- Whether metals.out was written is not checked (B-85) -- */

		RH_TRY_GOTO(result, failed, writeMetals(rh, "metals.out", &written));
		RH_TRY_GOTO(result, failed, writeMolecules(rh, MOLECULAR_CONCENTRATION_FILE));
	}
	/* --- The passive atoms and molecules (all but H and H2), the
		   partition functions and the Kurucz lines are model data:
		   kept, and freed by freeBackgroundModel (Q-64). Their arrays
		   for the atmosphere (LTE populations, number densities,
		   Doppler velocities, the element populations of the Kurucz
		   lines) are freed here, as the whole species were before,
		   unless HYDROSTATIC or SOLVE_NE = ITERATION calls
		   Background() again; the next Background() makes them again
		   for its atmosphere --                         -------------- */

	freePassiveDepthArrays(rh);

	getCPU(rh, 3, TIME_POLL, "Background Opacity");

	/* --- Free the temporary space set up by backgroundPrepare -- --- */

	backgroundCleanup(rh);

	for (n = 0; n < Nworker; n++) backgroundScratchFree(rh, job.scratch[n]);
	free(job.scratch);
	free(thomson);

	if (do_fudge) {
		free(lambda_fudge);
		freeMatrix(rh, (void **) fudge);
	}

	/* --- The formal solutions read the file through a mapping (P-18) */

	mapBackground(rh);

	getCPU(rh, 2, TIME_POLL, "Total Background");
	return RH_OK;

	/* --- After a failure: free and close what this call holds -- -- */

failed:
	if (fp_fudge != NULL) fclose(fp_fudge);
	free(lambda_fudge);
	if (fudge != NULL) freeMatrix(rh, (void **) fudge);
	rlk_cleanup(rh);
	backgroundCleanup(rh);
	if (job.scratch != NULL) {
		for (n = 0; n < Nworker; n++) backgroundScratchFree(rh, job.scratch[n]);
		free(job.scratch);
	}
	free(thomson);
	closeBackgroundFile(rh);
	return result;
}
/* ------- end ---------------------------- backgroundOpacities.c --- */

/* ------- begin -------------------------- freePassiveDepthArrays.c  */

static void freePassiveDepthArrays(RHState *rh)
{
	register int n;

	/* --- The arrays of the passive atoms and molecules (all but H and
		   H2) and the element populations of the Kurucz lines belong to
		   the atmosphere: freed at the end of Background() unless
		   HYDROSTATIC or SOLVE_NE = ITERATION calls it again, as the
		   whole species were before Q-64; computeBackground makes them
		   again --                                      -------------- */

	if (rh->atmos.hydrostatic || rh->input.solve_ne >= ITERATION) return;

	for (n = 1; n < rh->atmos.Natom; n++)
		if (!rh->atmos.atoms[n].active) freeAtomDepthArrays(rh, &rh->atmos.atoms[n]);
	for (n = 1; n < rh->atmos.Nmolecule; n++)
		if (!rh->atmos.molecules[n].active && &rh->atmos.molecules[n] != rh->atmos.H2)
			freeMoleculeDepthArrays(rh, &rh->atmos.molecules[n]);
	if (strcmp(rh->input.KuruczData, "none")) {
		for (n = 0; n < rh->atmos.Nelem; n++) {
			if (elementState(rh, &rh->atmos.elements[n])->n) freeMatrix(rh, (void **) elementState(rh, &rh->atmos.elements[n])->n);
			elementState(rh, &rh->atmos.elements[n])->n = NULL;
		}
	}
}
/* ------- end ---------------------------- freePassiveDepthArrays.c  */

/* ------- begin -------------------------- freeBackgroundModel.c --- */

void freeBackgroundModel(RHState *rh)
{
	register int n;

	/* --- Frees the model data that Background() reads and keeps: the
		   passive atoms and molecules except H and H2 (atoms[0] and
		   molecules[0], which the readers require), the partition
		   functions and ionization potentials of the elements, with the
		   element populations made for the Kurucz lines, and the Kurucz
		   lines with their Zeeman patterns. Until Q-64, Background()
		   freed these at its end unless it was going to be called
		   again; the complete free path of the model is Q-68. -- ---- */

	for (n = 1; n < rh->atmos.Natom; n++)
		if (!rh->atmos.atoms[n].active) freeAtom(rh, &rh->atmos.atoms[n]);
	for (n = 1; n < rh->atmos.Nmolecule; n++)
		if (!rh->atmos.molecules[n].active && &rh->atmos.molecules[n] != rh->atmos.H2)
			freeMolecule(rh, &rh->atmos.molecules[n]);

	if (strcmp(rh->input.KuruczData, "none")) {
		free(rh->atmos.Tpf);
		rh->atmos.Tpf = NULL;
		for (n = 0; n < rh->atmos.Nelem; n++) {
			free(rh->atmos.elements[n].ionpot);
			rh->atmos.elements[n].ionpot = NULL;
			if (rh->atmos.elements[n].pf) freeMatrix(rh, (void **) rh->atmos.elements[n].pf);
			rh->atmos.elements[n].pf = NULL;
			if (elementState(rh, &rh->atmos.elements[n])->n) freeMatrix(rh, (void **) elementState(rh, &rh->atmos.elements[n])->n);
			elementState(rh, &rh->atmos.elements[n])->n = NULL;
		}
	}
	for (n = 0; n < rh->atmos.Nrlk; n++) {
		if (rh->atmos.rlk_lines[n].zm != NULL) freeZeeman(rh->atmos.rlk_lines[n].zm);
	}
	free(rh->atmos.rlk_lines);
	rh->atmos.rlk_lines     = NULL;
	rh->atmos.Nrlk          = 0;
	rh->background.rlk_read = FALSE;
}
/* ------- end ---------------------------- freeBackgroundModel.c --- */

/* --- The background of the state of the map G with ne in the state
	   (S-2b, docs/SOLVER.md): everything Background() derives from ne
	   and the populations, as a function of the current ne and
	   populations only. ntotal starts from its initial value (abundance
	   times nHtot), not from an earlier call; the chemical equilibrium
	   takes the neutral fractions of active atoms from their
	   populations and is converged to rounding (N-61); the
	   populations of active atoms are not rescaled. Analysis output
	   (brs.out, metals.out, molecules.out) only if asked -- ------- */

rh_status BackgroundOfState(RHState *rh, bool_t write_analyze_output)
{
	register int n, k;

	double t_start = wallClock();
	Atom  *atom;

	getCPU(rh, 2, TIME_START, NULL);
	for (n = 0; n < rh->atmos.Natom; n++) {
		atom = &rh->atmos.atoms[n];
		for (k = 0; k < rh->atmos.Nspace; k++)
			atomState(rh, atom)->ntotal[k] = atom->abundance * rh->atmos.nHtot[k];
	}
	RH_TRY(SetLTEQuantities(rh));
	RH_TRY(ChemicalEquilibriumOfState(rh, N_MAX_CHEM_ITER, CHEM_ITER_LIMIT));
	RH_TRY(backgroundOpacities(rh, write_analyze_output));
	workAdd(rh, WORK_BACKGROUND, wallClock() - t_start);
	return RH_OK;
}

/* --- Background() with its calls and wall time counted for the work
	   statistics (S-1, SOLVER.md section 4.1) --       -------------- */

rh_status Background(RHState *rh, bool_t write_analyze_output, bool_t equilibria_only)
{
	double    t_start = wallClock();
	rh_status status;

	/* --- After a failure the passive depth arrays are freed as after
		   a success, so that the next Background() makes them again
		   (Q-64) --                                     -------------- */

	if ((status = computeBackground(rh, write_analyze_output, equilibria_only)) != RH_OK) {
		freePassiveDepthArrays(rh);
		return status;
	}
	workAdd(rh, WORK_BACKGROUND, wallClock() - t_start);
	return RH_OK;
}
/* ------- end ---------------------------- Background.c ------------ */

/* ------- begin -------------------------- backgroundPrepare.c ----- */

rh_status backgroundPrepare(RHState *rh)
{
	/* --- One-time setup of the state that the continuum and passive
		   line opacity routines would otherwise initialize lazily at
		   the first wavelength. After this they only read shared data,
		   and can be called concurrently for different wavelengths.
		   Call after the atmosphere (T), the passive atoms, and the
		   molecules are in place. --                  -------------- */

	RH_TRY(hydrogenPrepare(rh));
	RH_TRY(metalPrepare(rh));
	RH_TRY(molecularPrepare(rh));

	/* --- Rayleigh scattering by H and He needs their ground level in
		   the neutral stage --                          -------------- */

	RH_TRY(RayleighCheck(rh, rh->atmos.H));
	if (rh->atmos.elements[1].model != NULL) RH_TRY(RayleighCheck(rh, rh->atmos.elements[1].model));
	return RH_OK;
}
/* ------- end ---------------------------- backgroundPrepare.c ----- */

/* ------- begin -------------------------- backgroundCleanup.c ----- */

void backgroundCleanup(RHState *rh)
{
	/* --- Free the temporary space allocated by backgroundPrepare. The
		   spline coefficients of the passive atoms are freed with the
		   atoms. --                                   -------------- */

	hydrogenCleanup(rh);
}
/* ------- end ---------------------------- backgroundCleanup.c ----- */
