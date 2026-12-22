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

 Note: If analyze == FALSE the auxiliary output files for
	   the Background Record Structure (BRS), metals, and molecules
	   are NOT written. This option is used when Background is called
	   from ray mode (rh --mode=ray: formal solution along one specific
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
#include "parallel.h"
#include "state.h"

#define COMMENT_CHAR "#"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- backgroundLayout.c ------ */

void backgroundLayoutFree(RHBackgroundLayout *lay)
{
	free(lay->first);
	free(lay->nrec);
	memset(lay, 0, sizeof(*lay));
}

rh_status backgroundLayout(RHState *rh, const flags *fl, int *recno, RHBackgroundLayout *lay)
{
	const char routineName[] = "backgroundLayout";

	int       Nspect  = rh->model->spectrum.Nspect;
	int       Nrays   = rh->model->rays.Nrays;
	bool_t    angular = rh->atmos->moving || rh->atmos->Stokes;
	long long rec     = 0;
	int       Nmax, nspect, mu, to_obs, n, Npending, *pending = NULL;
	rh_status status;

	/* --- Number the blocks as the sequential loop of backgroundRange
		   does (and the one-worker layout of the file before Q-98): in
		   a moving or polarized atmosphere a wavelength with a line
		   writes a block for each ray and direction, one without writes
		   one, with the last entry, and the entries before it point to
		   it. In a static unpolarized one every wavelength has a block --- */

	Nmax = angular ? 2 * Nspect * Nrays : Nspect;
	memset(lay, 0, sizeof(*lay));
	RH_TRY_GOTO(status, nomem, RH_CALLOC(rh, lay->first, (size_t) Nmax + 1));
	RH_TRY_GOTO(status, nomem, RH_CALLOC(rh, lay->nrec, (size_t) Nmax + 1));
	lay->Nspect = Nspect;
	lay->fl     = fl;
	RH_TRY_GOTO(status, nomem, RH_MALLOC(rh, pending, (size_t) (2 * Nrays + 1)));

	for (nspect = 0; nspect < Nspect; nspect++) {
		int Nrec = backgroundRecordsOf(rh, fl[nspect]);

		if (!angular) {
			recno[nspect]            = (int) rec;
			lay->first[lay->Nblock]  = (int) rec;
			lay->nrec[lay->Nblock++] = Nrec;
			rec += Nrec;
			if (rec > INT_MAX) goto toolong;
			continue;
		}
		Npending = 0;
		for (mu = 0; mu < Nrays; mu++) {
			for (to_obs = 0; to_obs <= 1; to_obs++) {
				int index = 2 * (nspect * Nrays + mu) + to_obs;

				if ((mu == Nrays - 1 && to_obs) || (fl[nspect].hasline && (rh->atmos->moving || fl[nspect].ispolarized))) {
					for (n = 0; n < Npending; n++) recno[pending[n]] = (int) rec;
					Npending                 = 0;
					recno[index]             = (int) rec;
					lay->first[lay->Nblock]  = (int) rec;
					lay->nrec[lay->Nblock++] = Nrec;
					rec += Nrec;
					if (rec > INT_MAX) goto toolong;
				} else
					pending[Npending++] = index;
			}
		}
	}
	free(pending);
	lay->Nrec = rec;
	return RH_OK;

toolong:
	free(pending);
	backgroundLayoutFree(lay);
	return Fail(rh, RH_E_INPUT, routineName, "Record number of background data exceeds INT_MAX");

nomem:
	free(pending);
	backgroundLayoutFree(lay);
	return status;
}
/* ------- end ---------------------------- backgroundLayout.c ------ */

/* ------- begin -------------------------- backgroundRange.c ------- */

/* --- Per-worker scratch space of the main loop in Background(). The
	   quantities have the roles described in Background(). In the static
	   unpolarized case chi_ai, eta_ai, and sca_ai alias chi_c, eta_c, and
	   sca_c. pending holds the indices into atmos.backgrrecno of the
	   (mu, to_obs) entries of the current wavelength that have not been
	   written yet. Memory per worker, in units of Nspace doubles:
	   7 for a static unpolarized atmosphere, 10 if it is moving, 22 with
	   Stokes (28 with magneto-optical effects), plus 13 for the sums of
	   the Kurucz lines (rlk_sums, P-15) of a static atmosphere with
	   Stokes and Kurucz lines, plus the PassiveBBCache and 2 * Nrays
	   ints. --                                        -------------- */

typedef struct {
	double *chi, *eta, *scatt, *chip, *chi_c, *eta_c, *sca_c, *chip_c,
		*chi_ai, *eta_ai, *sca_ai, *Bnu;
	PassiveBBCache *passivecache;
	int            *pending, Npending;
	RLKSums         rlk; /* block allocated only with Stokes, no motion, Kurucz lines (P-15) */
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
	const flags        *prepass; /* flags of every wavelength (Q-98 A) */
	bool_t              headed;  /* the record numbers are the layout's, in backgrrecno before the workers start (Q-98 B) */
} BackgroundJob;

static void backgroundScratchFree(RHState *rh, BackgroundScratch *sc)
{
	if (sc == NULL) return;
	free(sc->chi);
	free(sc->eta);
	free(sc->scatt);
	free(sc->Bnu);
	free(sc->chi_c);
	free(sc->eta_c);
	free(sc->sca_c);

	/* --- chi_ai, eta_ai, and sca_ai alias chi_c, eta_c, and sca_c
		   unless the atmosphere is moving or polarized --  ----------- */

	if (rh->atmos->moving || rh->atmos->Stokes) {
		free(sc->chi_ai);
		free(sc->eta_ai);
		free(sc->sca_ai);
	}
	if (rh->atmos->Stokes && rh->options->input.magneto_optical) {
		free(sc->chip);
		free(sc->chip_c);
	}
	if (rh->atmos->Stokes && !rh->atmos->moving && rh->model->Nrlk > 0) free(sc->rlk.block);
	passiveBBCacheFree(sc->passivecache);
	free(sc->pending);
	free(sc);
}

static rh_status backgroundScratchCreate(RHState *rh, BackgroundScratch **out)
{
	int                NrecStokes;
	rh_status          status = RH_OK;
	BackgroundScratch *sc;

	/* --- Allocate the temporary storage space of one worker. See
		   Background() for what the quantities are used for. The struct
		   starts all NULL, so that a failure frees what exists -- ---- */

	*out       = NULL;
	NrecStokes = (rh->atmos->Stokes) ? 4 : 1;

	sc = (BackgroundScratch *) callocOrAbort(1, sizeof(BackgroundScratch));

	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->chi_c, NrecStokes * rh->atmos->Nspace));
	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->eta_c, NrecStokes * rh->atmos->Nspace));
	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->sca_c, rh->atmos->Nspace));

	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->chi, NrecStokes * rh->atmos->Nspace));
	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->eta, NrecStokes * rh->atmos->Nspace));
	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->scatt, rh->atmos->Nspace));

	if (rh->atmos->Stokes && rh->options->input.magneto_optical) {
		RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->chip, 3 * rh->atmos->Nspace));
		RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->chip_c, 3 * rh->atmos->Nspace));
	}

	if (rh->atmos->moving || rh->atmos->Stokes) {
		RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->chi_ai, rh->atmos->Nspace));
		RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->eta_ai, rh->atmos->Nspace));
		RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->sca_ai, rh->atmos->Nspace));
	} else {
		sc->chi_ai = sc->chi_c;
		sc->eta_ai = sc->eta_c;
		sc->sca_ai = sc->sca_c;
	}
	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->Bnu, rh->atmos->Nspace));
	if (rh->atmos->Stokes && !rh->atmos->moving && rh->model->Nrlk > 0) {
		double *block;
		RH_TRY_GOTO(status, failed, RH_MALLOC(rh, block, RLK_SUMS_N * rh->atmos->Nspace));
		rlk_sums_bind(&sc->rlk, block, rh->atmos->Nspace);
	}

	sc->passivecache = passiveBBCacheCreate();
	RH_TRY_GOTO(status, failed, RH_MALLOC(rh, sc->pending, 2 * rh->model->rays.Nrays));
	sc->Npending = 0;

	*out = sc;
	return RH_OK;

failed:
	backgroundScratchFree(rh, sc);
	return status;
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

/* ------- begin -------------------------- backgroundFlagsPrepass.c  */

/* --- The flags hasline and ispolarized of every wavelength, before
	   the background is computed (Q-98). Both depend on the wavelength
	   alone, never on the direction: the window tests of passive_bb,
	   rlk_opacity and MolecularOpacity are unshifted and set the flags
	   before any profile work (evidence/bg-latch). The flag-only entry
	   points (passive_bb_flags, rlk_flags, MolecularFlags) share those
	   tests with the routines, and the flags are combined here as in
	   backgroundRange: in the static unpolarized case ispolarized is
	   never set (no Stokes, not moving). With these the number of
	   records of every wavelength, and so every record offset, is known
	   in advance (a prefix sum over the blocks). --   -------------- */

static void flagsRange(RHState *rh, int begin, int end, int nt, void *arg)
{
	flags *out = (flags *) arg;
	int    nspect;
	bool_t angular = rh->atmos->moving || rh->atmos->Stokes;

	(void) nt;
	for (nspect = begin; nspect < end; nspect++) {
		double wavelength = rh->model->spectrum.lambda[nspect];
		flags  f, c;

		f.hasline     = FALSE;
		f.ispolarized = FALSE;

		if (rh->options->input.allow_passive_bb) {
			c = passive_bb_flags(rh, wavelength);
			if (c.hasline) f.hasline = TRUE;
			if (c.hasline && angular && c.ispolarized) f.ispolarized = TRUE;
		}
		if (rh->model->Nrlk > 0) {
			c = rlk_flags(rh, wavelength);
			if (c.hasline) f.hasline = TRUE;
			if (c.hasline && angular && c.ispolarized) f.ispolarized = TRUE;
		}
		if (MolecularFlags(rh, wavelength, &c) != RH_OK) return;
		if (c.hasline) f.hasline = TRUE;
		if (c.hasline && angular && c.ispolarized) f.ispolarized = TRUE;

		out[nspect] = f;
	}
}

rh_status backgroundFlagsPrepass(RHState *rh, flags *out)
{
	int Nworker = (rh->run.Nthreads > 1) ? rh->run.Nthreads : 1;
	int chunk   = rh->model->spectrum.Nspect / (8 * Nworker);

	if (chunk > 32) chunk = 32;
	if (chunk < 1) chunk = 1;
	return parallelForDynamic(rh, rh->model->spectrum.Nspect, chunk, Nworker, flagsRange, out);
}
/* ------- end ---------------------------- backgroundFlagsPrepass.c  */

static void backgroundRange(RHState *rh, int begin, int end, int nt, void *arg)
{
	const char   routineName[] = "backgroundRange";
	register int k, nspect, n, mu, to_obs;

	int                index, recno = 0, Nwrite, NrecStokes;
	double             wavelength, Hmin_fudge, scatt_fudge, metal_fudge;
	flags              backgrflags;
	bool_t             added;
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
		wavelength   = rh->model->spectrum.lambda[nspect];

		/* --- The Planck function at this wavelength --   -------------- */

		Planck(rh->atmos->Nspace, rh->atmos->T, wavelength, Bnu);

		/* --- Initialize the flags for this wavelength -- -------------- */

		rh->solver->background.backgrflags[nspect].hasline     = FALSE;
		rh->solver->background.backgrflags[nspect].ispolarized = FALSE;

		/* --- Initialize angle-independent quantities --  -------------- */

		for (k = 0; k < rh->atmos->Nspace; k++) {
			chi_ai[k] = 0.0;
			eta_ai[k] = 0.0;
			sca_ai[k] = thomson[k];
		}
		/* --- Negative hydrogen ion, bound-free and free-free -- ------- */

		if (Hminus_bf(rh, wavelength, chi, eta)) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += eta[k];
			}
		}
		if (Hminus_ff(rh, wavelength, chi)) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += chi[k] * Bnu[k];
			}
		}
		/* --- Opacity fudge factors, applied to Hminus opacity -- ------ */

		if (do_fudge) {
			Linear(Nfudge, lambda_fudge, fudge[0],
				   1, &wavelength, &Hmin_fudge, FALSE);
			for (k = 0; k < rh->atmos->Nspace; k++) {
				chi_ai[k] *= Hmin_fudge;
				eta_ai[k] *= Hmin_fudge;
			}
		}
		/* --- Opacities from bound-free transitions in OH and CH -- ---- */

		if (OH_bf_opac(rh, wavelength, chi, eta)) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += eta[k];
			}
		}
		if (CH_bf_opac(rh, wavelength, chi, eta)) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += eta[k];
			}
		}
		/* --- Neutral Hydrogen Bound-Free and Free-Free --  ------------ */

		if (Hydrogen_bf(rh, wavelength, chi, eta)) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += eta[k];
			}
		}
		if (Hydrogen_ff(rh, wavelength, chi) != RH_OK) return;
		for (k = 0; k < rh->atmos->Nspace; k++) {
			chi_ai[k] += chi[k];
			eta_ai[k] += chi[k] * Bnu[k];
		}
		/* --- Rayleigh scattering by neutral hydrogen --  -------------- */

		if (Rayleigh(rh, wavelength, rh->model->H, scatt)) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				sca_ai[k] += scatt[k];
			}
		}
		/* --- Rayleigh scattering by neutral helium --    -------------- */

		if (He && Rayleigh(rh, wavelength, He, scatt)) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				sca_ai[k] += scatt[k];
			}
		}
		/* --- Absorption by H + H^+ (referred to as H2plus free-free) -- */

		if (H2plus_ff(rh, wavelength, chi)) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				chi_ai[k] += chi[k];
				eta_ai[k] += chi[k] * Bnu[k];
			}
		}
		/* --- Rayleigh scattering and free-free absorption by
			   molecular hydrogen --                       -------------- */

		if (Rayleigh_H2(rh, wavelength, scatt)) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
				sca_ai[k] += scatt[k];
			}
		}
		if (H2minus_ff(rh, wavelength, chi)) {
			for (k = 0; k < rh->atmos->Nspace; k++) {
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

		if (Metal_bf(rh, wavelength, rh->model->Natom - 1, rh->model->atoms + 1, chi, eta,
					 &added) != RH_OK) return;
		for (k = 0; k < rh->atmos->Nspace; k++) {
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
		for (k = 0; k < rh->atmos->Nspace; k++) {
			sca_ai[k] *= scatt_fudge;
			chi_ai[k] += sca_ai[k];
		}
		/* --- Now the contributions that may be angle-dependent due to the
			   presence of atomic or molecular lines --    -------------- */

		if (rh->atmos->moving || rh->atmos->Stokes) {
			/* --- A static atmosphere: what the Kurucz lines add does not depend
				   on the ray except through the geometry factors, so the line
				   sums are made once per wavelength (P-15) --  -------------- */

			bool_t rlk_once = (!rh->atmos->moving && rh->model->Nrlk > 0);
			if (rlk_once) (void) rlk_sums(rh, wavelength, &sc->rlk);

			for (mu = 0; mu < rh->model->rays.Nrays; mu++) {
				for (to_obs = 0; to_obs <= 1; to_obs++) {
					index = 2 * (nspect * rh->model->rays.Nrays + mu) + to_obs;

					/* --- First, copy the angle-independent parts -- --------- */

					for (k = 0; k < rh->atmos->Nspace; k++) {
						chi_c[k] = chi_ai[k];
						eta_c[k] = eta_ai[k];
						sca_c[k] = sca_ai[k];
					}

					/* --- Zero the polarized quantities, if necessary -- ----- */

					if (rh->atmos->Stokes) {
						for (k = rh->atmos->Nspace; k < 4 * rh->atmos->Nspace; k++) {
							chi_c[k] = 0.0;
							eta_c[k] = 0.0;
						}
						if (rh->options->input.magneto_optical)
							for (k = 0; k < 3 * rh->atmos->Nspace; k++) chip_c[k] = 0.0;
					}
					/* --- Add opacity from passive atomic lines (including
						   hydrogen) --                          -------------- */

					if (rh->options->input.allow_passive_bb) {
						if (passive_bb(rh, sc->passivecache, wavelength, nspect, mu, to_obs, chi, eta,
									   chip, &backgrflags) != RH_OK)
							return;
						if (backgrflags.hasline) {
							rh->solver->background.backgrflags[nspect].hasline = TRUE;
							if (backgrflags.ispolarized) {
								NrecStokes                                             = 4;
								rh->solver->background.backgrflags[nspect].ispolarized = TRUE;
								if (rh->options->input.magneto_optical) {
									for (k = 0; k < 3 * rh->atmos->Nspace; k++)
										chip_c[k] += chip[k];
								}
							} else
								NrecStokes = 1;

							for (k = 0; k < NrecStokes * rh->atmos->Nspace; k++) {
								chi_c[k] += chi[k];
								eta_c[k] += eta[k];
							}
						}
					}
					/* --- Add opacity from Kurucz line list --  -------------- */

					if (rh->model->Nrlk > 0) {
						if (rlk_once) {
							rlk_ray(rh, &sc->rlk, mu, to_obs, chi, eta, scatt, chip);
							backgrflags.hasline     = sc->rlk.hasline;
							backgrflags.ispolarized = sc->rlk.ispolarized;
						} else
							backgrflags = rlk_opacity(rh, wavelength, nspect, mu, to_obs,
													  chi, eta, scatt, chip);
						if (backgrflags.hasline) {
							rh->solver->background.backgrflags[nspect].hasline = TRUE;
							if (backgrflags.ispolarized) {
								NrecStokes                                             = 4;
								rh->solver->background.backgrflags[nspect].ispolarized = TRUE;
								if (rh->options->input.magneto_optical) {
									for (k = 0; k < 3 * rh->atmos->Nspace; k++)
										chip_c[k] += chip[k];
								}
							} else
								NrecStokes = 1;

							for (k = 0; k < NrecStokes * rh->atmos->Nspace; k++) {
								chi_c[k] += chi[k];
								eta_c[k] += eta[k];
							}
							if (rh->options->input.rlkscatter) {
								for (k = 0; k < rh->atmos->Nspace; k++) {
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
						rh->solver->background.backgrflags[nspect].hasline = TRUE;
						if (backgrflags.ispolarized) {
							NrecStokes                                             = 4;
							rh->solver->background.backgrflags[nspect].ispolarized = TRUE;
							if (rh->options->input.magneto_optical) {
								for (k = 0; k < 3 * rh->atmos->Nspace; k++)
									chip_c[k] += chip[k];
							}
						} else
							NrecStokes = 1;

						for (k = 0; k < NrecStokes * rh->atmos->Nspace; k++) {
							chi_c[k] += chi[k];
							eta_c[k] += eta[k];
						}
					}
					/* --- Store angle-dependent results only if at least one
							   line was found at this wavelength --  -------------- */

					if ((mu == rh->model->rays.Nrays - 1 && to_obs) ||
						(rh->solver->background.backgrflags[nspect].hasline &&
						 (rh->atmos->moving || rh->solver->background.backgrflags[nspect].ispolarized))) {

						/* --- Reserve the records of this block. Entries
							   that were not written since the previous
							   block of this wavelength point to this one,
							   as they did when the counter ran in
							   wavelength order -- --------------------- */

						if (!job->headed) {
							if (reserveRecords(rh, job, nspect, &recno) != RH_OK) return;
							for (n = 0; n < sc->Npending; n++)
								rh->solver->background.backgrrecno[sc->pending[n]] = recno;
							sc->Npending                              = 0;
							rh->solver->background.backgrrecno[index] = recno;
						}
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

			if (rh->options->input.allow_passive_bb) {
				if (passive_bb(rh, sc->passivecache, wavelength, nspect, 0, TRUE, chi, eta, NULL,
							   &backgrflags) != RH_OK)
					return;
				if (backgrflags.hasline) {
					rh->solver->background.backgrflags[nspect].hasline = TRUE;
					for (k = 0; k < rh->atmos->Nspace; k++) {
						chi_c[k] += chi[k];
						eta_c[k] += eta[k];
					}
				}
			}
			/* --- Add opacity from Kurucz line list --      -------------- */

			if (rh->model->Nrlk > 0) {
				backgrflags = rlk_opacity(rh, wavelength, nspect, 0, TRUE,
										  chi, eta, scatt, NULL);
				if (backgrflags.hasline) {
					rh->solver->background.backgrflags[nspect].hasline = TRUE;
					for (k = 0; k < rh->atmos->Nspace; k++) {
						chi_c[k] += chi[k];
						eta_c[k] += eta[k];
					}
					if (rh->options->input.rlkscatter) {
						for (k = 0; k < rh->atmos->Nspace; k++) {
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
				rh->solver->background.backgrflags[nspect].hasline = TRUE;
				for (k = 0; k < rh->atmos->Nspace; k++) {
					chi_c[k] += chi[k];
					eta_c[k] += eta[k];
				}
			}
			/* --- Store results --                          -------------- */

			if (!job->headed) {
				if (reserveRecords(rh, job, nspect, &recno) != RH_OK) return;
				rh->solver->background.backgrrecno[nspect] = recno;
			}
			if (writeBackground(rh, nspect, 0, 0, chi_c, eta_c, sca_c, NULL, &Nwrite) != RH_OK)
				return;
			RH_ASSERT(rh, Nwrite == backgroundRecords(rh, nspect), routineName,
					  "Reserved and written number of records differ");
		}
		/* --- The flags found by the computation are the ones of the
			   pre-pass (Q-98): the record offsets rest on them -- ---- */

		RH_ASSERT(rh,
				  rh->solver->background.backgrflags[nspect].hasline == job->prepass[nspect].hasline &&
					  rh->solver->background.backgrflags[nspect].ispolarized == job->prepass[nspect].ispolarized,
				  routineName, "Flags of wavelength %d differ between the pre-pass and the computation", nspect);
	}
}
/* ------- end ---------------------------- backgroundRange.c ------- */

/* ------- begin -------------------------- Background.c ------------ */

static rh_status backgroundOpacities(RHState *rh, bool_t analyze);

/* --- Background() runs more than once with SOLVE_NE = ITERATION, in
	   hydrostatic equilibrium and in the map G with ne in the state:
	   close the file of the previous call before opening it again
	   (B-39) --                                       -------------- */

static void closeBackgroundFile(RHState *rh)
{
	RHStore *st = rh->solver->background.store;

	if (st != NULL) st->ops->reset(st);
}

/* --- The store of the background: the state's. The memory store is
	   the core's, made here when the first Background() needs it; the
	   file store the program's (rhAttachStores, rh_io): a state that
	   keeps the background in a file and has none was not set up, and
	   the caller fails with backgroundNoStore -- ------------------- */

RHStore *backgroundEnsureStore(RHState *rh)
{
	if (rh->solver->background.store == NULL && rh->options->input.background_store == BG_STORE_MEMORY)
		rh->solver->background.store = memoryStoreCreate();
	return rh->solver->background.store;
}

rh_status backgroundNoStore(RHState *rh, const char *who)
{
	return Fail(rh, RH_E_STATE, who, "The background has no file store: the program makes it (rhAttachStores)");
}

static void      freePassiveDepthArrays(RHState *rh);
static rh_status computeBackground(RHState *rh, bool_t analyze, bool_t equilibria_only)
{
	const char routineName[] = "Background";

	bool_t fromscratch;
	int    n;

	RH_TRY(stageTimer(rh, 2, STAGE_START, NULL));

	/* --- The arrays of hydrogen, the active species, H2 and the H^-
		   densities must have been made for the current atmosphere
		   (Q-65); those of the passive atoms and molecules that the
		   previous Background() freed (Q-64) are made again here, and
		   kept when made for it --                       -------------- */

	RH_TRY(atmosArraysCurrent(rh));

	for (n = 1; n < rh->model->Natom; n++)
		if (!rh->model->atoms[n].active)
			RH_TRY(atomAtmosArrays(rh, &rh->model->atoms[n], FALSE));
	for (n = 1; n < rh->model->Nmolecule; n++)
		if (!rh->model->molecules[n].active)
			RH_TRY(moleculeAtmosArrays(rh, &rh->model->molecules[n], FALSE));

	if (!rh->solver->background.ne_given && (rh->options->input.solve_ne == ONCE || rh->options->input.solve_ne == ITERATION)) {
		if (rh->solver->background.ne_generation != rh->atmos->generation) {
			rh->solver->background.ne_generation = rh->atmos->generation;
			rh->solver->background.ne_iter       = 0; /* a new atmosphere (Q-67) */
		}
		fromscratch = (rh->options->input.solve_ne == ONCE ||
					   (rh->options->input.solve_ne == ITERATION && rh->solver->background.ne_iter == 0))
						  ? TRUE
						  : FALSE;
		RH_TRY(Solve_ne(rh, rh->atmos->ne, fromscratch));
		rh->solver->background.ne_iter++;
	}
	RH_TRY(SetLTEQuantities(rh));

	if (rh->options->input.NonICE)
		RH_TRY(applyNonIce(rh));
	else
		RH_TRY(ChemicalEquilibrium(rh, N_MAX_CHEM_ITER, CHEM_ITER_LIMIT));

	if (equilibria_only) {

		/* --- If we only need ne, LTE populations and collisions, and
			   chemical equilibrium leave here --          -------------- */

		RH_TRY(stageTimer(rh, 2, STAGE_POLL, "Total Background"));
		return RH_OK;
	}

	/* --- Background() runs more than once with SOLVE_NE = ITERATION
		   and in hydrostatic equilibrium: close the file of the
		   previous call before opening it again (B-39) -- ------------ */

	closeBackgroundFile(rh);

	if (rh->options->input.old_background) {
		RHStore *st = backgroundEnsureStore(rh);

		if (st == NULL) return backgroundNoStore(rh, routineName);
		return st->ops->attach_reuse(rh, st, rh->solver->background_File, routineName, FALSE);
	}

	return backgroundOpacities(rh, analyze);
}

/* ------- begin -------------------------- backgroundOpacities.c --- */

static rh_status backgroundOpacities(RHState *rh, bool_t analyze)
{
	const char   routineName[] = "Background";
	register int nspect, n;

	bool_t             do_fudge;
	int                Nfudge = 0, Nworker = 0, chunk;
	double            *thomson = NULL, *lambda_fudge = NULL, **fudge = NULL;
	Atom              *He;
	const FudgeTable  *ft = &rh->model->files.fudge;
	BackgroundJob      job;
	rh_status          result = RH_OK;
	RHStore           *st;
	flags             *prepass = NULL;
	RHBackgroundLayout lay     = {0};

	/* --- The opacities, emissivities and scattering of the background
		   at every wavelength, from the current ne, LTE populations and
		   chemical equilibrium, into background.dat --  -------------- */

	/* --- The lines of the background belong to the model build
		   (buildBackgroundLines, after SortLambda): a client that did
		   not call it would have no Kurucz lines and no cross-section
		   tables, and fail in a worker thread. Checked before any
		   thread starts -- ---------------------------------------- */

	if (!rh->model->kurucz.lines_built)
		return Fail(rh, RH_E_STATE, routineName,
					"The lines of the background were not built: the model build makes them"
					" (call buildBackgroundLines after SortLambda, before Background)");

	if ((st = backgroundEnsureStore(rh)) == NULL) return backgroundNoStore(rh, routineName);
	closeBackgroundFile(rh);
	RH_TRY(stageTimer(rh, 3, STAGE_START, NULL));

	job.scratch = NULL;
	do_fudge    = FALSE;

	if (ft->file.path[0] != '\0') {
		do_fudge = TRUE;

		/* --- The wavelength-dependent fudge factors to compensate for
			   missing UV backround line haze, as the program read and
			   checked them (rhReadData); each value is the factor.
			   Named and not there: this is where they are first
			   needed --                                   -------------- */

		if (!ft->file.present) {
			result = tableAbsent(rh, routineName, &ft->file, "opacity fudge file", "background.opacity_fudge_file",
								 "Unable to open input file", "");
			goto failed;
		}
		Message(rh, "\n-Fudging background opacities with file\n  %s\n\n",
				ft->file.path);
		Nfudge       = ft->N;
		lambda_fudge = ft->lambda;
		fudge        = ft->fudge;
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

	RH_TRY_GOTO(result, failed, RH_MALLOC(rh, thomson, rh->atmos->Nspace));
	Thomson(rh, thomson);

	/* --- Check whether an atomic model is present for He -- --------- */

	He = (rh->model->elements[1].model) ? rh->model->elements[1].model : NULL;

	/* --- Allocate memory for the boolean array that stores whether
		   a wavelength overlaps with a Bound-Bound transition in the
		   background, or whether it is polarized --     -------------- */

	/* --- Background() runs more than once with SOLVE_NE = ITERATION
		   and in hydrostatic equilibrium: free the arrays of the
		   previous call (B-11) --                        -------------- */

	free(rh->solver->background.backgrflags);
	free(rh->solver->background.backgrrecno);
	rh->solver->background.backgrrecno = NULL;
	rh->solver->background.backgrflags = NULL;
	RH_TRY_GOTO(result, failed, RH_MALLOC(rh, rh->solver->background.backgrflags, rh->model->spectrum.Nspect));
	for (nspect = 0; nspect < rh->model->spectrum.Nspect; nspect++) {
		rh->solver->background.backgrflags[nspect].hasline     = FALSE;
		rh->solver->background.backgrflags[nspect].ispolarized = FALSE;
	}
	/* --- Allocate memory for the list of record numbers that specifies
		   for each wavelength where to find the background opacity,
		   scattering opacity, and emissivity --         -------------- */

	if (rh->atmos->moving || rh->atmos->Stokes) {
		rh->solver->background.backgrrecno = NULL;
		RH_TRY_GOTO(result, failed, RH_MALLOC(rh, rh->solver->background.backgrrecno, 2 * (size_t) rh->model->spectrum.Nspect * rh->model->rays.Nrays));
	} else {
		rh->solver->background.backgrrecno = NULL;
		RH_TRY_GOTO(result, failed, RH_MALLOC(rh, rh->solver->background.backgrrecno, rh->model->spectrum.Nspect));
	}

	/* --- The flags of every wavelength, before any background is
		   computed (Q-98): backgroundRange checks that the computation
		   finds the same. For a headed store they give the layout of
		   the records, which the store needs to begin the file -- --- */

	RH_TRY_GOTO(result, failed, RH_MALLOC(rh, prepass, rh->model->spectrum.Nspect));
	RH_TRY_GOTO(result, failed, backgroundFlagsPrepass(rh, prepass));
	job.prepass = prepass;
	job.headed  = st->headed;
	if (st->headed) {
		RH_TRY_GOTO(result, failed, backgroundLayout(rh, prepass, rh->solver->background.backgrrecno, &lay));
		st->layout = &lay;
	}

	/* --- Open output file for background opacity, emissivity,
		   scattering. The values are stored as float (M-1); truncate,
		   so that a file left by an earlier run (possibly in double)
		   does not keep its size --                     -------------- */

	/* --- Float by default (M-1); BACKGROUND_DOUBLE = TRUE stores
		   double, without the emissivity scale (docs/SOLVER.md 3.7:
		   the float rounding is noise when Background() runs inside
		   the iteration) --                              -------------- */

	if (rh->options->input.background_double)
		st->ops->set_format(st, sizeof(double), 0);
	else
		st->ops->set_format(st, sizeof(float), BACKGR_ETA_EXP);
	{
		/* --- The largest number of records the blocks can take: up
			   to 12 per entry of backgrrecno -- ------------------- */

		long long Nentries = (rh->atmos->moving || rh->atmos->Stokes)
								 ? 2LL * rh->model->spectrum.Nspect * rh->model->rays.Nrays
								 : rh->model->spectrum.Nspect;
		long long Nrecmax  = 12 * Nentries;

		RH_TRY_GOTO(result, failed,
					st->ops->begin_write(rh, st, rh->solver->background_File,
										 (int) MIN(Nrecmax, (long long) INT_MAX)));
	}

	/* --- One-time setup for the opacity routines called in the main
		   loop, and the cache for passive_bb --         -------------- */

	RH_TRY_GOTO(result, failed, backgroundPrepare(rh));
	if (rh->model->Nrlk > 0) RH_TRY_GOTO(result, failed, rlk_prepare(rh));

	/* --- Go through the spectrum and add the different opacity and
		   emissivity contributions. This is the main loop, over
		   wavelengths. Each worker has its own scratch space, and the
		   wavelengths are handed out in chunks with dynamic scheduling,
		   because the cost per wavelength varies a lot (dense line
		   forests versus continuum). The chunk is about 1/8 of a
		   thread's share of the spectrum, at most 32 wavelengths: small
		   enough to balance the load, large enough to keep the counter
		   uncontended. With run.Nthreads <= 1 everything runs in this
		   thread, in wavelength order, and the layout of background.dat
		   is the sequential one. With more threads the order of the
		   blocks in the file varies from run to run; readers find them
		   through atmos.backgrrecno. --                 -------------- */

	Nworker = (rh->run.Nthreads > 1) ? rh->run.Nthreads : 1;
	chunk   = rh->model->spectrum.Nspect / (8 * Nworker);
	if (chunk > 32) chunk = 32;
	if (chunk < 1) chunk = 1;

	job.scratch      = (BackgroundScratch **) callocOrAbort(Nworker, sizeof(BackgroundScratch *));
	job.do_fudge     = do_fudge;
	job.Nfudge       = Nfudge;
	job.lambda_fudge = lambda_fudge;
	job.fudge        = fudge;
	job.thomson      = thomson;
	job.He           = He;
	atomic_init(&job.backgrrecno, 0);
	for (n = 0; n < Nworker; n++) RH_TRY_GOTO(result, failed, backgroundScratchCreate(rh, &job.scratch[n]));

	RH_TRY_GOTO(result, failed,
				parallelForDynamic(rh, rh->model->spectrum.Nspect, chunk, Nworker, backgroundRange, &job));

	if (rh->model->Nrlk > 0) rlk_cleanup(rh);

	if (analyze) {
		/* --- Write background record structure --          ------------ */

		RH_TRY_GOTO(result, failed, st->ops->save_index(rh, st));

		/* --- The analysis files, metals.out and molecules.out: the
			   program's writer (Q-78 a, rh->solver->analysis); a state
			   with none writes nothing -- ------------------------- */

		if (rh->solver->analysis.write != NULL) RH_TRY_GOTO(result, failed, rh->solver->analysis.write(rh));
	}
	/* --- The passive atoms and molecules (all but H and H2), the
		   partition functions and the Kurucz lines are model data:
		   kept, and freed by freeModel (Q-68). Their arrays
		   for the atmosphere (LTE populations, number densities,
		   Doppler velocities, the element populations of the Kurucz
		   lines) are freed here, as the whole species were before,
		   unless HYDROSTATIC or SOLVE_NE = ITERATION calls
		   Background() again; the next Background() makes them again
		   for its atmosphere --                         -------------- */

	freePassiveDepthArrays(rh);

	RH_TRY_GOTO(result, failed, stageTimer(rh, 3, STAGE_POLL, "Background Opacity"));

	/* --- Free the temporary space set up by backgroundPrepare -- --- */

	backgroundCleanup(rh);

	for (n = 0; n < Nworker; n++) backgroundScratchFree(rh, job.scratch[n]);
	free(job.scratch);
	free(thomson);
	free(prepass);

	/* --- The formal solutions read the records from the store's
		   memory where it has them (the file through a mapping, P-18) */

	result     = st->ops->finish(rh, st);
	st->layout = NULL;
	backgroundLayoutFree(&lay);
	if (result != RH_OK) {
		closeBackgroundFile(rh);
		return result;
	}

	result = stageTimer(rh, 2, STAGE_POLL, "Total Background");
	if (result != RH_OK) {
		closeBackgroundFile(rh);
		return result;
	}
	return RH_OK;

	/* --- After a failure: free and close what this call holds -- -- */

failed:
	rlk_cleanup(rh);
	backgroundCleanup(rh);
	if (job.scratch != NULL) {
		for (n = 0; n < Nworker; n++) backgroundScratchFree(rh, job.scratch[n]);
		free(job.scratch);
	}
	free(thomson);
	free(prepass);
	st->layout = NULL;
	backgroundLayoutFree(&lay);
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

	if (rh->model->hydrostatic || rh->options->input.solve_ne >= ITERATION) return;

	for (n = 1; n < rh->model->Natom; n++)
		if (!rh->model->atoms[n].active) freeAtomDepthArrays(rh, &rh->model->atoms[n]);
	for (n = 1; n < rh->model->Nmolecule; n++)
		if (!rh->model->molecules[n].active && &rh->model->molecules[n] != rh->model->H2)
			freeMoleculeDepthArrays(rh, &rh->model->molecules[n]);
	if (rh->options->kurucz.named) {
		for (n = 0; n < rh->model->Nelem; n++) {
			if (elementState(rh, &rh->model->elements[n])->n) freeMatrix(rh, (void **) elementState(rh, &rh->model->elements[n])->n);
			elementState(rh, &rh->model->elements[n])->n = NULL;
		}
	}
}
/* ------- end ---------------------------- freePassiveDepthArrays.c  */

/* --- The background of the state of the map G with ne in the state
	   (S-2b, docs/SOLVER.md): everything Background() derives from ne
	   and the populations, as a function of the current ne and
	   populations only. ntotal starts from its initial value (abundance
	   times nHtot), not from an earlier call; the chemical equilibrium
	   takes the neutral fractions of active atoms from their
	   populations and is converged to rounding (N-61); the
	   populations of active atoms are not rescaled. Analysis output
	   (brs.out, metals.out, molecules.out) only if asked -- ------- */

rh_status BackgroundOfState(RHState *rh, bool_t analyze)
{
	register int n, k;

	double t_start = wallClock();
	Atom  *atom;

	RH_TRY(stageTimer(rh, 2, STAGE_START, NULL));
	for (n = 0; n < rh->model->Natom; n++) {
		atom = &rh->model->atoms[n];
		for (k = 0; k < rh->atmos->Nspace; k++)
			atomState(rh, atom)->ntotal[k] = atom->abundance * rh->atmos->nHtot[k];
	}
	RH_TRY(SetLTEQuantities(rh));
	RH_TRY(ChemicalEquilibriumOfState(rh, N_MAX_CHEM_ITER, CHEM_ITER_LIMIT));
	RH_TRY(backgroundOpacities(rh, analyze));
	workAdd(rh, WORK_BACKGROUND, wallClock() - t_start);
	return RH_OK;
}

/* --- Background() with its calls and wall time counted for the work
	   statistics (S-1, SOLVER.md section 4.1) --       -------------- */

rh_status Background(RHState *rh, bool_t analyze, bool_t equilibria_only)
{
	double    t_start = wallClock();
	rh_status status;

	/* --- After a failure the passive depth arrays are freed as after
		   a success, so that the next Background() makes them again
		   (Q-64) --                                     -------------- */

	if ((status = computeBackground(rh, analyze, equilibria_only)) != RH_OK) {
		freePassiveDepthArrays(rh);
		return status;
	}
	workAdd(rh, WORK_BACKGROUND, wallClock() - t_start);
	return RH_OK;
}
/* ------- end ---------------------------- Background.c ------------ */

/* ------- begin -------------------------- buildBackgroundLines.c - */

rh_status buildBackgroundLines(RHState *rh)
{
	/* --- The lines of the background that belong to the model (Q-85
		   a3), built once after the wavelength grid: the Kurucz lines,
		   the interpolation tables of the tabulated bound-free
		   cross-sections of the passive atoms (metalPrepare: made in
		   the first Background() before, a write into the model's
		   continua that the survey had missed) and the Zeeman
		   multiplets of the polarizable lines of the passive molecules
		   (they need the spectrum range). The background itself only
		   reads them -- ------------------------------------------ */

	/* --- A reused background (old_background) needs none of it: the
		   files are not read, as when Background() made them -- ----- */

	if (rh->options->input.old_background) return RH_OK;

	RH_TRY(readKurucz(rh));
	RH_TRY(metalPrepare(rh));
	RH_TRY(molecularZeeman(rh));
	rh->model->kurucz.lines_built = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- buildBackgroundLines.c - */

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

	/* --- Rayleigh scattering by H and He needs their ground level in
		   the neutral stage --                          -------------- */

	RH_TRY(RayleighCheck(rh, rh->model->H));
	if (rh->model->elements[1].model != NULL) RH_TRY(RayleighCheck(rh, rh->model->elements[1].model));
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
