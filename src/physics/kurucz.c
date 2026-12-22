/* ------- file: -------------------------- kurucz.c ----------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Mon Sep 22 16:01:36 2025 --

	   --------------------------                      ----------RH-- */

/* --- Routines to deal with a Kurucz-format line list. These are lines
	   to be used as LTE background.

	   The input file should contain a list of Kurucz linelist files,
	   one line each, in the format described on the kurucz web page:
		 http://kurucz.harvard.edu/linelists.html

FORMAT(F11.4,F7.3,F6.2,F12.3,F5.2,1X,A10,F12.3,F5.2,1X,A10,
3F6.2,A4,2I2,I3,F6.3,I3,F6.3,2I5,1X,A1,A1,1X,A1,A1,i1,A3.2I5,I6)

 1 wavelength (nm)  air above 200 nm   F11.4
 2 log gf  F7.3
 3 element code = element number + charge/100.  F6.2
 4 first energy level in cm-1   F12.3
 5 J for first level   F5.1
   blank for legibility   1X
 6 label field for first level   A10
 7 second energy level in cm-1   F12.3
		(negative energies are predicted or extrapolated}
 8 J for second level   F5.1
   blank for legibility   1X
 9 label field for second level   A10
10 log of radiative damping constant, Gamma Rad  F6.2 or F6.3
11 log of stark damping constant/electron number. Gamma Stark  F6.2 or F6.3
12 log of van der Waals damping constant/neutral hydrogen number,
	   Gamma van der Waals   F6.2 or F6.3
13 reference that can be expanded in subdirectory LINES   A4
14 non-LTE level index for first level   I2
15 non-LTE level index for second level   I2
16 isotope number   I3
17 hyperfine component log fractional strength  F6.3
18 isotope number  (for diatomics there are two and no hyperfine)   I3
19 log isotopic abundance fraction   F6.3
20 hyperfine shift for first level in mK to be added to E  I5
21 hyperfine shift for second level in mK to be added to E'  I5
   the symbol "F" for legibilty   1X
22 hyperfine F for the first level    I1
23 note on character of hyperfine data for first level: z none, ? guessed  A1
   the symbol "-" for legibility    1X
24 hyperfine F' for the second level  I1
25 note on character of hyperfine data for second level: z none, ? guessed  A1
26 1-digit code, sometimes for line strength classes   I1
27 3-character code such as AUT for autoionizing    A3
28 lande g for first level times 1000   I5
29 lande g for second level times 1000   I5
30 isotope shift of wavelength in mA


 Note: The periodic table index of Kurucz starts at 1 (for Hydrogen).
	   In the RH routines counting starts at 0 in the model's elements
	   structure. This discrepancy is accounted for in the opacity
	   calculation (rlk_opacity.c).
	   --                                              -------------- */

#include <ctype.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "background.h"
#include "spectrum.h"
#include "constant.h"
#include "inputs.h"
#include "error.h"
#include "geometryops.h"
#include "state.h"
#include "tables.h"

#define Q_WING                   20.0
#define MILLI                    1.0E-03
#define ANGSTROM_TO_NM           0.1
#define MAX_GAUSS_DOPPLER        7.0
#define USE_TABULATED_WAVELENGTH 1

/* --- Function prototypes --                          -------------- */

double                 RLKProfile(RHState *rh, RLK_Line *rlk, int k, int mu, bool_t to_obs,
								  double  lambda,
								  double *phi_Q, double *phi_U, double *phi_V,
								  double *psi_Q, double *psi_U, double *psi_V);
RH_NODISCARD rh_status RLKZeeman(RHState *rh, RLK_Line *rlk);
double                 RLKLande(RHState *rh, RLK_level *level);
void                   initRLK(RLK_Line *rlk);
RH_NODISCARD rh_status getJK_K(RHState *rh, char c, double *K);
void                   getUnsoldcross(RHState *rh, RLK_Line *rlk);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- readKuruczLines.c ------- */

rh_status readKuruczLines(RHState *rh)
{
	const char   routineName[] = "readKuruczLines";
	const double C             = 2.0 * PI * (Q_ELECTRON / EPSILON_0) *
					 (Q_ELECTRON / M_ELECTRON) / CLIGHT;

	char  *filename, labeli[KURUCZ_RECORD_LABEL + 1], labelj[KURUCZ_RECORD_LABEL + 1];
	bool_t swap_levels, determined, useBarklem;
	int    Nline, iso_dl, Li, Lj, tmp, nlist, nrec;
	double lambda0, Ji, Jj, Grad, GStark, GvdWaals,
		Ei, Ej, gf, lambda_air;
	RLK_Line            *rlk;
	const Barklemstruct *bs_SP, *bs_PD, *bs_DF;
	const KuruczRaw     *raw = &rh->model->files.kurucz;
	const KuruczFile    *kfile;
	const KuruczRecord  *rec;
	rh_status            status;

	/* --- Without a list file (KURUCZ_DATA = none) there are no lines;
		   the list of the options names the line-list files (Q-72) -- */

	if (!rh->options->kurucz.named) return RH_OK;

	/* --- The tables for Barklem collisional broadening, read by the
		   program: a named list needs all three (also an empty one,
		   as it always did) -- ----------------------------------- */

	RH_TRY(getBarklemTable(rh, SP, routineName, &bs_SP));
	RH_TRY(getBarklemTable(rh, PD, routineName, &bs_PD));
	RH_TRY(getBarklemTable(rh, DF, routineName, &bs_DF));

	labeli[KURUCZ_RECORD_LABEL] = '\0';
	labelj[KURUCZ_RECORD_LABEL] = '\0';

	/* --- Go through each of the linelist files of the list -- ------- */

	for (nlist = 0; nlist < rh->options->kurucz.count; nlist++) {
		filename = rh->options->kurucz.file[nlist];

		/* --- The records of this file, as the program read them
			   (rhReadData). Named and not there: this is where the
			   file is first needed --                    -------------- */

		kfile = (nlist < raw->Nfile) ? &raw->file[nlist] : NULL;
		if (kfile == NULL || !kfile->present) {
			status = Fail(rh, RH_E_DATA, routineName, "Unable to open input file %s", filename);
			goto failed;
		}
		Nline = kfile->N;

		if (rh->model->Nrlk == 0) rh->model->rlk_lines = NULL;
		RH_TRY_GOTO(status, failed, RH_REALLOC(rh, rh->model->rlk_lines, (size_t) Nline + rh->model->Nrlk));

		/* --- The lines of the file --                    -------------- */

		rlk = rh->model->rlk_lines + rh->model->Nrlk;
		for (nrec = 0; nrec < Nline; nrec++) {
			rec = &kfile->record[nrec];

			initRLK(rlk);

			lambda_air = rec->lambda_air;
			gf         = rec->gf;

			/* --- Ionization stage and periodic table index -- --------- */

			rlk->pt_index = rec->pt_index;
			rlk->stage    = rec->stage;

			Ei = rec->Ei * (HPLANCK * CLIGHT) / CM_TO_M;
			Ej = rec->Ej * (HPLANCK * CLIGHT) / CM_TO_M;

			/* --- Beware: the Kurucz linelist has upper and lower levels
				   of a transition in random order. Therefore, we have to
				   check for the lowest energy of the two and use that as
				   lower level --                            -------------- */

			if (Ej < Ei) {
				swap_levels    = TRUE;
				rlk->level_i.E = Ej;
				rlk->level_j.E = Ei;
				snprintf(labeli, KURUCZ_RECORD_LABEL + 1, "%s", rec->labelj);
				snprintf(labelj, KURUCZ_RECORD_LABEL + 1, "%s", rec->labeli);
			} else {
				swap_levels    = FALSE;
				rlk->level_i.E = Ei;
				rlk->level_j.E = Ej;
				snprintf(labeli, KURUCZ_RECORD_LABEL + 1, "%s", rec->labeli);
				snprintf(labelj, KURUCZ_RECORD_LABEL + 1, "%s", rec->labelj);
			}

			Ji = rec->Ji;
			Jj = rec->Jj;
			if (swap_levels) SWAPDOUBLE(Ji, Jj);

			rlk->level_i.J = Ji;
			rlk->level_i.g = 2 * Ji + 1;
			rlk->level_j.J = Jj;
			rlk->level_j.g = 2 * Jj + 1;

			if (USE_TABULATED_WAVELENGTH) {

				/* --- In this case use tabulated wavelength and adjust
					   upper-level energy --                 -------------- */

				air_to_vacuum(1, &lambda_air, &lambda0);
				lambda0 *= NM_TO_M;
				rlk->level_j.E = rlk->level_i.E + (HPLANCK * CLIGHT) / lambda0;
			} else {
				/* --- Else use energy levels to calculate lambda0 -- ----- */

				lambda0 = (HPLANCK * CLIGHT) / (rlk->level_j.E - rlk->level_i.E);
			}
			rlk->Aji = C / SQ(lambda0) * POW10(gf) / rlk->level_j.g;
			rlk->Bji = CUBE(lambda0) / (2.0 * HPLANCK * CLIGHT) * rlk->Aji;
			rlk->Bij = (rlk->level_j.g / rlk->level_i.g) * rlk->Bji;

			/* --- Store in nm --                          -------------- */

			rlk->lambda0 = lambda0 / NM_TO_M;

			/* --- Get quantum numbers for angular momentum and spin -- - */

			status = RLKdet_level(rh, labeli, &rlk->level_i, &determined);
			if (status == RH_OK && determined)
				status = RLKdet_level(rh, labelj, &rlk->level_j, &determined);
			if (status != RH_OK) goto failed;
			rlk->polarizable = (rh->model->grid_polarized && determined);

			/* --- Same rule as zeemanPolarizable() for the atomic
				   lines: no Zeeman components with a strength for
				   J = 0 -> 0 or |dJ| > 1 (B-108). The line is then
				   unpolarized. --                       -------------- */

			if (rlk->polarizable &&
				!zeemanJAllowed(rlk->level_i.J, rlk->level_j.J)) {
				rlk->polarizable = FALSE;
				Warning(rh, routineName,
						"Kurucz line of element %d, stage %d, at %.4f nm "
						"(J = %.1f -> %.1f) has no Zeeman components: "
						"treated as unpolarized\n",
						rlk->pt_index, rlk->stage, rlk->lambda0,
						rlk->level_i.J, rlk->level_j.J);
			}

			/* --- Line broadening --                      -------------- */

			Grad     = rec->Grad;
			GStark   = rec->GStark;
			GvdWaals = rec->GvdWaals;

			if (GStark != 0.0)
				rlk->GStark = POW10(GStark) * CUBE(CM_TO_M);
			else
				rlk->GStark = 0.0;

			if (GvdWaals != 0.0) {
				if (GvdWaals < 20.0) // JdlCR: If larger than 20, we are providing sigma.alpha
					rlk->GvdWaals = POW10(GvdWaals) * CUBE(CM_TO_M);
				else { // User provided Barklem cross sections, integer part is sigma and decimal part is alpha
					tmp        = (int) GvdWaals;
					rlk->cross = (double) tmp;   // integer part
					rlk->alpha = GvdWaals - tmp; // decimal part
				}
			} else
				rlk->GvdWaals = 0.0;

			/* --- If possible use Barklem formalism --    -------------- */

			useBarklem = FALSE;
			if (determined &&
				rlk->level_i.cpl == LS_COUPLING &&
				rlk->level_j.cpl == LS_COUPLING) {

				/* --- JdlCR: changed to lower "l" value, the search will
				   fail if "l" is not provided as both will be zero --- */

				Li = rlk->level_i.l;
				Lj = rlk->level_j.l;

				if ((Li == S_ORBIT && Lj == P_ORBIT) ||
					(Li == P_ORBIT && Lj == S_ORBIT)) {
					useBarklem = getBarklemcross(rh, bs_SP, rlk);
				} else if ((Li == P_ORBIT && Lj == D_ORBIT) ||
						   (Li == D_ORBIT && Lj == P_ORBIT)) {
					useBarklem = getBarklemcross(rh, bs_PD, rlk);
				} else if ((Li == D_ORBIT && Lj == F_ORBIT) ||
						   (Li == F_ORBIT && Lj == D_ORBIT)) {
					useBarklem = getBarklemcross(rh, bs_DF, rlk);
				}
			}
			/* --- Else use good old Unsoeld --            -------------- */

			if (!useBarklem) {
				getUnsoldcross(rh, rlk);

				/* --- B-107: a given sigma.alpha (field >= 20) is used
				   only by the Barklem branch, and Unsoeld sets no
				   broadening (vdwaals = KURUCZ) above its range: the
				   line has no van der Waals broadening, GvdWaals = 0
				   (initRLK). --- */

				if (rlk->vdwaals == KURUCZ && GvdWaals >= 20.0) {
					Warning(rh, routineName,
							"Kurucz line %s stage %d (0 = neutral) %.4f nm (vacuum):"
							" van der Waals broadening is zero (sigma.alpha"
							" given, but no Barklem or Unsoeld cross section"
							" applies: level above the ionization limit or"
							" stage out of range)\n",
							rh->model->elements[rlk->pt_index - 1].ID,
							rlk->stage, rlk->lambda0);
				}
			}
			/* --- Radiative broadening --                 -------------- */

			if (Grad != 0.0) {
				rlk->Grad = POW10(Grad);
			} else {

				/* --- Just take the Einstein Aji value--    -------------- */

				rlk->Grad = rlk->Aji;
			}
			/* --- Isotope and hyperfine fractions and slpittings -- ---- */

			rlk->isotope        = rec->isotope;
			rlk->isotope_frac   = POW10(rec->isotope_frac);
			rlk->hyperfine_frac = POW10(rec->hyperfine_frac);
			rlk->level_i.hfs    = ((double) rec->hfs_i) * MILLI * KBOLTZMANN;
			rlk->level_j.hfs    = ((double) rec->hfs_j) * MILLI * KBOLTZMANN;

			/* --- Effective Lande factors --              -------------- */

			rlk->level_i.gL = rec->gL_i * MILLI;
			rlk->level_j.gL = rec->gL_j * MILLI;
			if (swap_levels) {
				SWAPDOUBLE(rlk->level_i.hfs, rlk->level_j.hfs);
				SWAPDOUBLE(rlk->level_i.gL, rlk->level_j.gL);
			}

			iso_dl      = 0;
			rlk->iso_dl = iso_dl * MILLI * ANGSTROM_TO_NM;

			rlk++;
		}

		/* --- The line of the list file, as it was read: its own
			   newline ends the message, as it always did. A client
			   that fills the list itself may leave line NULL -- -- */

		Message(rh, "Read %d Kurucz lines from file %s\n", Nline,
				(rh->options->kurucz.line != NULL && rh->options->kurucz.line[nlist] != NULL)
					? rh->options->kurucz.line[nlist]
					: filename);
		rh->model->Nrlk += Nline;
	}

	/* --- The lines are built: the records are not needed again (the
		   lines are read once per model, rlk_read) -- ------------- */

	freeKuruczRaw(rh);
	return RH_OK;

	/* --- After a failure --                              -------------- */

failed:
	return status;
}
/* ------- end ---------------------------- readKuruczLines.c ------- */

/* ------- begin -------------------------- readKurucz.c ------------- */

rh_status readKurucz(RHState *rh)
{
	register int n;

	RLK_Line *rlk;
	Element  *element;

	/* --- The Kurucz lines of the model (Q-85 a3: a step of the model
		   build, after the abundances and the grid flags, no longer the
		   first Background()): read from the files, sorted by wavelength,
		   and the Zeeman multiplets of the polarizable lines that
		   rlk_opacity uses (the lines of an element and stage with
		   abundance and a stage above them), made once, with what they
		   depend on: the levels. Once per model -- ---------------- */

	if (rh->model->kurucz.rlk_read) return RH_OK;
	rh->model->Nrlk = 0;
	RH_TRY(readKuruczLines(rh));
	if (rh->model->Nrlk > 0) qsort(rh->model->rlk_lines, rh->model->Nrlk, sizeof(RLK_Line), rlk_ascend);

	for (n = 0; n < rh->model->Nrlk; n++) {
		rlk     = &rh->model->rlk_lines[n];
		element = &rh->model->elements[rlk->pt_index - 1];

		/* --- Same condition as in rlk_opacity --       -------------- */

		if (!((rlk->stage < element->Nstage - 1) && element->abundance_set)) continue;
		if (rlk->polarizable && rlk->zm == NULL) RH_TRY(RLKZeeman(rh, rlk));
	}
	rh->model->kurucz.rlk_read = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- readKurucz.c ------------- */

/* ------- begin -------------------------- rlk_ascend.c ------------ */

int rlk_ascend(const void *v1, const void *v2)
{
	double lambda1 = ((RLK_Line *) v1)->lambda0,
		   lambda2 = ((RLK_Line *) v2)->lambda0;

	/* --- Used for sorting transitions by wavelength -- -------------- */

	if (lambda1 < lambda2)
		return -1;
	else if (lambda1 > lambda2)
		return 1;
	else
		return 0;
}
/* ------- end ---------------------------- rlk_ascend.c ------------ */

/* ------- begin -------------------------- rlk_locate.c ------------ */

void rlk_locate(int N, RLK_Line *lines, double lambda, int *low)
{
	int high, index, increment;

	/* --- Locate position wavelength lambda in Kurucz line list. Assume
		   that lines have been sorted in order of ascending wavelength */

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
/* ------- end ---------------------------- rlk_locate.c ------------ */

/* ------- begin -------------------------- rlk_prepare.c ---------- */

rh_status rlk_prepare(RHState *rh)
{
	register int k, n;

	bool_t    hunt, unsold = FALSE;
	int       Nelem = rh->model->Nelem;
	double    vtherm;
	Element  *element;
	RLK_Line *rlk;

	/* --- Do all the one-time work that rlk_opacity needs, so that it
		   only reads shared data and can be called from several
		   threads at once: LTE populations, Zeeman multiplets, and
		   per-point tables that do not depend on wavelength. Tables
		   are only allocated for the (element, stage) combinations
		   that occur in the line list. --              -------------- */

	rh->solver->background.rlk_tab.lnU    = NULL;
	rh->solver->background.rlk_tab.vbroad = NULL;
	rh->solver->background.rlk_tab.T03    = NULL;
	RH_TRY(RH_CALLOC(rh, rh->solver->background.rlk_tab.lnU, Nelem));
	RH_TRY(RH_CALLOC(rh, rh->solver->background.rlk_tab.vbroad, Nelem));

	for (n = 0; n < rh->model->Nrlk; n++) {
		rlk     = &rh->model->rlk_lines[n];
		element = &rh->model->elements[rlk->pt_index - 1];

		/* --- Same condition as in rlk_opacity --       -------------- */

		if (!((rlk->stage < element->Nstage - 1) && element->abundance_set))
			continue;

		if (elementState(rh, element)->n == NULL || elementState(rh, element)->n_generation != rh->atmos->generation) {

			/* --- Made per atmosphere (Q-65): again for a later one -- */

			if (elementState(rh, element)->n != NULL) freeMatrix(rh, (void **) elementState(rh, element)->n);
			RH_TRY(allocMatrixDouble(rh, element->Nstage, rh->atmos->Nspace, &elementState(rh, element)->n));
			elementState(rh, element)->n_generation = rh->atmos->generation;
			RH_TRY(LTEpops_elem(rh, element));
		}
		if (rh->solver->background.rlk_tab.lnU[rlk->pt_index - 1] == NULL)
			RH_TRY(RH_CALLOC(rh, rh->solver->background.rlk_tab.lnU[rlk->pt_index - 1], element->Nstage));

		if (rh->solver->background.rlk_tab.lnU[rlk->pt_index - 1][rlk->stage] == NULL) {
			double *pf = NULL;

			RH_TRY(RH_MALLOC(rh, pf, rh->atmos->Nspace));
			Linear(rh->model->Npf, rh->model->Tpf, element->pf[rlk->stage],
				   rh->atmos->Nspace, rh->atmos->T, pf, hunt = TRUE);
			rh->solver->background.rlk_tab.lnU[rlk->pt_index - 1][rlk->stage] = pf;
		}
		if (rh->solver->background.rlk_tab.vbroad[rlk->pt_index - 1] == NULL) {
			double *vb = NULL;

			RH_TRY(RH_MALLOC(rh, vb, rh->atmos->Nspace));

			vtherm = 2.0 * KBOLTZMANN / (AMU * element->weight);
			for (k = 0; k < rh->atmos->Nspace; k++)
				vb[k] = sqrt(vtherm * rh->atmos->T[k] + SQ(rh->atmos->vturb[k]));
			rh->solver->background.rlk_tab.vbroad[rlk->pt_index - 1] = vb;
		}
		if (rlk->Grad && rlk->vdwaals == UNSOLD) unsold = TRUE;
	}
	if (unsold) {
		RH_TRY(RH_MALLOC(rh, rh->solver->background.rlk_tab.T03, rh->atmos->Nspace));
		for (k = 0; k < rh->atmos->Nspace; k++)
			rh->solver->background.rlk_tab.T03[k] = pow(rh->atmos->T[k], 0.3);
	}
	return RH_OK;
}
/* ------- end ---------------------------- rlk_prepare.c ---------- */

/* ------- begin -------------------------- rlk_cleanup.c ---------- */

void rlk_cleanup(RHState *rh)
{
	register int n, i;

	/* --- Free the tables allocated in rlk_prepare. Lines were only
		   given entries for stages below the highest one, so the
		   Nstage of each element bounds the scan. --  -------------- */

	if (rh->solver->background.rlk_tab.lnU != NULL) {
		for (n = 0; n < rh->model->Nelem; n++) {
			if (rh->solver->background.rlk_tab.lnU[n] != NULL) {
				for (i = 0; i < rh->model->elements[n].Nstage; i++)
					free(rh->solver->background.rlk_tab.lnU[n][i]);
				free(rh->solver->background.rlk_tab.lnU[n]);
			}
		}
		free(rh->solver->background.rlk_tab.lnU);
	}
	if (rh->solver->background.rlk_tab.vbroad != NULL) {
		for (n = 0; n < rh->model->Nelem; n++) free(rh->solver->background.rlk_tab.vbroad[n]);
		free(rh->solver->background.rlk_tab.vbroad);
	}
	free(rh->solver->background.rlk_tab.T03);

	rh->solver->background.rlk_tab.lnU    = NULL;
	rh->solver->background.rlk_tab.vbroad = NULL;
	rh->solver->background.rlk_tab.T03    = NULL;
}
/* ------- end ---------------------------- rlk_cleanup.c ---------- */

/* ------- begin -------------------------- RLKProfile.c ------------ */

/* --- The profile quantities of one line at one depth that do not depend
	   on the ray (P-15): the damping parameter, the Zeeman sums of the
	   Voigt and Faraday-Voigt functions, and the normalization sv. For a
	   line that is not polarizable, or has no radiation damping (a
	   Gaussian), only the profile phi (including sv) is set and pol is
	   FALSE. Otherwise (pol) the profile of the ray is
		   phi   = (pd * sin2_gamma + 0.5 * ps) * sv
		   phi_Q = sign * pd * sin2_gamma * cos_2chi * sv
		   phi_U =        pd * sin2_gamma * sin_2chi * sv
		   phi_V = sign * 0.5 * pa * cos_gamma * sv
	   and psi_Q, psi_U, psi_V likewise with qd and qa (magneto-optical
	   only). vdop is the velocity projection (towards the observer
	   positive) of a moving atmosphere, ignored if it is static. -- -- */

typedef struct {
	bool_t pol;
	double phi, sv, ps, pd, pa, qd, qa;
} RLKPoint;

static void rlk_point(RHState *rh, const RLK_Line *rlk, int k, double lambda, double vdop,
					  RLKPoint *pt)
{
	register int nz;

	double v, phi_sm, phi_sp, phi_pi, psi_sm, psi_sp, psi_pi, adamp,
		vB, H, F, sv, phi, vbroad, GvdW, *np, psi_sigma;

	vbroad = rh->solver->background.rlk_tab.vbroad[rlk->pt_index - 1][k];

	v = (lambda / rlk->lambda0 - 1.0) * CLIGHT / vbroad;
	if (rh->atmos->moving) v += vdop / vbroad;
	sv      = 1.0 / (SQRTPI * vbroad);
	pt->sv  = sv;
	pt->pol = FALSE;

	if (rlk->Grad) {
		switch (rlk->vdwaals) {
		case UNSOLD:
			GvdW = rlk->cross * rh->solver->background.rlk_tab.T03[k];
			break;

		case BARKLEM:
			GvdW = rlk->cross * pow(rh->atmos->T[k], (1.0 - rlk->alpha) / 2.0);
			break;

		default:
			GvdW = rlk->GvdWaals;
			break;
		}
		np    = atomState(rh, rh->model->H)->n[rh->model->H->Nlevel - 1];
		adamp = (rlk->Grad + rlk->GStark * rh->atmos->ne[k] +
				 GvdW * (rh->atmos->nHtot[k] - np[k])) *
				(rlk->lambda0 * NM_TO_M) / (4.0 * PI * vbroad);
	} else {
		phi     = (fabs(v) <= MAX_GAUSS_DOPPLER) ? exp(-v * v) : 0.0;
		pt->phi = phi * sv;
		return;
	}

	if (rlk->polarizable) {
		vB = (LARMOR * rlk->lambda0) * rh->atmos->B[k] / vbroad;

		phi_sm = phi_pi = phi_sp = 0.0;
		psi_sm = psi_pi = psi_sp = 0.0;

		for (nz = 0; nz < rlk->zm->Ncomponent; nz++) {
			H = Voigt(adamp, v - rlk->zm->shift[nz] * vB, &F);

			switch (rlk->zm->q[nz]) {
			case -1:
				phi_sm += rlk->zm->strength[nz] * H;
				psi_sm += rlk->zm->strength[nz] * F;
				break;
			case 0:
				phi_pi += rlk->zm->strength[nz] * H;
				psi_pi += rlk->zm->strength[nz] * F;
				break;
			case 1:
				phi_sp += rlk->zm->strength[nz] * H;
				psi_sp += rlk->zm->strength[nz] * F;
			}
		}
		pt->pol = TRUE;
		pt->ps  = phi_sp + phi_sm;
		pt->pd  = 0.5 * phi_pi - 0.25 * pt->ps;
		pt->pa  = phi_sp - phi_sm;

		if (rh->options->input.magneto_optical) {
			psi_sigma = psi_sp + psi_sm;
			pt->qd    = 0.5 * psi_pi - 0.25 * psi_sigma;
			pt->qa    = psi_sp - psi_sm;
		}
	} else
		pt->phi = Voigt(adamp, v, NULL) * sv;
}

double RLKProfile(RHState *rh, RLK_Line *rlk, int k, int mu, bool_t to_obs,
				  double  lambda,
				  double *phi_Q, double *phi_U, double *phi_V,
				  double *psi_Q, double *psi_U, double *psi_V)
{
	double   vdop = 0.0, sign, sin2_gamma, phi;
	RLKPoint pt;

	/* --- Returns the normalized profile for a Kurucz line
		   and calculates the Stokes profile components if necessary -- */

	if (rh->atmos->moving) {
		vdop = rh->ops->vproject(rh, k, mu);
		if (!to_obs) vdop = -vdop;
	}
	rlk_point(rh, rlk, k, lambda, vdop, &pt);
	if (!pt.pol) return pt.phi;

	sin2_gamma = 1.0 - SQ(rh->solver->cos_gamma[mu][k]);
	sign       = (to_obs) ? 1.0 : -1.0;

	phi = (pt.pd * sin2_gamma + 0.5 * pt.ps) * pt.sv;

	*phi_Q = sign * pt.pd * sin2_gamma * rh->solver->cos_2chi[mu][k] * pt.sv;
	*phi_U = pt.pd * sin2_gamma * rh->solver->sin_2chi[mu][k] * pt.sv;
	*phi_V = sign * 0.5 * pt.pa * rh->solver->cos_gamma[mu][k] * pt.sv;

	if (rh->options->input.magneto_optical) {
		*psi_Q = sign * pt.qd * sin2_gamma * rh->solver->cos_2chi[mu][k] * pt.sv;
		*psi_U = pt.qd * sin2_gamma * rh->solver->sin_2chi[mu][k] * pt.sv;
		*psi_V = sign * 0.5 * pt.qa * rh->solver->cos_gamma[mu][k] * pt.sv;
	}
	return phi;
}
/* ------- end ---------------------------- RLKProfile.c ------------ */

/* ------- begin -------------------------- rlk_opacity.c ----------- */

/* --- The window tests of rlk_opacity and rlk_flags (Q-98 stage A).
	   They are shared so that the flag-only pre-pass cannot drift from
	   the computation. Both depend on the wavelength alone. -- ------ */

/* --- Locate the lines Nblue..Nred that can reach lambda. Returns FALSE
	   if lambda is outside the line list (dlamb_char is returned
	   either way). --                                 -------------- */

static bool_t rlk_window(RHState *rh, double lambda, double *dlamb_char, int *Nblue, int *Nred)
{
	int Nwhite = 0;

	*dlamb_char = lambda * Q_WING * (rh->model->vmicro_char / CLIGHT);
	if (lambda < rh->model->rlk_lines[0].lambda0 - *dlamb_char ||
		lambda > rh->model->rlk_lines[rh->model->Nrlk - 1].lambda0 + *dlamb_char) {
		return FALSE;
	}
	rlk_locate(rh->model->Nrlk, rh->model->rlk_lines, lambda, &Nwhite);
	*Nblue = Nwhite;
	while (rh->model->rlk_lines[*Nblue].lambda0 + *dlamb_char > lambda &&
		   *Nblue > 0) (*Nblue)--;
	*Nred = Nwhite;
	while (rh->model->rlk_lines[*Nred].lambda0 - *dlamb_char < lambda &&
		   *Nred < rh->model->Nrlk - 1) (*Nred)++;
	return TRUE;
}

/* --- Does this line (already inside the window) contribute? -- ---- */

static bool_t rlk_contributes(RHState *rh, const RLK_Line *rlk, double lambda)
{
	double      dlamb_wing;
	Element    *element = &rh->model->elements[rlk->pt_index - 1];
	Atom       *metal;
	AtomicLine *line;
	int         kr;

	/* --- Check whether partition function is present for this stage,
		   and if abundance is set --                  -------------- */

	if (!((rlk->stage < element->Nstage - 1) && element->abundance_set)) return FALSE;

	if ((metal = element->model) != NULL) {

		/* --- If an explicit atomic model is present check that we do
			   not already account for this line in this way -- ----- */

		for (kr = 0; kr < metal->Nline; kr++) {
			line       = metal->line + kr;
			dlamb_wing = line->lambda0 * line->qwing *
						 (rh->model->vmicro_char / CLIGHT);
			if (fabs(lambda - line->lambda0) <= dlamb_wing &&
				metal->stage[line->i] == rlk->stage) {
				return FALSE;
			}
		}
	}
	return TRUE;
}

/* --- Flag-only version of rlk_opacity: the flags it would return at
	   this wavelength, with no profile work. --         -------------- */

flags rlk_flags(RHState *rh, double lambda)
{
	flags  backgrflags;
	double dlamb_char;
	int    n, Nblue = 0, Nred = 0;

	backgrflags.hasline     = FALSE;
	backgrflags.ispolarized = FALSE;

	if (!rlk_window(rh, lambda, &dlamb_char, &Nblue, &Nred)) return backgrflags;

	for (n = Nblue; n <= Nred; n++) {
		const RLK_Line *rlk = &rh->model->rlk_lines[n];
		if (fabs(rlk->lambda0 - lambda) <= dlamb_char && rlk_contributes(rh, rlk, lambda)) {
			backgrflags.hasline = TRUE;
			if (rlk->polarizable) backgrflags.ispolarized = TRUE;
		}
	}
	return backgrflags;
}

flags rlk_opacity(RHState *rh, double lambda, int nspect, int mu, bool_t to_obs,
				  double *chi, double *eta, double *scatt, double *chip)
{
	register int k, n;

	bool_t  contributes;
	int     Nblue = 0, Nred = 0, NrecStokes;
	double *pf, dlamb_char, hc_la, ni_gi, nj_gj, kT,
		Bijhc_4PI, twohnu3_c2, hc, fourPI, hc_4PI,
		*eta_Q = NULL, *eta_U = NULL, *eta_V = NULL, eta_l,
		*chi_Q = NULL, *chi_U = NULL, *chi_V = NULL, chi_l,
		*chip_Q = NULL, *chip_U = NULL, *chip_V = NULL,
		phi, phi_Q = 0.0, phi_U = 0.0, phi_V = 0.0, psi_Q = 0.0, psi_U = 0.0, psi_V = 0.0,
		epsilon, C, C2_atom, C2_ion, C3 = 0.0, dE = 0.0, x = 0.0;
	Element  *element;
	RLK_Line *rlk;
	flags     backgrflags;

	(void) nspect;

	/* --- Calculate the LTE opacity at wavelength lambda due to atomic
		   transitions stored in atmos.rlk_lines --      -------------- */

	backgrflags.hasline     = FALSE;
	backgrflags.ispolarized = FALSE;

	/* --- If wavelength outside our list return without calculation -- */

	if (!rlk_window(rh, lambda, &dlamb_char, &Nblue, &Nred)) return backgrflags;

	hc     = HPLANCK * CLIGHT;
	fourPI = 4.0 * PI;
	hc_4PI = hc / fourPI;

	if (rh->options->input.rlkscatter) {
		C = 2 * PI * (Q_ELECTRON / EPSILON_0) *
			(Q_ELECTRON / M_ELECTRON) / CLIGHT;
		C2_atom = 2.15E-6;
		C2_ion  = 3.96E-6;
	}

	/* --- (Nblue, Nred: the lines that can reach lambda, from
		   rlk_window above) --                         -------------- */

	/* --- Initialize the contribution for this wavelength and angle -- */

	if (Nred >= Nblue) {
		if (rh->atmos->Stokes) {
			NrecStokes = 4;

			/* --- Use pointers to sub-arrays for Q, U, and V -- ---------- */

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
		if (rh->options->input.rlkscatter) {
			for (k = 0; k < rh->atmos->Nspace; k++) scatt[k] = 0.0;
		}
	}
	/* --- Add opacities from lines at this wavelength -- ------------- */

	for (n = Nblue; n <= Nred; n++) {
		rlk = &rh->model->rlk_lines[n];
		if (fabs(rlk->lambda0 - lambda) <= dlamb_char) {
			element     = &rh->model->elements[rlk->pt_index - 1];
			contributes = rlk_contributes(rh, rlk, lambda);

			/* --- Get opacity from line --                  -------------- */

			if (contributes) {
				hc_la     = (HPLANCK * CLIGHT) / (rlk->lambda0 * NM_TO_M);
				Bijhc_4PI = hc_4PI * rlk->Bij * rlk->isotope_frac *
							rlk->hyperfine_frac * rlk->level_i.g;
				twohnu3_c2 = rlk->Aji / rlk->Bji;

				if (rh->options->input.rlkscatter) {
					if (rlk->stage == 0) {
						x  = 0.68;
						C3 = C / (C2_atom * SQ(rlk->lambda0 * NM_TO_M));
					} else {
						x  = 0.0;
						C3 = C / (C2_ion * SQ(rlk->lambda0 * NM_TO_M));
					}

					dE = rlk->level_j.E - rlk->level_i.E;
				}
				/* --- Set flag that line is present at this wavelength -- -- */

				backgrflags.hasline = TRUE;
				if (rlk->polarizable) {
					backgrflags.ispolarized = TRUE;
				}

				/* --- Tables set up in rlk_prepare --   -------------- */

				pf = rh->solver->background.rlk_tab.lnU[rlk->pt_index - 1][rlk->stage];

				for (k = 0; k < rh->atmos->Nspace; k++) {
					phi = RLKProfile(rh, rlk, k, mu, to_obs, lambda,
									 &phi_Q, &phi_U, &phi_V,
									 &psi_Q, &psi_U, &psi_V);

					if (phi) {
						kT    = 1.0 / (KBOLTZMANN * rh->atmos->T[k]);
						ni_gi = elementState(rh, element)->n[rlk->stage][k] *
								exp(-rlk->level_i.E * kT - pf[k]);
						nj_gj = ni_gi * exp(-hc_la * kT);

						chi_l = Bijhc_4PI * (ni_gi - nj_gj);
						eta_l = Bijhc_4PI * twohnu3_c2 * nj_gj;

						if (rh->options->input.rlkscatter) {
							epsilon = 1.0 / (1.0 + C3 * pow(rh->atmos->T[k], 1.5) /
													   (rh->atmos->ne[k] *
														pow(KBOLTZMANN * rh->atmos->T[k] / dE, 1 + x)));

							scatt[k] += (1.0 - epsilon) * chi_l * phi;
							chi_l *= epsilon;
							eta_l *= epsilon;
						}

						chi[k] += chi_l * phi;
						eta[k] += eta_l * phi;

						if (rlk->zm != NULL && rlk->Grad) {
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

	return backgrflags;
}

/* --- P-15: the Kurucz-line opacity of a static atmosphere with Stokes
	   parameters, in two steps. The profile, the populations and the
	   scattering weight of a line at a depth depend on the wavelength
	   and not on the ray: rlk_sums adds them, once per wavelength, into
	   the depth arrays of RLKSums (the sums of the profile terms of
	   section 2 of the P-15 plan, with the line's weights), and rlk_ray
	   makes chi, eta, scatt and chip of one ray and direction from them
	   with the geometry factors, with no Voigt function. Lines with
	   polarizable && Grad go to the arrays D, S, A (and P, magneto-
	   optical), all others (unpolarized lines, Gaussian lines) to U.
	   rlk_sums allocates nothing: s is the worker's. -- ------------- */

void rlk_sums_bind(RLKSums *s, double *block, int Nspace)
{
	double **p[RLK_SUMS_N] = {&s->cU, &s->eU, &s->cD, &s->eD, &s->cS, &s->eS, &s->cA,
							  &s->eA, &s->pD, &s->pA, &s->sU, &s->sD, &s->sS};
	int      i;

	s->block = block;
	for (i = 0; i < RLK_SUMS_N; i++) *p[i] = block + (size_t) i * Nspace;
}

flags rlk_sums(RHState *rh, double lambda, RLKSums *s)
{
	register int k, n;

	bool_t  contributes, mo = rh->options->input.magneto_optical;
	bool_t  rlkscatter = rh->options->input.rlkscatter;
	int     Nblue = 0, Nred = 0, Nspace = rh->atmos->Nspace;
	double *pf, dlamb_char, hc_la, ni_gi, nj_gj, kT,
		Bijhc_4PI, twohnu3_c2, hc, fourPI, hc_4PI, chi_l, eta_l, wsc, w, we,
		epsilon, C = 0.0, C2_atom = 0.0, C2_ion = 0.0, C3 = 0.0, dE = 0.0, x = 0.0;
	Element  *element;
	RLK_Line *rlk;
	RLKPoint  pt;
	flags     backgrflags;

	backgrflags.hasline     = FALSE;
	backgrflags.ispolarized = FALSE;
	s->lambda               = lambda;
	s->hasline              = FALSE;
	s->Npol = s->Nunpol = s->Nscat = 0;

	if (!rlk_window(rh, lambda, &dlamb_char, &Nblue, &Nred)) return backgrflags;

	hc     = HPLANCK * CLIGHT;
	fourPI = 4.0 * PI;
	hc_4PI = hc / fourPI;

	if (rlkscatter) {
		C = 2 * PI * (Q_ELECTRON / EPSILON_0) *
			(Q_ELECTRON / M_ELECTRON) / CLIGHT;
		C2_atom = 2.15E-6;
		C2_ion  = 3.96E-6;
	}
	for (k = 0; k < RLK_SUMS_N * Nspace; k++) s->block[k] = 0.0;

	for (n = Nblue; n <= Nred; n++) {
		rlk = &rh->model->rlk_lines[n];
		if (fabs(rlk->lambda0 - lambda) > dlamb_char) continue;
		element     = &rh->model->elements[rlk->pt_index - 1];
		contributes = rlk_contributes(rh, rlk, lambda);
		if (!contributes) continue;

		hc_la     = (HPLANCK * CLIGHT) / (rlk->lambda0 * NM_TO_M);
		Bijhc_4PI = hc_4PI * rlk->Bij * rlk->isotope_frac *
					rlk->hyperfine_frac * rlk->level_i.g;
		twohnu3_c2 = rlk->Aji / rlk->Bji;

		if (rlkscatter) {
			if (rlk->stage == 0) {
				x  = 0.68;
				C3 = C / (C2_atom * SQ(rlk->lambda0 * NM_TO_M));
			} else {
				x  = 0.0;
				C3 = C / (C2_ion * SQ(rlk->lambda0 * NM_TO_M));
			}
			dE = rlk->level_j.E - rlk->level_i.E;
			s->Nscat++;
		}
		backgrflags.hasline = TRUE;
		if (rlk->polarizable) backgrflags.ispolarized = TRUE;

		pf = rh->solver->background.rlk_tab.lnU[rlk->pt_index - 1][rlk->stage];
		if (rlk->polarizable && rlk->Grad)
			s->Npol++;
		else
			s->Nunpol++;

		for (k = 0; k < Nspace; k++) {
			rlk_point(rh, rlk, k, lambda, 0.0, &pt);

			/* --- (as in rlk_opacity, a line with a profile that is
				   exactly zero adds nothing) --              -------------- */

			if (!pt.pol && pt.phi == 0.0) continue;

			kT    = 1.0 / (KBOLTZMANN * rh->atmos->T[k]);
			ni_gi = elementState(rh, element)->n[rlk->stage][k] *
					exp(-rlk->level_i.E * kT - pf[k]);
			nj_gj = ni_gi * exp(-hc_la * kT);

			chi_l = Bijhc_4PI * (ni_gi - nj_gj);
			eta_l = Bijhc_4PI * twohnu3_c2 * nj_gj;

			/* --- the weight of the scattering part is taken before
				   the epsilon reduction --                   -------------- */

			wsc = 0.0;
			if (rlkscatter) {
				epsilon = 1.0 / (1.0 + C3 * pow(rh->atmos->T[k], 1.5) /
										   (rh->atmos->ne[k] *
											pow(KBOLTZMANN * rh->atmos->T[k] / dE, 1 + x)));
				wsc     = (1.0 - epsilon) * chi_l;
				chi_l *= epsilon;
				eta_l *= epsilon;
			}
			if (!pt.pol) {
				if (rlkscatter) s->sU[k] += wsc * pt.phi;
				s->cU[k] += chi_l * pt.phi;
				s->eU[k] += eta_l * pt.phi;
			} else {
				w  = chi_l * pt.sv;
				we = eta_l * pt.sv;
				if (rlkscatter) {
					wsc *= pt.sv;
					s->sD[k] += wsc * pt.pd;
					s->sS[k] += wsc * pt.ps;
				}
				s->cD[k] += w * pt.pd;
				s->cS[k] += w * pt.ps;
				s->cA[k] += w * pt.pa;
				s->eD[k] += we * pt.pd;
				s->eS[k] += we * pt.ps;
				s->eA[k] += we * pt.pa;
				if (mo) {
					s->pD[k] += w * pt.qd;
					s->pA[k] += w * pt.qa;
				}
			}
		}
	}
	s->hasline     = backgrflags.hasline;
	s->ispolarized = backgrflags.ispolarized;
	return backgrflags;
}

/* --- The outputs of rlk_opacity for one ray and direction, from the
	   sums of rlk_sums at the same wavelength: chi and eta (4 Nspace
	   with Stokes), scatt (rlkscatter) and chip (magneto-optical, 3
	   Nspace). Does nothing if no line contributed. -- -------------- */

void rlk_ray(RHState *rh, const RLKSums *s, int mu, bool_t to_obs,
			 double *chi, double *eta, double *scatt, double *chip)
{
	register int k;

	int     Nspace = rh->atmos->Nspace;
	bool_t  Stokes = rh->atmos->Stokes, mo = rh->options->input.magneto_optical;
	double  sign  = (to_obs) ? 1.0 : -1.0, s2g, cg, c2x, s2x, sg;
	double *chi_Q = NULL, *chi_U = NULL, *chi_V = NULL,
		   *eta_Q = NULL, *eta_U = NULL, *eta_V = NULL,
		   *chip_Q = NULL, *chip_U = NULL, *chip_V = NULL;

	if (!s->hasline) return;

	if (Stokes) {
		chi_Q = chi + Nspace;
		chi_U = chi + 2 * Nspace;
		chi_V = chi + 3 * Nspace;
		eta_Q = eta + Nspace;
		eta_U = eta + 2 * Nspace;
		eta_V = eta + 3 * Nspace;
		if (mo) {
			chip_Q = chip;
			chip_U = chip + Nspace;
			chip_V = chip + 2 * Nspace;
			for (k = 0; k < 3 * Nspace; k++) chip[k] = 0.0;
		}
		for (k = Nspace; k < 4 * Nspace; k++) {
			chi[k] = 0.0;
			eta[k] = 0.0;
		}
	}
	if (s->Npol == 0) {
		for (k = 0; k < Nspace; k++) {
			chi[k] = s->cU[k];
			eta[k] = s->eU[k];
		}
		if (rh->options->input.rlkscatter)
			for (k = 0; k < Nspace; k++) scatt[k] = s->sU[k];
		return;
	}
	for (k = 0; k < Nspace; k++) {
		cg  = rh->solver->cos_gamma[mu][k];
		s2g = 1.0 - SQ(cg);
		c2x = rh->solver->cos_2chi[mu][k];
		s2x = rh->solver->sin_2chi[mu][k];

		chi[k] = s->cU[k] + (s2g * s->cD[k] + 0.5 * s->cS[k]);
		eta[k] = s->eU[k] + (s2g * s->eD[k] + 0.5 * s->eS[k]);
		if (rh->options->input.rlkscatter)
			scatt[k] = s->sU[k] + (s2g * s->sD[k] + 0.5 * s->sS[k]);

		if (Stokes) {
			sg       = sign * s2g;
			chi_Q[k] = sg * c2x * s->cD[k];
			chi_U[k] = s2g * s2x * s->cD[k];
			chi_V[k] = sign * 0.5 * cg * s->cA[k];
			eta_Q[k] = sg * c2x * s->eD[k];
			eta_U[k] = s2g * s2x * s->eD[k];
			eta_V[k] = sign * 0.5 * cg * s->eA[k];
			if (mo) {
				chip_Q[k] = sg * c2x * s->pD[k];
				chip_U[k] = s2g * s2x * s->pD[k];
				chip_V[k] = sign * 0.5 * cg * s->pA[k];
			}
		}
	}
}
/* ------- end ---------------------------- rlk_opacity.c ----------- */

/* ------- begin -------------------------- RLKZeeman.c ------------- */

rh_status RLKZeeman(RHState *rh, RLK_Line *rlk)
{
	register int n;

	const char routineName[] = "RLKZeeman";
	double     Jl, Ju, Mu, Ml, norm[3], gLu, gLl, g_eff;

	ZeemanMultiplet *zm;

	/* --- Return a pointer to a ZeemanMultiplet structure with all the
		   components of a Zeeman split line. The strengths in the line
		   are normalized to unity for each of the three possible values
		   of q = [-1, 0, 1].

		   Convention:

			-- q = +1 corresponds to a redshifted \sigma profile
		   (zm->shift > 0). This redshifted profile has
			   right-handed circular polarization when the
			   magnetic field parallel to the line of sight and
			   points towards the observer.

			-- q = 0 corresponds to an unpolarized \pi profile

	   --                                            -------------- */

	Jl = rlk->level_i.J;
	Ju = rlk->level_j.J;
	if ((int) (Ju - Jl) < -1 || (int) (Ju - Jl) > 1) {
		return Fail(rh, RH_E_DATA, "RLKZeeman",
					"Kurucz line at %g nm: J changes from %g to %g, by more than 1",
					rlk->lambda0, Ju, Jl);
	}

	rlk->zm = (ZeemanMultiplet *) mallocOrAbort(sizeof(ZeemanMultiplet));
	initZeeman(rlk->zm);
	zm = rlk->zm;

	/* --- Count the number of components --           -------------- */

	zm->Ncomponent = 0;
	for (Ml = -Jl; Ml <= Jl; Ml++) {
		for (Mu = -Ju; Mu <= Ju; Mu++)
			if (fabs(Mu - Ml) <= 1.0) zm->Ncomponent++;
	}
	zm->q        = (int *) mallocOrAbort(zm->Ncomponent * sizeof(int));
	zm->strength = (double *) mallocOrAbort(zm->Ncomponent * sizeof(double));
	zm->shift    = (double *) mallocOrAbort(zm->Ncomponent * sizeof(double));

	for (n = 0; n < 3; n++) norm[n] = 0.0;
	g_eff = 0.0;

	/* --- Fill the structure and normalize the strengths -- -------- */

	gLl = RLKLande(rh, &rlk->level_i);
	gLu = RLKLande(rh, &rlk->level_j);

	n = 0;
	for (Ml = -Jl; Ml <= Jl; Ml++) {
		for (Mu = -Ju; Mu <= Ju; Mu++) {
			if (fabs(Mu - Ml) <= 1.0) {
				zm->q[n]        = (int) (Ml - Mu);
				zm->shift[n]    = gLl * Ml - gLu * Mu;
				zm->strength[n] = ZeemanStrength(rh, Ju, Mu, Jl, Ml);

				norm[zm->q[n] + 1] += zm->strength[n];
				if (zm->q[n] == 1) g_eff += zm->shift[n] * zm->strength[n];
				n++;
			}
		}
	}

	/* --- Invariant: readKuruczLines sets up only lines with components
		   of non-zero strength as polarizable (B-108) -- ------------ */

	RH_ASSERT(rh, norm[2] > 0.0, routineName,
			  "No Zeeman strength for q = +1 (J = %.1f -> %.1f)", Jl, Ju);
	for (n = 0; n < zm->Ncomponent; n++) {
		RH_ASSERT(rh, norm[zm->q[n] + 1] > 0.0, routineName,
				  "No Zeeman strength for q = %d (J = %.1f -> %.1f)",
				  zm->q[n], Jl, Ju);
		zm->strength[n] /= norm[zm->q[n] + 1];
	}

	g_eff /= norm[2];
	zm->g_eff = g_eff;
	return RH_OK;
}
/* ------- end ---------------------------- RLKZeeman.c ------------- */

/* ------- begin -------------------------- RLKdet_level.c ---------- */

#define LS_COUNT 2
#define JK_COUNT 6
#define JJ_COUNT 4

rh_status RLKdet_level(RHState *rh, char *label, RLK_level *level, bool_t *determined)
{
	const char routineName[] = "RLKdet_level";

	char **words, orbit[2], Lchar, L1char, lchar, Kchar, l1char, l2char;
	char   delims_i[] = "({[";
	char   delims_f[] = ")}]";
	char  *ptr_i, *ptr_f, *quanta_str;
	bool_t counterror;
	int    count, multiplicity, length, Nread, M1;

	/* --- Get spin and orbital quantum numbers from level labels --

	  For explicit LS_COUPLING, or JK_ and JJ_COUPLING provide labels with
	  explicit quantum numbers as follows (note the delimiters, no spaces).
	  In the Kurucz line list file (note J is always explicitly listed).

	  In keyword.input set RLK_EXPLICIT = TRUE
	  You CAN NOT mix explicit and non-explicit label modes!

	  See:  Landi degl'Innocenti & Landolfi 2004, pp 76-77
	  Note: the label HAS to be 10 characters long, and no other
			elements of the line in the .kur should be moved!!

		LS_COUPLING: [m,L]             Exmpl: '[2P]      ' --> S = 0.5, L = 1
		JK_COUPLING: (M1L1J1)lmK       Exmpl: '(6D4.5)f2K' --> S1 = 2.5, L1 = 2,
												 J1 = 4.5, l = 3, K = 3.5
		JJ_COUPLING: {j1l1j2l2}        Exmpl: '{1.5p2.5s}' --> j1 = 1.5,
												 l1 = 1, j2 = 2.5, l2 = 0

	  Example for the FeI 1565.2874 line (JK_COUPLING in upper level):

  1565.2874 -0.476 26.00   50377.905  5.0 s6D)4d f7D   56764.763  4.0 s6D9/4f[3]   8.44 -5.00 -7.70K94  0 0  0 0.000  0 0.000    0    0           1510 1542

	  becomes:

  1565.2874 -0.476 26.00   50377.905  5.0 [7D]         56764.763  4.0 (6D4.5)f2k   8.44 -5.00 -7.70K94  0 0  0 0.000  0 0.000    0    0           1510 1542

	   --                                                -------------- */

	if (!rh->options->input.RLK_explicit) {

		words = getWords(label, " ", &count);
		if (words[0]) {
			length = strlen(words[count - 1]);
			/* B-95: a last word shorter than two characters has no term to read */
			Nread = (length < 2) ? 0 : sscanf(words[count - 1] + length - 2, "%d%1s", &multiplicity, orbit);
			if (Nread != 2 || !isupper(orbit[0])) {
				free(words);
				*determined = FALSE;
				return RH_OK;
			}

			level->L = getOrbital(rh, orbit[0]);
			level->S = (multiplicity - 1) / 2.0;

			length = strlen(words[0]);
			Nread  = sscanf(words[0] + length - 1, "%1s", orbit);
			free(words);

			// --- JdlCR: also extract l --- //
			level->l = getOrbital(rh, toupper(orbit[0]));

			level->cpl  = LS_COUPLING;
			*determined = TRUE;
			return RH_OK;
		} else {
			free(words); /* B-72 */
			*determined = FALSE;
			return RH_OK;
		}
	} else {

		/* --- Check for presence of any of three allowed delimiters -- - */

		ptr_i = strpbrk(label, delims_i);
		ptr_f = strpbrk(label, delims_f);

		if (ptr_i == NULL || ptr_f == NULL) {
			if (ptr_i != NULL && ptr_f == NULL) {
				return Fail(rh, RH_E_DATA, routineName,
							" Malformed label: missing ending delimiter: %c, label: %s\n",
							delims_f[strchr(delims_i, ptr_i[0]) - delims_i], label);
			}
			if (ptr_i == NULL && ptr_f != NULL) {
				return Fail(rh, RH_E_DATA, routineName,
							" Malformed label: missing beginning delimiter: %c, label: %s\n",
							delims_i[strchr(delims_f, ptr_f[0]) - delims_f], label);
			}
			*determined = FALSE;
			return RH_OK;
		}
		if (ptr_i[0] != delims_i[strchr(delims_f, ptr_f[0]) - delims_f]) {

			/* --- When delimiters are not matching --       -------------- */

			return Fail(rh, RH_E_DATA, routineName,
						" Malformed label: mismatched delimiters: '%c %c', %s\n", ptr_i[0],
						ptr_f[0], label);
		}

		length     = ptr_f - ptr_i + 2;
		quanta_str = (char *) mallocOrAbort(length);
		strncpy(quanta_str, ptr_i, length - 1);
		quanta_str[length - 1] = '\0';

		counterror = FALSE;

		switch (ptr_i[0]) {
		case '[':
			if ((Nread = sscanf(quanta_str, "[%1d%1c]",
								&multiplicity, &Lchar)) != LS_COUNT)
				counterror = TRUE;
			else {
				level->S = (multiplicity - 1) / 2.0;
				level->L = getOrbital(rh, Lchar);

				level->cpl = LS_COUPLING;
			}
			break;

		case '(':
			if ((Nread = sscanf(label, "(%1d%1c%3lf)%1c%1d%1c",
								&M1, &L1char, &level->J1, &lchar,
								&multiplicity, &Kchar)) != JK_COUNT)
				counterror = TRUE;
			else {
				level->S1 = (M1 - 1) / 2.0;
				level->L1 = getOrbital(rh, L1char);
				level->l  = getOrbital(rh, toupper(lchar));
				{
					rh_status status = getJK_K(rh, Kchar, &level->K);

					if (status != RH_OK) {
						free(quanta_str);
						return status;
					}
				}

				level->cpl = JK_COUPLING;
			}
			break;

		case '{':
			if ((Nread = sscanf(quanta_str, "{%3lf%1c%3lf%1c}",
								&level->j1, &l1char,
								&level->j2, &l2char)) != JJ_COUNT)
				counterror = TRUE;
			else {
				level->l1 = getOrbital(rh, toupper(l1char));
				level->l2 = getOrbital(rh, toupper(l2char));

				level->cpl = JJ_COUPLING;
			}
			break;
		}
		if (counterror) {
			rh_status status = Fail(rh, RH_E_DATA, routineName,
									"Wrong quantum number count: %s: %d\n", quanta_str, Nread);
			free(quanta_str);
			return status;
		}
		free(quanta_str);
		*determined = TRUE;
		return RH_OK;
	}
}
/* ------- end ---------------------------- RLKdet_level.c ---------- */

/* ------- begin -------------------------- initRLK.c --------------- */

void initRLK(RLK_Line *rlk)
{
	rlk->polarizable = FALSE;
	rlk->zm          = NULL;
	rlk->level_i.l   = 0;   // JdlCR: init to zero
	rlk->level_j.l   = 0;   // JdlCR: init to zero
	rlk->cross       = 0;   // JdlCR: init to zero
	rlk->alpha       = 0;   // JdlCR: init to zero
	rlk->GvdWaals    = 0.0; // B-107: read by RLKProfile for vdwaals = KURUCZ
}
/* ------- end ---------------------------- initRLK.c --------------- */

/* ------- begin -------------------------- getUnsoldcross.c -------- */

void getUnsoldcross(RHState *rh, RLK_Line *rlk)
{
	const double FOURPIEPS0 = 4.0 * PI * EPSILON_0;

	double   Z, deltaR, vrel35_H, vrel35_He, C625;
	Element *element, *He;

	element = &rh->model->elements[rlk->pt_index - 1];
	He      = &rh->model->elements[1];

	if (rlk->stage > element->Nstage - 1) {
		rlk->vdwaals = KURUCZ;
		return;
	}

	Z      = rlk->stage + 1;
	deltaR = SQ(E_RYDBERG / (element->ionpot[rlk->stage] - rlk->level_j.E)) -
			 SQ(E_RYDBERG / (element->ionpot[rlk->stage] - rlk->level_i.E));

	if (deltaR <= 0.0) {
		rlk->vdwaals = KURUCZ;
		return;
	}

	vrel35_H  = pow(8.0 * KBOLTZMANN / (PI * AMU * element->weight) *
						(1.0 + element->weight / rh->model->H->weight),
					0.3);
	vrel35_He = pow(8.0 * KBOLTZMANN / (PI * AMU * element->weight) *
						(1.0 + element->weight / He->weight),
					0.3);

	C625       = pow(2.5 * (SQ(Q_ELECTRON) / FOURPIEPS0) *
						 (ABARH / FOURPIEPS0) *
						 2 * PI * SQ(Z * RBOHR) / HPLANCK * deltaR,
					 0.4);
	rlk->cross = 8.08 * (vrel35_H + He->abund * vrel35_He) * C625;

	rlk->vdwaals = UNSOLD;
}
/* ------- end ---------------------------- getUnsoldcross.c -------- */

/* ------- begin -------------------------- RLKLande.c -------------- */

double RLKLande(RHState *rh, RLK_level *level)
{
	const char routineName[] = "RLKLande";

	/* --- Lande g factors for different angular momentum coupling
		   schemes.

		   See: Landi degl'Innocenti & Landolfi 2004, pp 76-77 -- ----- */

	switch (level->cpl) {
	case LS_COUPLING:
		level->gL = 1.0 + zm_gamma(level->J, level->S, level->L);

		break;

	case JK_COUPLING:
		level->gL = 1.0 + zm_gamma(level->J, 0.5, level->K) +
					zm_gamma(level->J, level->K, 0.5) *
						zm_gamma(level->K, level->J1, level->l) *
						zm_gamma(level->J1, level->S1, level->L1);

		break;

	case JJ_COUPLING:
		level->gL = 1.0 + zm_gamma(level->J, level->j1, level->j2) * zm_gamma(level->j1, 0.5, level->l1) +
					zm_gamma(level->J, level->j2, level->j1) *
						zm_gamma(level->j2, 0.5, level->l2);

		break;

	default:
		/* --- RLKdet_level sets only LS, JK or JJ coupling -- ------- */
		RH_ASSERT(rh, FALSE, routineName, "Invalid coupling: %d", level->cpl);
	}
	return level->gL;
}
/* ------- end ---------------------------- RLKLande.c -------------- */

/* ------- begin -------------------------- getJK_K.c -- ------------ */

rh_status getJK_K(RHState *rh, char Kchar, double *K)
{
	const char routineName[] = "getJK_K";

	switch (Kchar) {
	case 'p': *K = 0.5; break;
	case 'f': *K = 1.5; break;
	case 'h': *K = 2.5; break;
	case 'k': *K = 3.5; break;
	case 'm': *K = 4.5; break;
	case 'o': *K = 5.5; break;
	case 'r': *K = 6.5; break;
	case 't': *K = 7.5; break;
	case 'u': *K = 8.5; break;
	case 'v': *K = 9.5; break;
	case 'w': *K = 10.5; break;
	default: return Fail(rh, RH_E_DATA, routineName, "Invalid Kchar: %c", Kchar);
	}
	return RH_OK;
}
/* ------- end ---------------------------- getJK_K.c --------------- */
