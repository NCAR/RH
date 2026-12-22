/* ------- file: -------------------------- test_rlk_sums.c ---------

	   The Kurucz-line opacity of a static atmosphere with Stokes
	   parameters in two steps (P-15, kurucz.c): rlk_sums (the sums over
	   the lines, once per wavelength) and rlk_ray (one ray and
	   direction from them) against rlk_opacity, which makes everything
	   per ray:

	   -- 4 depths, 3 rays, 3 lines at 400.00, 400.03 and 400.06 nm: a
		  Gaussian line (Grad = 0), an unpolarized Voigt line (Barklem
		  damping) and a polarizable line (a Zeeman triplet in a field),
		  at two wavelengths between them; chi, eta (I, Q, U, V), scatt
		  and chip agree to 1e-12 of the largest chi I (Q, U, V are
		  judged against I, not against themselves), for both
		  directions of every ray, with magneto-optical terms and
		  rlkscatter on, and with both off (no chip, no scatt);
	   -- a wavelength outside the list: no line, hasline FALSE;
	   -- without a polarizable line the result is bit-identical to
		  rlk_opacity's (and Q, U, V are zero).
	   --                                              -------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "background.h"
#include "inputs.h"
#include "constant.h"
#include "check.h"
#include "state.h"

#define NSPACE 4
#define NRAYS  3
#define NLINE  3

static double ne_[NSPACE] = {1.0e19, 3.0e19, 1.0e20, 5.0e20};
static double T_[NSPACE]  = {4500.0, 5200.0, 6300.0, 7800.0};
static double nH_[NSPACE] = {1.0e22, 5.0e22, 2.0e23, 9.0e23};
static double B_[NSPACE]  = {0.0, 0.02, 0.05, 0.11};
static double nion_[3][NSPACE];
static double lnU0[NSPACE] = {0.3, 0.4, 0.5, 0.6}, lnU1[NSPACE] = {0.2, 0.25, 0.3, 0.35},
			  lnU2[NSPACE], vb[NSPACE], t03[NSPACE];
static double  cosg[NRAYS][NSPACE], c2x[NRAYS][NSPACE], s2x[NRAYS][NSPACE];
static double *cosg_p[NRAYS], *c2x_p[NRAYS], *s2x_p[NRAYS];
static double  nHII_[2][NSPACE];

static RLK_Line        lines[NLINE];
static Element         elem;
static Atom            Hatom;
static double         *Hn[2];
static double        **lnU_e[1], *lnU_s[3], *vbroad_e[1];
static ZeemanMultiplet zm;
static int             zq[3]     = {-1, 0, 1};
static double          zshift[3] = {1.0, 0.0, -1.0}, zstr[3] = {0.25, 0.5, 0.25};
static double         *n_stage[3];

static void setup(void)
{
	int k, mu, i;

	rh->atmos->Nspace      = NSPACE;
	rh->atmos->Stokes      = TRUE;
	rh->atmos->moving      = FALSE;
	rh->atmos->T           = T_;
	rh->atmos->ne          = ne_;
	rh->atmos->nHtot       = nH_;
	rh->atmos->B           = B_;
	rh->model->rays.Nrays  = NRAYS;
	rh->model->vmicro_char = 5.0e3;

	for (k = 0; k < NSPACE; k++) {
		for (i = 0; i < 3; i++) nion_[i][k] = 1.0e16 * (i + 1) * (1.0 + 0.3 * k);
		lnU2[k]     = 0.1 * k;
		vb[k]       = 6.0e3 + 400.0 * k;
		t03[k]      = pow(T_[k], 0.3);
		nHII_[0][k] = 1.0e22 * (k + 1);
		nHII_[1][k] = 0.2 * nH_[k];
	}
	for (i = 0; i < 3; i++) n_stage[i] = nion_[i];
	for (mu = 0; mu < NRAYS; mu++) {
		for (k = 0; k < NSPACE; k++) {
			double g = 0.3 + 0.4 * k + 0.7 * mu, x = 0.2 + 0.5 * mu - 0.3 * k;
			cosg[mu][k] = cos(g);
			c2x[mu][k]  = cos(2.0 * x);
			s2x[mu][k]  = sin(2.0 * x);
		}
		cosg_p[mu] = cosg[mu];
		c2x_p[mu]  = c2x[mu];
		s2x_p[mu]  = s2x[mu];
	}
	rh->solver->cos_gamma = cosg_p;
	rh->solver->cos_2chi  = c2x_p;
	rh->solver->sin_2chi  = s2x_p;

	/* --- one element (3 stages: stages 0 and 1 have a partition function) -- */

	memset(&elem, 0, sizeof(elem));
	strcpy(elem.ID, "X");
	elem.Nstage                       = 3;
	elem.abundance_set                = TRUE;
	elem.model                        = NULL;
	elem.index                        = 0;
	rh->model->elements               = &elem;
	rh->model->Nelem                  = 1;
	rh->solver->species.elements[0].n = n_stage;

	/* --- hydrogen: the last level is the proton -- ------------------ */

	memset(&Hatom, 0, sizeof(Hatom));
	strcpy(Hatom.ID, "H");
	Hatom.Nlevel                   = 2;
	Hatom.index                    = 1;
	Hn[0]                          = nHII_[0];
	Hn[1]                          = nHII_[1];
	rh->model->H                   = &Hatom;
	rh->solver->species.atoms[1].n = Hn;

	/* --- tables of rlk_prepare -- ------------------------------------ */

	lnU_s[0]                              = lnU0;
	lnU_s[1]                              = lnU1;
	lnU_s[2]                              = lnU2;
	lnU_e[0]                              = lnU_s;
	vbroad_e[0]                           = vb;
	rh->solver->background.rlk_tab.lnU    = lnU_e;
	rh->solver->background.rlk_tab.vbroad = vbroad_e;
	rh->solver->background.rlk_tab.T03    = t03;

	zm.Ncomponent = 3;
	zm.q          = zq;
	zm.shift      = zshift;
	zm.strength   = zstr;

	memset(lines, 0, sizeof(lines));
	for (i = 0; i < NLINE; i++) {
		RLK_Line *l = &lines[i];

		l->pt_index       = 1;
		l->stage          = i == 2 ? 1 : 0;
		l->lambda0        = 400.0 + 0.03 * i;
		l->Bij            = 2.0e18 * (i + 1);
		l->Bji            = 1.5e18 * (i + 1);
		l->Aji            = 1.0e8 * (i + 1);
		l->isotope_frac   = 1.0;
		l->hyperfine_frac = 1.0;
		l->level_i.g      = 5.0 + i;
		l->level_i.E      = 2.0e-19 + 1.0e-20 * i;
		l->level_j.E      = l->level_i.E + (HPLANCK * CLIGHT) / (l->lambda0 * NM_TO_M);
		l->vdwaals        = KURUCZ;
		l->GvdWaals       = 2.0e-32;
		l->Grad           = 1.0e8 * (i + 1);
		l->GStark         = 1.0e-15;
	}
	lines[0].Grad        = 0.0; /* Gaussian */
	lines[1].vdwaals     = BARKLEM;
	lines[1].cross       = 1.0e-31;
	lines[1].alpha       = 0.3;
	lines[2].polarizable = TRUE;
	lines[2].zm          = &zm;
	rh->model->rlk_lines = lines;
	rh->model->Nrlk      = NLINE;
}

/* --- rlk_sums + rlk_ray against rlk_opacity -- -------------------- */

static void compare(const char *what, double lambda, bool_t exact, bool_t zero_pol)
{
	static double block[RLK_SUMS_N * NSPACE];
	double        chi[4 * NSPACE], eta[4 * NSPACE], sca[NSPACE], chp[3 * NSPACE];
	double        chi2[4 * NSPACE], eta2[4 * NSPACE], sca2[NSPACE], chp2[3 * NSPACE];
	RLKSums       s;
	flags         f1, f2;
	int           mu, to_obs, k, mo = rh->options->input.magneto_optical,
					   sc = rh->options->input.rlkscatter;
	double scale;

	rlk_sums_bind(&s, block, NSPACE);
	f2 = rlk_sums(rh, lambda, &s);
	for (mu = 0; mu < NRAYS; mu++) {
		for (to_obs = 0; to_obs <= 1; to_obs++) {
			memset(chi, 0xff, sizeof(chi));
			memset(eta, 0xff, sizeof(eta));
			memset(sca, 0xff, sizeof(sca));
			memset(chp, 0xff, sizeof(chp));
			memcpy(chi2, chi, sizeof(chi));
			memcpy(eta2, eta, sizeof(eta));
			memcpy(sca2, sca, sizeof(sca));
			memcpy(chp2, chp, sizeof(chp));
			f1 = rlk_opacity(rh, lambda, 0, mu, to_obs, chi, eta, sca, mo ? chp : NULL);
			CHECK(f1.hasline == f2.hasline && f1.ispolarized == f2.ispolarized,
				  "%s: flags (%d,%d) against (%d,%d)", what, f1.hasline, f1.ispolarized,
				  f2.hasline, f2.ispolarized);
			rlk_ray(rh, &s, mu, to_obs, chi2, eta2, sca2, mo ? chp2 : NULL);
			if (!f1.hasline) continue;
			scale = 0.0;
			for (k = 0; k < NSPACE; k++) scale = fmax(scale, fabs(chi[k]));
			CHECK(scale > 0.0, "%s: chi I is zero", what);
			if (zero_pol == FALSE) {
				double v = 0.0;
				for (k = 0; k < NSPACE; k++) v = fmax(v, fabs(chi[3 * NSPACE + k]));
				CHECK(v > 1.0e-9 * scale, "%s: chi V (%g) is not polarized (chi I %g)", what, v, scale);
			}
			for (k = 0; k < 4 * NSPACE; k++) {
				if (exact) {
					CHECK(chi[k] == chi2[k] && eta[k] == eta2[k],
						  "%s mu %d to_obs %d: chi, eta [%d] differ: %.17g %.17g, %.17g %.17g",
						  what, mu, to_obs, k, chi[k], chi2[k], eta[k], eta2[k]);
				} else {
					CHECK_CLOSE(chi2[k], chi[k], 1.0e-12, 1.0e-12 * scale,
								"%s mu %d to_obs %d chi[%d]", what, mu, to_obs, k);
					CHECK_CLOSE(eta2[k], eta[k], 1.0e-12, 1.0e-12 * scale * 1.0e-10,
								"%s mu %d to_obs %d eta[%d]", what, mu, to_obs, k);
				}
				if (zero_pol && k >= NSPACE)
					CHECK(chi2[k] == 0.0 && eta2[k] == 0.0, "%s: Q, U, V [%d] not zero", what, k);
			}
			if (sc)
				for (k = 0; k < NSPACE; k++)
					CHECK_CLOSE(sca2[k], sca[k], 1.0e-12, 0.0, "%s scatt[%d]", what, k);
			if (mo)
				for (k = 0; k < 3 * NSPACE; k++) {
					if (exact)
						CHECK(chp2[k] == chp[k], "%s chip[%d] differs", what, k);
					else
						CHECK_CLOSE(chp2[k], chp[k], 1.0e-12, 1.0e-12 * scale, "%s chip[%d]",
									what, k);
				}
		}
	}
}

int main(void)
{
	static double block[RLK_SUMS_N * NSPACE];
	RLKSums       s;
	int           mo, sc;

	rh->commandline.logfile = stderr;
	rh->commandline.quiet   = TRUE;
	setup();

	for (mo = 0; mo <= 1; mo++) {
		for (sc = 0; sc <= 1; sc++) {
			char what[64];

			rh->options->input.magneto_optical = mo;
			rh->options->input.rlkscatter      = sc;
			snprintf(what, sizeof(what), "mo %d scatter %d, 400.02", mo, sc);
			compare(what, 400.02, FALSE, FALSE);
			snprintf(what, sizeof(what), "mo %d scatter %d, 400.045", mo, sc);
			compare(what, 400.045, FALSE, FALSE);
		}
	}

	/* --- no line outside the list -- ----------------------------------- */

	rlk_sums_bind(&s, block, NSPACE);
	CHECK(!rlk_sums(rh, 500.0, &s).hasline, "a line at 500 nm");

	/* --- the Zeeman line not polarizable: bit-identical -- ------------- */

	lines[2].polarizable               = FALSE;
	rh->options->input.magneto_optical = TRUE;
	rh->options->input.rlkscatter      = TRUE;
	compare("no polarizable line, 400.02", 400.02, TRUE, TRUE);
	compare("no polarizable line, 400.045", 400.045, TRUE, TRUE);
	CHECK(rlk_sums(rh, 400.03, &s).ispolarized == FALSE && s.Npol == 0 && s.Nunpol == 3,
		  "counts: Npol %d Nunpol %d", s.Npol, s.Nunpol);

	return check_summary("test_rlk_sums");
}
