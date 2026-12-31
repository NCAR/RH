/* ------- file: -------------------------- legacycheck.c -----------

	   The checks of the keywords of a keyword file against each other
	   (optionsCheckLegacy, legacykeywords.h): moved from the core
	   (src/model/options.c) to rh-convert (F-24, Q-163). The TOML reader
	   makes each in TOML terms (readtoml.c, docs/CONFIG.md section 5.1);
	   tests/unit/test_roundtrip.c checks that the two front ends agree.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "legacykeywords.h"

/* --- ANGLE_SET = SET_EDDINGTON (one ray at muz = 1/sqrt(3)) exists in
	   1-D plane geometry only; the columnwise solver of 2-D was retired
	   (Q-41) --                                        -------------- */

#define EDDINGTON_1D_ONLY                                                \
	"ANGLE_SET = SET_EDDINGTON is available in 1-D plane geometry only"  \
	" (Q-41):\n use another angle set, or run the columns one by one in" \
	" 1-D"

/* ------- begin -------------------------- solverName -------------- */

/* --- The keyword value of a solver, for the messages -- ----------- */

static const char *solverName(enum solver_type solver)
{
	switch (solver) {
	case SOLVER_FIXED_POINT:
		return "FIXED_POINT";
	case SOLVER_ANDERSON:
		return "ANDERSON";
	case SOLVER_NEWTON_KRYLOV:
		return "NEWTON_KRYLOV";
	default:
		return "NG";
	}
}
/* ------- end ---------------------------- solverName -------------- */

/* ------- begin -------------------------- optionsCheckLegacy ------ */

/* --- The cross-checks of a keyword file: refusals and warnings, no
	   edits of the options. It runs after the shared part,
	   optionsDerive (legacyFinish), so what the defaults have replaced is in given. The
	   TOML reader re-makes each in TOML terms (CONFIG.md section 5.1;
	   the table of a1-split.md says which). Nmessages counts the
	   warnings -- --------------------------------------------- */

#define LegacyWarning(...)                     \
	do {                                       \
		Warning(rh, routineName, __VA_ARGS__); \
		(*Nmessages)++;                        \
	} while (0)

/* --- The PRD sub-iterations update rho by the fraction PRD_DAMPING of
	   the change (N-38); 0 would freeze rho. The weights of
	   angle-dependent PRD are kept while the damping moved by at most
	   PRD_REBUILD_FACTOR times the change of the populations (F-31); 0
	   rebuilds at every change. PRD_ANGLE_SWITCH (F-33) is the factor of
	   ITER_LIMIT below which the angle-dependent PRD takes over from the
	   angle-averaged one; 0 is angle-dependent from the start -- ------ */

static rh_status checkPrdFactors(RHState *rh)
{
	const char routineName[] = "readInput";

	if (!(rh->options->input.PRD_damping > 0.0 && rh->options->input.PRD_damping <= 1.0)) {
		return Fail(rh, RH_E_INPUT, routineName, "Value of PRD_DAMPING should be in (0, 1], not %g",
					rh->options->input.PRD_damping);
	}
	if (!(rh->options->input.PRD_rebuild_factor >= 0.0) || !isfinite(rh->options->input.PRD_rebuild_factor)) {
		return Fail(rh, RH_E_INPUT, routineName, "Value of PRD_REBUILD_FACTOR should be a finite number of at least 0, not %g",
					rh->options->input.PRD_rebuild_factor);
	}
	if (!(rh->options->input.PRD_angle_switch >= 0.0) || !isfinite(rh->options->input.PRD_angle_switch)) {
		return Fail(rh, RH_E_INPUT, routineName, "Value of PRD_ANGLE_SWITCH should be a finite number of at least 0, not %g",
					rh->options->input.PRD_angle_switch);
	}
	return RH_OK;
}

rh_status optionsCheckLegacy(RHState *rh, const LegacyKeywords *lk, const GivenValues *given, int *Nmessages)
{
	const char routineName[] = "readInput";
	char       errorStr[MAX_MESSAGE_LENGTH];

	const Keyword   *theKeywords = lk->keyword;
	int              Nkeyword    = lk->Nkeyword;
	int              Nconflict, n, p;
	char             sname[MAX_KEYWORD_LENGTH + 16];
	const char      *prefix;
	enum solver_type owner;

	/* --- LIMIT_MEMORY is gone (Q-76 a): J and the line profiles are
		   always kept in memory. The field stays, set and unused -- -- */

	if (rh->options->input.limit_memory)
		LegacyWarning("LIMIT_MEMORY is ignored: J and the line profiles are kept in memory");

	/* --- Perform some sanity checks --                 -------------- */

	switch (rh->model->topology) {
	case ONE_D_PLANE:
		if (given->Nrays == 0)
			return Fail(rh, RH_E_INPUT, routineName,
						"Must set keyword NRAYS in 1-D plane parallel geometry");

		switch (rh->options->input.angleSet.set) {
		case SET_VERTICAL:
			if (given->Nrays != 1) {
				LegacyWarning("Ignoring value of NRAYS in 1-D plane geometry when"
							  " SET_VERTICAL is specified\n. Setting NRAYS = 1");
			}
			break;

		case SET_GAUSS_LOBATTO:
			if (given->Nrays != NRO_GLOB_4 && given->Nrays != NRO_GLOB_6) {
				sprintf(errorStr, "NRAYS must be %d or %d for SET_GAUSS_LOBATTO",
						NRO_GLOB_4, NRO_GLOB_6);
				return Fail(rh, RH_E_INPUT, routineName, "%s", errorStr);
			}
			break;

		case SET_EDDINGTON:
			/* --- One ray at muz = 1/sqrt(3) --         -------------- */
			if (given->Nrays != 0 && given->Nrays != 1) {
				LegacyWarning("Ignoring value of NRAYS in 1-D plane geometry when"
							  " SET_EDDINGTON is specified.\n Setting NRAYS = 1 and"
							  " muz = 1/sqrt(3)");
			}
			break;

		default:
			/* --- (NO_SET is the Gauss-Legendre quadrature of a TOML run
				   too: only another set is something the TOML reader
				   refuses, CONFIG.md 5.1 row 6) -- ------------ */
			Warning(rh, routineName, "Ignoring value of keyword ANGLE_SET in 1-D plane geometry");
			if (rh->options->input.angleSet.set != NO_SET) (*Nmessages)++;
			break;
		}
		break;

	case TWO_D_PLANE:
		if (rh->options->input.angleSet.set == SET_EDDINGTON)
			return Fail(rh, RH_E_INPUT, routineName, EDDINGTON_1D_ONLY);
		break;

	case THREE_D_PLANE:
		if (rh->options->input.angleSet.set == NO_SET)
			return Fail(rh, RH_E_INPUT, routineName,
						"Must set keyword ANGLE_SET in multi-D plane geometry");
		if (rh->options->input.angleSet.set == SET_EDDINGTON)
			return Fail(rh, RH_E_INPUT, routineName, EDDINGTON_1D_ONLY);
		if (rh->options->input.Nrays > 0)
			LegacyWarning("Ignoring value of keyword NRAYS in multi-D plane geometry");
		break;

	default: /* SPHERICAL_SYMMETRIC: retired (Q-43), no program sets it */
		break;
	}

	/* --- Ng orders and delays are counts (B-45: with order + 2 <= 0
		   the history allocation is corrupted or, at -2, Accelerate
		   divides by zero; a negative delay means nothing), and Ng
		   acceleration is applied every N_PERIOD iterations, so the
		   period must be at least 1 --                  -------------- */

	if (rh->options->input.Ngorder < 0 || rh->options->input.Ngdelay < 0)
		return Fail(rh, RH_E_INPUT, routineName,
					"Values of NG_ORDER and NG_DELAY should be at least 0");
	if (rh->options->input.PRD_Ngorder < 0 || rh->options->input.PRD_Ngdelay < 0)
		return Fail(rh, RH_E_INPUT, routineName,
					"Values of PRD_NG_ORDER and PRD_NG_DELAY should be at least 0");
	if (rh->options->input.Ngorder > 0 && rh->options->input.Ngperiod < 1)
		return Fail(rh, RH_E_INPUT, routineName,
					"Value of NG_PERIOD should be at least 1 when NG_ORDER > 0");
	if (rh->options->input.PRD_Ngorder > 0 && rh->options->input.PRD_Ngperiod < 1)
		return Fail(rh, RH_E_INPUT, routineName,
					"Value of PRD_NG_PERIOD should be at least 1 when PRD_NG_ORDER > 0");

	RH_TRY(checkPrdFactors(rh));

	/* --- Lambda_ref should be positive since it is used for the conversion
		   of depth scales in routine convertScales --    ------------- */

	switch (rh->model->topology) {
	case ONE_D_PLANE:
		if (!isfinite(rh->options->input.lambda_ref) || rh->options->input.lambda_ref <= 0.0) /* NaN too: a comparison would trap (B-93) */
			return Fail(rh, RH_E_INPUT, routineName,
						"Value of LAMBDA_REF should be larger than 0.0");
		break;
	default:
		if (!isfinite(rh->options->input.lambda_ref) || rh->options->input.lambda_ref < 0.0)
			return Fail(rh, RH_E_INPUT, routineName,
						"Value of LAMBDA_REF should be larger than or equal 0.0");
		break;
	}

	if (strcmp(rh->options->input.Stokes_input, "none")) {

		/* --- Magnetic field is specified --              -------------- */

		switch (rh->model->topology) {
		case ONE_D_PLANE:
		case TWO_D_PLANE:
		case THREE_D_PLANE:
			/* --- (The TOML reader gives this warning itself, row 13 of CONFIG.md 5.1) -- */
			if (rh->options->input.B_char == 0.0) {
				LegacyWarning(
					"Parameter atmos.B_char not set or set to zero\n"
					" Wavelength grids of line profiles do not take account "
					" of Zeeman splitting");
			}
			if (rh->options->input.StokesMode == NO_STOKES) {
				return Fail(rh, RH_E_INPUT, routineName, "%s",
							"Keyword STOKES_MODE == NO_STOKES.\n"
							" Set to FIELD_FREE or FULL_STOKES\n"
							" when doing polarization calculations");
			}
			break;
		default:
			break;
		}
	} else {

		/* --- No magnetic field input specified --        -------------- */

		if (rh->options->input.B_char != 0.0) {
			LegacyWarning(
				"Ignoring value of keyword B_STRENGTH_CHAR when no "
				"magnetic field is read");
		}
		if ((rh->options->input.StokesMode == FIELD_FREE ||
			 rh->options->input.StokesMode == FULL_STOKES) &&
			rh->options->input.backgr_pol == FALSE) {
			return Fail(rh, RH_E_INPUT, routineName,
						"Should not run STOKES_MODE == FIELD_FREE or FULL_STOKES\n "
						"when no magnetic field is read and "
						"BACKGROUND_POLARIZATION == FALSE");
		}
	}
	/* --- Hydrostatic equilibrium only in 1-D plane parallel -- ------ */

	switch (rh->model->topology) {
	case ONE_D_PLANE:
		break;
	default:
		if (rh->options->input.hydrostatic)
			return Fail(rh, RH_E_INPUT, routineName,
						"Can only perform hydrostatic equilibrium calculation"
						" in 1-D Cartesian geometry");
		break;
	}

	/* --- ANDERSON_* keywords are read by SOLVER = ANDERSON only,
		   NEWTON_* by SOLVER = NEWTON_KRYLOV only; set with another
		   solver they would be ignored silently -- ---------------- */

	sprintf(sname, "%s%s", solverName(rh->options->input.solver),
			rh->options->input.solver_default ? " (the default)" : "");
	for (p = 0; p < 2; p++) {
		prefix = (p == 0) ? "ANDERSON_" : "NEWTON_";
		owner  = (p == 0) ? SOLVER_ANDERSON : SOLVER_NEWTON_KRYLOV;
		if (rh->options->input.solver == owner) continue;
		Nconflict = 0;
		for (n = 0; n < Nkeyword; n++) {
			if (!strncmp(theKeywords[n].keyword, prefix, strlen(prefix)) &&
				legacyKeywordGiven(rh->options, theKeywords[n].keyword)) {
				LegacyWarning("%s is set, but SOLVER = %s does not use it. Set"
							  " SOLVER = %s\n or remove the keyword.",
							  theKeywords[n].keyword, sname, solverName(owner));
				Nconflict++;
			}
		}
		if (Nconflict) {
			return Fail(rh, RH_E_INPUT, routineName, "%s* keywords without SOLVER = %s; see the"
													 " warnings above.",
						prefix, solverName(owner));
		}
	}

	/* --- ERROR_LIMIT needs a solver with an error estimate and must be
		   positive. Every solver needs ITER_LIMIT, except that ANDERSON
		   and NEWTON_KRYLOV take ERROR_LIMIT alone (N-3); with both set,
		   both must pass -- ----------------------------------- */

	if (legacyKeywordGiven(rh->options, "ERROR_LIMIT")) {
		if (rh->options->input.solver != SOLVER_ANDERSON &&
			rh->options->input.solver != SOLVER_NEWTON_KRYLOV) {
			return Fail(rh, RH_E_INPUT, routineName, "ERROR_LIMIT is set, but SOLVER = %s has no error"
													 " estimate. Set SOLVER =\n ANDERSON or NEWTON_KRYLOV, or"
													 " remove the keyword and use ITER_LIMIT.",
						sname);
		}
		if (!(rh->options->input.errorLimit > 0.0)) {
			return Fail(rh, RH_E_INPUT, routineName, "ERROR_LIMIT = %g: must be positive.",
						rh->options->input.errorLimit);
		}
	}
	if (!rh->options->input.iterLimit_set && !(rh->options->input.errorLimit > 0.0)) {
		if (rh->options->input.solver == SOLVER_ANDERSON ||
			rh->options->input.solver == SOLVER_NEWTON_KRYLOV) {
			return Fail(rh, RH_E_INPUT, routineName, "SOLVER = %s: set ITER_LIMIT (the residual of the"
													 " populations),\n ERROR_LIMIT (their estimated error, and"
													 " that of rho, ne and J), or both.",
						sname);
		} else {
			return Fail(rh, RH_E_INPUT, routineName, "Missing input value for required keyword ITER_LIMIT"
													 " (SOLVER = %s)",
						sname);
		}
	}

	if (rh->options->input.bg_NmaxIter < 0 || rh->options->input.bg_depth < 0 || rh->options->input.bg_depth > 50 ||
		(rh->options->input.bg_NmaxIter > 0 && !(rh->options->input.bg_iterLimit > 0.0)) ||
		!(rh->options->input.bg_linearAlbedo >= 0.0) || !(rh->options->input.bg_linearTau >= 0.0)) {
		return Fail(rh, RH_E_INPUT, routineName, "BACKGROUND_N_MAX_ITER = %d (>= 0, 0 = lambda iteration),"
												 " BACKGROUND_ANDERSON_DEPTH = %d\n (0 .. 50),"
												 " BACKGROUND_ITER_LIMIT = %g (> 0),\n"
												 " BACKGROUND_LINEAR_ALBEDO = %g (>= 0, >= 1 = never),"
												 " BACKGROUND_LINEAR_TAU = %g (>= 0): a value is out of range.",
					rh->options->input.bg_NmaxIter, rh->options->input.bg_depth, rh->options->input.bg_iterLimit,
					rh->options->input.bg_linearAlbedo, rh->options->input.bg_linearTau);
	}

	/* --- SOLVER = FIXED_POINT, ANDERSON and NEWTON_KRYLOV iterate the
		   map G of docs/SOLVER.md (S-2, S-3, S-4): one MALI step as a
		   function of an explicit state, with a fixed number of PRD
		   sub-iterations and no acceleration inside. Every keyword that
		   is set is checked against the solver, whatever the atoms
		   (SOLVER.md, Anderson as the default solver, item 2): a setting
		   the solver would not honour stops the run here, before any
		   work is done. A default is never a conflict. -- ------------- */

	if (rh->options->input.solver != SOLVER_NG) {
		/* --- Keywords without an "off" value: an error when set.
			   FIXED_POINT keeps Ng for the "Ng on G" control. (An
			   "off" value states what the solver does and is
			   accepted: NG_ORDER, PRD_NG_ORDER, PRD_ITER_LIMIT and
			   COLL_RELAX_NSTEP 0, COLL_RELAX_FACTOR 1.) -- -- */
		static const struct {
			const char *name;
			bool_t      ng;
		} noOff[] = {{"NG_DELAY", TRUE},
					 {"NG_PERIOD", TRUE},
					 {"PRD_NG_DELAY", FALSE},
					 {"PRD_NG_PERIOD", FALSE}};

		Nconflict = 0;
		for (n = 0; n < (int) (sizeof(noOff) / sizeof(noOff[0])); n++) {
			if (noOff[n].ng && rh->options->input.solver == SOLVER_FIXED_POINT) continue;
			if (legacyKeywordGiven(rh->options, noOff[n].name)) {
				LegacyWarning("%s is set, but SOLVER = %s does not use it. Set"
							  " SOLVER = NG\n or remove the keyword.",
							  noOff[n].name, sname);
				Nconflict++;
			}
		}
		if ((rh->options->input.solver == SOLVER_ANDERSON ||
			 rh->options->input.solver == SOLVER_NEWTON_KRYLOV) &&
			rh->options->input.Ngorder != 0) {
			LegacyWarning("SOLVER = %s: NG_ORDER = %d would extrapolate the"
						  " populations a second\n time after the solver's step."
						  " Set SOLVER = NG, or remove the keyword or set it\n to 0.",
						  sname, rh->options->input.Ngorder);
			Nconflict++;
		}
		if (rh->options->input.solver == SOLVER_ANDERSON &&
			(rh->options->input.Anderson_depth < 0 || rh->options->input.Anderson_depth > 50 ||
			 rh->options->input.Anderson_delay < 0 || !(rh->options->input.Anderson_cond_max > 1.0) ||
			 !(rh->options->input.Anderson_safeguard >= 0.0) ||
			 rh->options->input.Anderson_safeguard_window < 1 ||
			 rh->options->input.Anderson_safeguard_window > ANDERSON_WINDOW_MAX)) {
			LegacyWarning("SOLVER = ANDERSON: ANDERSON_DEPTH = %d (0 .. 50),"
						  " ANDERSON_DELAY = %d (>= 0),\n ANDERSON_COND_MAX = %g"
						  " (> 1), ANDERSON_SAFEGUARD = %g (>= 0, 0 = off),\n"
						  " ANDERSON_SAFEGUARD_WINDOW = %d (1 .. %d):"
						  " a value is out of range.",
						  rh->options->input.Anderson_depth, rh->options->input.Anderson_delay,
						  rh->options->input.Anderson_cond_max, rh->options->input.Anderson_safeguard,
						  rh->options->input.Anderson_safeguard_window, ANDERSON_WINDOW_MAX);
			Nconflict++;
		}
		if (rh->options->input.solver == SOLVER_NEWTON_KRYLOV &&
			(!(rh->options->input.Newton_noise > 0.0 && rh->options->input.Newton_noise < 1.0) ||
			 rh->options->input.Newton_krylov_max < 1 || rh->options->input.Newton_krylov_max > 200 ||
			 !(rh->options->input.Newton_eta_max > 0.0 && rh->options->input.Newton_eta_max < 1.0))) {
			LegacyWarning("SOLVER = NEWTON_KRYLOV: NEWTON_NOISE = %g (0 .. 1),"
						  " NEWTON_KRYLOV_MAX = %d (1 .. 200),\n NEWTON_ETA_MAX"
						  " = %g (0 .. 1): a value is out of range.",
						  rh->options->input.Newton_noise, rh->options->input.Newton_krylov_max,
						  rh->options->input.Newton_eta_max);
			Nconflict++;
		}
		/* --- (The default 1.0E-2 is the NG solver's; unset, optionsFinish
			   makes it 0 and the map does PRD_N_MAX_ITER sub-iterations.) -- */
		if (legacyKeywordGiven(rh->options, "PRD_ITER_LIMIT") && rh->options->input.PRDiterLimit != 0.0) {
			LegacyWarning("SOLVER = %s: PRD_ITER_LIMIT = %g lets the PRD"
						  " sub-iterations stop early,\n which makes the map"
						  " discontinuous. Set SOLVER = NG, or remove the keyword\n or"
						  " set it to 0 (G then does PRD_N_MAX_ITER sub-iterations).",
						  sname, rh->options->input.PRDiterLimit);
			Nconflict++;
		}
		if (rh->options->input.PRD_Ngorder != 0) {
			LegacyWarning("SOLVER = %s: PRD_NG_ORDER = %d, but there is no"
						  " acceleration inside\n the map. Set SOLVER = NG, or remove"
						  " the keyword or set it to 0.",
						  sname, rh->options->input.PRD_Ngorder);
			Nconflict++;
		}
		if (legacyKeywordGiven(rh->options, "COLL_RELAX_FACTOR") &&
			rh->options->input.CR_factor != 1.0) {
			LegacyWarning("SOLVER = %s: COLL_RELAX_FACTOR = %g, but the map has no"
						  " collisional\n relaxation. Set SOLVER = NG, or remove the"
						  " keyword or set it to 1.",
						  sname, rh->options->input.CR_factor);
			Nconflict++;
		}
		if (rh->options->input.CR_Nstep != 0) {
			LegacyWarning("SOLVER = %s: COLL_RELAX_NSTEP = %d makes the map"
						  " depend on the\n iteration number. Set SOLVER = NG, or"
						  " remove the keyword or set it to 0.",
						  sname, rh->options->input.CR_Nstep);
			Nconflict++;
		}
		if (rh->options->input.hydrostatic) {
			LegacyWarning("SOLVER = %s: HYDROSTATIC = TRUE changes the"
						  " atmosphere between\n iterations. Set SOLVER = NG or"
						  " HYDROSTATIC = FALSE.",
						  sname);
			Nconflict++;
		}
		if (rh->options->input.solve_ne == ITERATION && rh->options->input.old_background) {
			LegacyWarning("SOLVER = %s with SOLVE_NE = ITERATION recomputes the"
						  " background\n from the state. Set SOLVER = NG or"
						  " OLD_BACKGROUND = FALSE.",
						  sname);
			Nconflict++;
		}
		if (rh->options->input.solve_ne == ITERATION && rh->options->input.NonICE) {
			LegacyWarning("SOLVER = %s with SOLVE_NE = ITERATION computes the"
						  " chemical\n equilibrium from the state. Set SOLVER = NG or"
						  " NON_ICE = FALSE.",
						  sname);
			Nconflict++;
		}
		/* --- (With ne in the state the background is stored in double,
			   docs/SOLVER.md §9 Q11: optionsFinish makes it so; a keyword
			   file that sets it to FALSE is the conflict.) -- ------ */
		if (rh->options->input.solve_ne == ITERATION) {
			if (legacyKeywordGiven(rh->options, "BACKGROUND_DOUBLE") && !given->background_double) {
				LegacyWarning("SOLVER = %s with SOLVE_NE = ITERATION has ne in"
							  " the state, and\n the background must then be stored"
							  " in double. Set BACKGROUND_DOUBLE = TRUE\n or leave it"
							  " out.",
							  sname);
				Nconflict++;
			}
		}
		if (Nconflict) {
			return Fail(rh, RH_E_INPUT, routineName, "SOLVER = %s: %d keyword setting%s conflict with"
													 " it; see the\n warning%s above. docs/SOLVER.md describes"
													 " the solvers and their keywords.",
						sname, Nconflict, (Nconflict > 1) ? "s" : "",
						(Nconflict > 1) ? "s" : "");
		}
	}
	return RH_OK;
}
#undef LegacyWarning
/* ------- end ---------------------------- optionsCheckLegacy ------ */

/* ------- end ---------------------------- legacycheck.c ----------- */
