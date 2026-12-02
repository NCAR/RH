/* ------- file: -------------------------- readvalues.c ------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Feb 22 17:01:06 2024 --

	   --------------------------                      ----------RH-- */

/* --- Reads input parameters from file and stores them in InputData
	   structure input. The input file is read line by line and
	   keyword--value pairs are extracted, separated by `` = ''. Possible
	   keywords are defined in the Keyword structure theKeywords. This
	   structure has the following contents:

		 struct Keyword {
		   char keyword;               -- Strings for keyword.
		   char value;                 -- String for (default) value.
		   bool set;                   -- TRUE when keyword has been set
		   enum keywordtype type;      -- One of three types:
										  KEYWORD_REQUIRED, KEYWORD_DEFAULT,
										  and KEYWORD_OPTIONAL.
		   void *pointer;
		   rh_status (*setValue)(RHState *rh, char *value,
								 void *pointer);
									   -- pointer to function that
										  returns a status (Q-56),
										  accepting the state, pointer to
										  string value and pointer to
										  actual value.
		 };

	   Keywords with KEYWORD_REQUIRED required always have to be set;
	   a fatal error will occur otherwise. In case of a KEYWORD_DEFAULT
	   the default (set in the structure initialization for theKeywords,
	   in the readInput routines of each of the RH codes) is used when
	   the keyword has not been set. A warning that the default has been
	   overridden is issued when the keyword is set. In the case of
	   KEYWORD_OPTIONAL no such warning is issued.

	   The setValue pointers should point to functions that translate
	   the string input value to the proper type and store the latter
	   in the variable pointed to by pointer.
	   --                                              -------------- */

#include <ctype.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "state.h"

#define COMMENT_CHAR "#"

/* --- Function prototypes --                          -------------- */

int pthread_setconcurrency(int new_level);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- readValues.c ------------ */

rh_status readValues(RHState *rh, FILE *fp_keyword, int Nkeyword, Keyword *theKeywords)
{
	const char   routineName[] = "readValues";
	register int n;

	char keyword[MAX_KEYWORD_LENGTH], value[MAX_VALUE_LENGTH],
		line[MAX_LINE_SIZE];
	bool_t recognized;
	int    nread;

	/* --- Read input data line-by-line --                ------------- */

	while (getLineOrEOF(fp_keyword, COMMENT_CHAR, line) != EOF) {
		if ((nread = sscanf(line, "%s = %s", keyword, value)) != 2) {
			return Fail(rh, RH_E_INPUT, routineName, "Missing input value for keyword %s", keyword);
		}

		recognized = FALSE;
		for (n = 0; n < Nkeyword; n++) {
			if (!strcmp(keyword, theKeywords[n].keyword)) {
				recognized = TRUE;
				if (theKeywords[n].type == KEYWORD_DEFAULT) {
					Warning(rh, routineName, "Overriding default value %s for keyword %s with %s",
							theKeywords[n].value, theKeywords[n].keyword, value);
				}
				strcpy(theKeywords[n].value, value);
				theKeywords[n].set = TRUE;
				break;
			}
		}
		if (!recognized) {
			Warning(rh, routineName, "Did not recognize keyword %s with value %s",
					keyword, value);
		}
	}
	/* --- Go through all possible keywords and set their values -- --- */

	for (n = 0; n < Nkeyword; n++) {
		if ((!theKeywords[n].set) &&
			(theKeywords[n].type == KEYWORD_REQUIRED)) {
			return Fail(rh, RH_E_INPUT, routineName, "Missing input value for required keyword %s",
						theKeywords[n].keyword);
		}
		RH_TRY((*theKeywords[n].setValue)(rh, theKeywords[n].value, theKeywords[n].pointer));
	}
	return RH_OK;
}
/* ------- end ---------------------------- readValues.c ------------ */

/* ------- end ---------------------------- showValues.c ------------ */

void showValues(int Nkeyword, Keyword *theKeywords)
{
	register int n;

	char typeStr[MAX_VALUE_LENGTH], *value;
	int  length;

	fprintf(stderr, "\n  %-20s = %-30.30s %-18.18s %s\n\n",
			"KEYWORD", "VALUE", "(KEYWORD_TYPE)", "SET");

	for (n = 0; n < Nkeyword; n++) {
		switch (theKeywords[n].type) {
		case KEYWORD_REQUIRED: strcpy(typeStr, "(KEYWORD_REQUIRED)"); break;
		case KEYWORD_DEFAULT: strcpy(typeStr, "(KEYWORD_DEFAULT)"); break;
		case KEYWORD_OPTIONAL: strcpy(typeStr, "(KEYWORD_OPTIONAL)"); break;
		}
		/* --- Display end rather than begin of keyword value if string is
			   too long --                                 -------------- */

		if ((length = strlen(theKeywords[n].value)) > 30)
			value = theKeywords[n].value + (length - 30);
		else
			value = theKeywords[n].value;

		fprintf(stderr, "  %-20s = %-30.30s %-18.18s  %s\n",
				theKeywords[n].keyword, value, typeStr,
				(theKeywords[n].set) ? "X" : "");
	}
}
/* ------- end ---------------------------- showValues.c ------------ */

/* ------- begin -------------------------- setcharValue.c ---------- */

rh_status setcharValue(RHState *rh, char *value, void *pointer)
{
	(void) rh;
	strcpy((char *) pointer, value);
	return RH_OK;
}
/* ------- end ---------------------------- setcharValue.c ---------- */

/* ------- begin -------------------------- setintValue.c ----------- */

rh_status setintValue(RHState *rh, char *value, void *pointer)
{
	int intvalue = atoi(value);

	(void) rh;
	memcpy(pointer, &intvalue, sizeof(int));
	return RH_OK;
}
/* ------- end ---------------------------- setintValue.c ----------- */

/* ------- begin -------------------------- setdoubleValue.c -------- */

rh_status setdoubleValue(RHState *rh, char *value, void *pointer)
{
	double doublevalue = atof(value);

	(void) rh;
	memcpy(pointer, &doublevalue, sizeof(double));
	return RH_OK;
}
/* ------- end ---------------------------- setdoubleValue.c -------- */

/* ------- begin -------------------------- setboolValue.c ---------- */

rh_status setboolValue(RHState *rh, char *value, void *pointer)
{
	bool_t boolvalue = (strstr(value, "TRUE")) ? TRUE : FALSE;

	(void) rh;
	memcpy(pointer, &boolvalue, sizeof(bool_t));
	return RH_OK;
}
/* ------- end ---------------------------- setboolValue.c ---------- */

/* ------- begin -------------------------- setAngleSet.c ----------- */

rh_status setAngleSet(RHState *rh, char *value, void *pointer)
{
	int      Ninclination, Nazimuth;
	AngleSet angleSet;

	initAngleSet(&angleSet);

	if (!strcmp(value, "SET_VERTICAL"))
		angleSet.set = SET_VERTICAL;
	else if (!strcmp(value, "SET_A2"))
		angleSet.set = SET_A2;
	else if (!strcmp(value, "SET_A4"))
		angleSet.set = SET_A4;
	else if (!strcmp(value, "SET_A6"))
		angleSet.set = SET_A6;
	else if (!strcmp(value, "SET_A8"))
		angleSet.set = SET_A8;
	else if (!strcmp(value, "SET_B4"))
		angleSet.set = SET_B4;
	else if (!strcmp(value, "SET_B6"))
		angleSet.set = SET_B6;
	else if (!strcmp(value, "SET_B8"))
		angleSet.set = SET_B8;
	else if (!strcmp(value, "SET_GAUSS_LOBATTO"))
		angleSet.set = SET_GAUSS_LOBATTO;
	else if (!strcmp(value, "SET_EDDINGTON"))
		angleSet.set = SET_EDDINGTON;
	else if (!strcmp(value, "NO_SET"))
		angleSet.set = NO_SET;

	else if (strstr(value, "SET_GL_")) {
		if (sscanf(value, "SET_GL_%dX%d", &Ninclination, &Nazimuth) != 2) {
			return Fail(rh, RH_E_INPUT, "setAngleSet", "\n  Invalid Gauss-Legandre format for keyword ANGLE_SET: %s",
						value);
		}
		angleSet.set          = SET_GL;
		angleSet.Ninclination = Ninclination;
		angleSet.Nazimuth     = Nazimuth;

		Message(rh, "\n  Found Gauss-Legendre angleset with "
					"Ninclination = %d and Nazimuth = %d",
				Ninclination, Nazimuth);

		if (Ninclination <= 0 || Ninclination > NMAXINCLINATION) {
			return Fail(rh, RH_E_INPUT, "setAngleSet", "\n  Invalid value for Ninclination in angleset: %d",
						Ninclination);
		}
		if (Nazimuth <= 0 || Nazimuth > NMAXAZIMUTH) {
			return Fail(rh, RH_E_INPUT, "setAngleSet", "\n  Invalid value for Nazimuth in angleset: %d",
						Nazimuth);
		}
	} else {
		return Fail(rh, RH_E_INPUT, "setAngleSet", "\n  Invalid value for keyword ANGLE_SET: %s", value);
	}
	memcpy(pointer, &angleSet, sizeof(AngleSet));
	return RH_OK;
}
/* ------- begin -------------------------- initAngleSet.c ---------- */

void initAngleSet(AngleSet *angleSet)
{
	angleSet->set          = NO_SET;
	angleSet->Ninclination = 0;
	angleSet->Nazimuth     = 0;
}
/* ------- end ---------------------------- initAngleSet.c ---------- */

/* ------- begin -------------------------- setStokesMode.c --------- */

rh_status setStokesMode(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setStokesMode";

	enum StokesMode StokesMode;

	if (!strcmp(value, "NO_STOKES"))
		StokesMode = NO_STOKES;
	else if (!strcmp(value, "FIELD_FREE"))
		StokesMode = FIELD_FREE;
	else if (!strcmp(value, "FULL_STOKES"))
		StokesMode = FULL_STOKES;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "Invalid value for keyword STOKES_MODE: %s", value);
	}
	memcpy(pointer, &StokesMode, sizeof(enum_t));
	return RH_OK;
}
/* ------- end ---------------------------- setStokesMode.c --------- */

/* ------- begin -------------------------- setThreadValue.c -------- */

rh_status setThreadValue(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setThreadValue";

	int Nthreads = atoi(value), return_value;

	if (Nthreads < 1) Nthreads = 1;

	if (Nthreads > 1) {

		/* --- For now we try to use the default thread attributes,
			   most notably:

			  - PTHREAD_SCOPE_PROCESS   for scope
			  - PTHREAD_CREATE_JOINABLE for detach state
			  - PTHREAD_INHERIT_SCHED   for scheduling inheritance
			  - SCHED_OTHER             for scheduling policy
		  ---                                          -------------- */

		pthread_attr_init(&rh->model.input.thread_attr);

		if (pthread_attr_setscope(&rh->model.input.thread_attr, PTHREAD_SCOPE_PROCESS))
			Warning(rh, routineName, "Non-default thread scope");
		if (pthread_attr_setdetachstate(&rh->model.input.thread_attr,
										PTHREAD_CREATE_JOINABLE))
			Warning(rh, routineName, "Non-default thread detach state");
		if (pthread_attr_setinheritsched(&rh->model.input.thread_attr,
										 PTHREAD_INHERIT_SCHED))
			Warning(rh, routineName, "Non-default thread scheduling inheritance");
		if (pthread_attr_setschedpolicy(&rh->model.input.thread_attr, SCHED_OTHER))
			Warning(rh, routineName, "Non-default thread scheduling policy");

		/* --- Suggest thread concurrency to the operating system -- ---- */

		if ((return_value = pthread_setconcurrency(Nthreads)))
			return Fail(rh, RH_E_INPUT, routineName,
						"Failed to set concurrency level for threads.");
		else {
			Warning(rh, routineName, "Setting thread concurrency to %d", Nthreads);
		}
	}

	memcpy(pointer, &Nthreads, sizeof(int));
	return RH_OK;
}
/* ------- end ---------------------------- setThreadValue.c -------- */

/* ------- begin -------------------------- setInterpolate_2D.c ----- */

rh_status setInterpolate_2D(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setInterpolate_2D";

	enum order_2D order;

	if (!strcmp(value, "LINEAR_2D"))
		order = LINEAR_2D;
	else if (!strcmp(value, "BEZIER_2D"))
		order = BEZIER_2D;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "\n  Invalid value for keyword INTERPOLATE_2D: %s\n"
												 "  Use BEZIER_2D (monotonic cubic Bezier) or LINEAR_2D",
					value);
	}
	memcpy(pointer, &order, sizeof(enum order_2D));
	return RH_OK;
}
/* ------- end ---------------------------- setInterpolate_2D.c ----- */

/* ------- begin -------------------------- setInterpolate_3D.c ----- */

rh_status setInterpolate_3D(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setInterpolate_3D";

	enum order_3D order;

	if (!strcmp(value, "LINEAR_3D"))
		order = LINEAR_3D;
	else if (!strcmp(value, "BICUBIC_3D"))
		order = BICUBIC_3D;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "\n  Invalid value for keyword INTERPOLATE_3D: %s", value);
	}
	memcpy(pointer, &order, sizeof(enum order_3D));
	return RH_OK;
}
/* ------- end ---------------------------- setInterpolate_3D.c ----- */

/* ------- begin -------------------------- set_S_Interpolation.c --- */

rh_status set_S_Interpolation(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "set_S_Interpolation";

	enum S_interpol interpolation;

	if (!strcmp(value, "S_PARABOLIC")) {
		return Fail(rh, RH_E_INPUT, routineName, "\n  S_INTERPOLATION = S_PARABOLIC has been removed:"
												 " the quadratic\n  interpolation is not monotonic and makes the"
												 " iteration unstable\n  in dynamic atmospheres. Use S_BEZIER3"
												 " (monotonic, higher order)\n  or S_LINEAR");
	} else if (!strcmp(value, "S_LINEAR"))
		interpolation = S_LINEAR;
	else if (!strcmp(value, "S_BEZIER3"))
		interpolation = S_BEZIER3;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "\n  Invalid value for keyword S_INTERPOLATION: %s", value);
	}
	memcpy(pointer, &interpolation, sizeof(enum S_interpol));
	return RH_OK;
}
/* ------- end ---------------------------- set_S_Interpolation.c --- */

/* ------- begin ------------------ set_S_interpolation_longchar.c --- */

rh_status set_S_interpolation_longchar(RHState *rh, char *value, void *pointer)
{
	/* --- Integration of S along the long characteristics of the 2-D
		   and 3-D unpolarized formal solution (N-39): S_LINEAR or
		   S_BEZIER3 --                                  -------------- */

	const char routineName[] = "set_S_interpolation_longchar";

	enum S_interpol interpolation;

	if (!strcmp(value, "S_LINEAR"))
		interpolation = S_LINEAR;
	else if (!strcmp(value, "S_BEZIER3"))
		interpolation = S_BEZIER3;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "\n  Invalid value for keyword S_INTERPOLATION_LONGCHAR: %s"
												 " (S_LINEAR or S_BEZIER3)",
					value);
	}
	memcpy(pointer, &interpolation, sizeof(enum S_interpol));
	return RH_OK;
}
/* ------- end -------------------- set_S_interpolation_longchar.c --- */

/* ------- begin ------------------- set_S_interpolation_stokes.c --- */

rh_status set_S_interpolation_stokes(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "set_S_interpolation_stokes";

	enum S_interpol_stokes interpolation;

	if (!strcmp(value, "DELO_BEZIER3"))
		interpolation = DELO_BEZIER3;
	else if (!strcmp(value, "DELO_PARABOLIC")) {
		return Fail(rh, RH_E_INPUT, routineName, "S_INTERPOLATION_STOKES = DELO_PARABOLIC has been"
												 " removed:\n  the quadratic interpolation is not monotonic. Use"
												 " DELO_BEZIER3");
	} else {
		return Fail(rh, RH_E_INPUT, routineName, "Invalid value for keyword S_INTERPOLATION_STOKES: %s", value);
	}
	memcpy(pointer, &interpolation, sizeof(enum S_interpol_stokes));
	return RH_OK;
}
/* ------- end --------------------- set_S_interpolation_stokes.c --- */

/* ------- begin ------------------- setPRDangle.c ------------------ */

rh_status setPRDangle(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setPRDangle";

	enum PRDangle PRD_angle_dep;

	if (!strcmp(value, "PRD_ANGLE_AVER") || !strcmp(value, "FALSE"))
		PRD_angle_dep = PRD_ANGLE_AVER;
	else if (!strcmp(value, "PRD_ANGLE_APPROX"))
		PRD_angle_dep = PRD_ANGLE_APPROX;
	else if (!strcmp(value, "PRD_ANGLE_DEP"))
		PRD_angle_dep = PRD_ANGLE_DEP;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "Invalid value for keyword PRD_ANGLE_DEP: %s", value);
	}
	memcpy(pointer, &PRD_angle_dep, sizeof(enum_t));
	return RH_OK;
}
/* ------- end ---------------------------- setPRDangle.c ----------- */

/* ------- begin -------------------------- setstartValue.c --------- */

rh_status setstartValue(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setStartValue";

	enum solution startvalue;

	if (!strcmp(value, "NEW_J"))
		startvalue = NEW_J;
	else if (!strcmp(value, "OLD_J"))
		startvalue = OLD_J;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "Invalid value for keyword STARTING_J: %s", value);
	}

	memcpy(pointer, &startvalue, sizeof(enum_t));
	return RH_OK;
}
/* ------- end ---------------------------- setstartValue.c --------- */

/* ------- begin -------------------------- setnesolution.c --------- */

rh_status setnesolution(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setnesolution";

	enum ne_solution nesolution;

	if (!strcmp(value, "NONE"))
		nesolution = NONE;
	else if (!strcmp(value, "ONCE"))
		nesolution = ONCE;
	else if (!strcmp(value, "ITERATION")) {
		nesolution = ITERATION;
	} else {
		return Fail(rh, RH_E_INPUT, routineName, "Invalid value for keyword SOLVE_NE: %s", value);
	}

	memcpy(pointer, &nesolution, sizeof(enum_t));
	return RH_OK;
}
/* ------- end ---------------------------- setnesolution.c --------- */

/* ------- begin -------------------------- setsolver.c ------------- */

rh_status setsolver(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setsolver";

	enum solver_type solver;

	if (!strcmp(value, "NG"))
		solver = SOLVER_NG;
	else if (!strcmp(value, "FIXED_POINT"))
		solver = SOLVER_FIXED_POINT;
	else if (!strcmp(value, "ANDERSON"))
		solver = SOLVER_ANDERSON;
	else if (!strcmp(value, "NEWTON_KRYLOV"))
		solver = SOLVER_NEWTON_KRYLOV;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "Invalid value for keyword SOLVER: %s\n"
												 " Valid options are NG, FIXED_POINT, ANDERSON and"
												 " NEWTON_KRYLOV",
					value);
	}

	memcpy(pointer, &solver, sizeof(enum_t));
	return RH_OK;
}
/* ------- end ---------------------------- setsolver.c ------------- */

/* ------- begin -------------------------- solverName.c ------------ */

const char *solverName(enum solver_type solver)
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
/* ------- end ---------------------------- solverName.c ------------ */

/* ------- begin -------------------------- setSolverVariables.c ---- */

rh_status setSolverVariables(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setSolverVariables";

	enum solver_variables variables = VARIABLES_LOG;

	/* --- ANDERSON_VARIABLES and NEWTON_VARIABLES --  -------------- */

	if (!strcmp(value, "LOG"))
		variables = VARIABLES_LOG;
	else if (!strcmp(value, "RELATIVE"))
		variables = VARIABLES_RELATIVE;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "Invalid value for keyword ANDERSON_VARIABLES or"
												 " NEWTON_VARIABLES: %s\n Valid options are LOG and RELATIVE",
					value);
	}
	memcpy(pointer, &variables, sizeof(enum_t));
	return RH_OK;
}
/* ------- end ---------------------------- setSolverVariables.c ---- */

/* ------- begin -------------------------- setAndersonCoefficients.c */

rh_status setAndersonCoefficients(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setAndersonCoefficients";

	enum anderson_coefficients coefficients = ANDERSON_GLOBAL;

	if (!strcmp(value, "GLOBAL"))
		coefficients = ANDERSON_GLOBAL;
	else if (!strcmp(value, "PER_BLOCK"))
		coefficients = ANDERSON_PER_BLOCK;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "Invalid value for keyword ANDERSON_COEFFICIENTS: %s\n"
												 " Valid options are GLOBAL and PER_BLOCK",
					value);
	}
	memcpy(pointer, &coefficients, sizeof(enum_t));
	return RH_OK;
}
/* ------- end ---------------------------- setAndersonCoefficients.c */

/* ------- begin -------------------------- setBgOperator.c --------- */

rh_status setBgOperator(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setBgOperator";

	enum bg_operator op = BG_OPERATOR_TRIDIAGONAL;

	if (!strcmp(value, "TRIDIAGONAL"))
		op = BG_OPERATOR_TRIDIAGONAL;
	else if (!strcmp(value, "DIAGONAL"))
		op = BG_OPERATOR_DIAGONAL;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "Invalid value for keyword BACKGROUND_OPERATOR: %s\n"
												 " Valid options are TRIDIAGONAL and DIAGONAL",
					value);
	}
	memcpy(pointer, &op, sizeof(enum_t));
	return RH_OK;
}
/* ------- end ---------------------------- setBgOperator.c --------- */

/* ------- begin -------------------------- setAndersonExtrapolate.c - */

rh_status setAndersonExtrapolate(RHState *rh, char *value, void *pointer)
{
	const char routineName[] = "setAndersonExtrapolate";

	enum anderson_extrapolate extrapolate = EXTRAPOLATE_ALL;

	/* --- Which blocks of the state Anderson extrapolates (S-11 in
		   docs/SOLVER.md); the others take G's value -- ----------- */

	if (!strcmp(value, "ALL"))
		extrapolate = EXTRAPOLATE_ALL;
	else if (!strcmp(value, "POPULATIONS"))
		extrapolate = EXTRAPOLATE_POPULATIONS;
	else if (!strcmp(value, "POPULATIONS_RHO"))
		extrapolate = EXTRAPOLATE_POPULATIONS_RHO;
	else {
		return Fail(rh, RH_E_INPUT, routineName, "Invalid value for keyword ANDERSON_EXTRAPOLATE: %s\n"
												 " Valid options are ALL, POPULATIONS and POPULATIONS_RHO",
					value);
	}
	memcpy(pointer, &extrapolate, sizeof(enum_t));
	return RH_OK;
}
/* ------- end ---------------------------- setAndersonExtrapolate.c - */
