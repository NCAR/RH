/* ------- file: -------------------------- readtrujillo.c ----------

	   Version:       rh1.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Tue Apr  4 17:30:52 2000 --

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "geometry.h" /* src/geometry/plane1d */
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "constant.h"
#include "state.h"

#define COMMENT_CHAR     "#"
#define DEGREE_TO_RADIAN 0.017453293
#define GAUSS_TO_TESLA   1.0E-4

/* --- Function prototypes --                          -------------- */

void writeMULTIatmos(Grid *grid, RHAtmos *atmos,
					 char *modelName);

/* --- Global variables --                             -------------- */

RHState *rh; /* rhStateCreate, first in main */

/* ------- begin -------------------------- readTrujillo.c ---------- */

int main(int argc, char *argv[])
{
	if (rhStateCreate(ONE_D_PLANE, NULL, NULL, &rh) != RH_OK) {
		fprintf(stderr, "%s: no memory for the state\n", argv[0]);
		return EXIT_FAILURE;
	}
	register int k;

	char   line[MAX_LINE_SIZE];
	int    Nread;
	double Pe;

	RHAtmos atmos;
	Grid    grid;
	FILE   *fp_Trujillo;

	rh->commandline.logfile = stdout;
	if (argc < 3) {
		fprintf(stderr, "Usage : %s  Trujillo.model  MULTI_name\n\n", argv[0]);
		exit(1);
	}

	if ((fp_Trujillo = fopen(argv[1], "r")) == NULL) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Unable to open input file %s", argv[1]);
	}

	strncpy(atmos.ID, "Atmospheric model from Javier Trujillo Bueno",
			ATMOS_ID_WIDTH);
	atmos.ID[ATMOS_ID_WIDTH - 1] = '\0';

	ExitOnError(rh, getLine(rh, fp_Trujillo, argv[1], COMMENT_CHAR, line));
	Nread = sscanf(line, "%d", &grid.Ndep);
	if (Nread != 1) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Malformed input line:\n %.200s", line);
	}
	atmos.Nspace = grid.Ndep;

	atmos.gravity = POW10(4.44);
	grid.scale    = TAU500;
	grid.tau_ref  = (double *) malloc(grid.Ndep * sizeof(double));

	atmos.T     = (double *) malloc(grid.Ndep * sizeof(double));
	atmos.ne    = (double *) malloc(grid.Ndep * sizeof(double));
	grid.vel    = (double *) malloc(grid.Ndep * sizeof(double));
	atmos.vturb = (double *) malloc(grid.Ndep * sizeof(double));

	atmos.B       = (double *) malloc(grid.Ndep * sizeof(double));
	atmos.gamma_B = (double *) malloc(grid.Ndep * sizeof(double));
	atmos.chi_B   = (double *) malloc(grid.Ndep * sizeof(double));

	for (k = grid.Ndep - 1; k >= 0; k--) {
		ExitOnError(rh, getLine(rh, fp_Trujillo, argv[1], COMMENT_CHAR, line));
		Nread = sscanf(line, "%lf %lf %lf %lf %lf %lf %lf %lf",
					   &grid.tau_ref[k], &atmos.T[k], &Pe, &atmos.vturb[k],
					   &atmos.B[k], &grid.vel[k], &atmos.gamma_B[k],
					   &atmos.chi_B[k]);
		if (Nread != 8) {
			Error(rh, ERROR_LEVEL_2, argv[0], "Malformed input line:\n %.200s", line);
		}

		grid.tau_ref[k] = POW10(grid.tau_ref[k]);
		atmos.ne[k]     = (Pe * ERG_TO_JOULE) / (KBOLTZMANN * atmos.T[k]);

		grid.vel[k] *= CM_TO_M;
		atmos.vturb[k] *= CM_TO_M;

		atmos.B[k] *= GAUSS_TO_TESLA;
		atmos.gamma_B[k] *= DEGREE_TO_RADIAN;
		atmos.chi_B[k] *= DEGREE_TO_RADIAN;
	}
	atmos.H_LTE = TRUE;

	fclose(fp_Trujillo);
	writeMULTIatmos(&grid, &atmos, argv[2]);
	return 0;
}
/* ------- end ---------------------------- readTrujillo.c ---------- */
