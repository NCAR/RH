/* ------- file: -------------------------- readkurucz.c ------------

	   Version:       rh1.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Fri Apr 29 03:56:49 2011 --

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atomweights.h"
#include "atmos.h"
#include "geometry.h" /* src/geometry/plane1d */
#include "error.h"
#include "program.h"
#include "inputs.h"
#include "constant.h"
#include "state.h"

#define COMMENT_CHAR "*"

/* --- Function prototypes --                          -------------- */

void writeMULTIatmos(Geometry *geometry, RHAtmos *atmos,
					 char *modelName);

/* --- Global variables --                             -------------- */

static RHState rh_state = RH_STATE_INIT(ONE_D_PLANE, NULL, NULL);
RHState *const rh       = &rh_state;

/* ------- begin -------------------------- readKurucz.c ------------ */

int main(int argc, char *argv[])
{
	register int n, k;

	char   line[MAX_LINE_SIZE], *sread;
	int    Nread, no;
	double Teff, abundscale, logabundH, pressure, Rosseland_opac, rad_acc;

	RHAtmos  atmos;
	Geometry geometry;
	Element *element;
	FILE    *fp_Kurucz;

	rh->commandline.logfile = stderr;

	if (argc < 2) {
		fprintf(stderr, "Usage : %s  model.Kurucz [MULTI_name]\n\n",
				(char *) argv[0]);
		exit(0);
	}

	rh->model.Nelem    = sizeof(atomweight) / sizeof(struct AtomWeight);
	rh->model.elements = (Element *) malloc(rh->model.Nelem * sizeof(Element));

	for (n = 0; n < rh->model.Nelem; n++) {
		element = &rh->model.elements[n];
		strcpy(element->ID, atomweight[n].ID);
		element->weight = atomweight[n].weight;
	}

	if ((fp_Kurucz = fopen(argv[1], "r")) == NULL) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Unable to open input file %s",
			  (char *) argv[1]);
	}

	sread = fgets(line, MAX_LINE_SIZE, fp_Kurucz);
	if (sread == NULL) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Unexpected end of input file %s", argv[1]);
	}
	Nread = sscanf(line, " TEFF %lf GRAVITY %lf", &Teff, &atmos.gravity);
	if (Nread != 2) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Malformed input line:\n %.200s", line);
	}
	atmos.gravity = POW10(atmos.gravity);

	sread = fgets(line, MAX_LINE_SIZE, fp_Kurucz);
	if (sread == NULL) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Unexpected end of input file %s", argv[1]);
	}
	strncpy(atmos.ID, line + 5, ATMOS_ID_WIDTH);
	atmos.ID[ATMOS_ID_WIDTH - 1] = '\0';

	for (n = 0; n < 3; n++) {
		sread = fgets(line, MAX_LINE_SIZE, fp_Kurucz);
		if (sread == NULL) {
			Error(rh, ERROR_LEVEL_2, argv[0], "Unexpected end of input file %s", argv[1]);
		}
	}
	Nread = sscanf(line,
				   "ABUNDANCE SCALE %lf ABUNDANCE CHANGE %d %lf %d %lf",
				   &abundscale, &no, &rh->model.elements[0].abund,
				   &no, &rh->model.elements[1].abund);
	if (Nread != 5) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Malformed input line:\n %.200s", line);
	}

	if (abundscale != 1.0) {
		Warning(rh, argv[0], "Use METALICITY = %f in keyword.input\n",
				log10(abundscale));
	}

	for (n = 2; n < 98; n += 6) {
		sread = fgets(line, MAX_LINE_SIZE, fp_Kurucz);
		if (sread == NULL) {
			Error(rh, ERROR_LEVEL_2, argv[0], "Unexpected end of input file %s", argv[1]);
		}
		Nread = sscanf(line,
					   "ABUNDANCE CHANGE %d %lf %d %lf %d %lf %d %lf %d %lf %d %lf",
					   &no, &rh->model.elements[n].abund,
					   &no, &rh->model.elements[n + 1].abund,
					   &no, &rh->model.elements[n + 2].abund,
					   &no, &rh->model.elements[n + 3].abund,
					   &no, &rh->model.elements[n + 4].abund,
					   &no, &rh->model.elements[n + 5].abund);
		if (Nread != 12) {
			Error(rh, ERROR_LEVEL_2, argv[0], "Malformed input line:\n %.200s", line);
		}
	}
	sread = fgets(line, MAX_LINE_SIZE, fp_Kurucz);
	if (sread == NULL) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Unexpected end of input file %s", argv[1]);
	}
	Nread = sscanf(line, "ABUNDANCE CHANGE %d %lf",
				   &no, &rh->model.elements[98].abund);
	if (Nread != 2) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Malformed input line:\n %.200s", line);
	}

	logabundH                   = log10(rh->model.elements[0].abund);
	rh->model.elements[0].abund = 12.0;
	rh->model.elements[1].abund = log10(rh->model.elements[1].abund) - logabundH;
	for (n = 2; n < rh->model.Nelem; n++)
		rh->model.elements[n].abund -= logabundH;

	sread = fgets(line, MAX_LINE_SIZE, fp_Kurucz);
	if (sread == NULL) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Unexpected end of input file %s", argv[1]);
	}
	Nread = sscanf(line, "READ DECK6 %d", &geometry.grid->Ndep);
	if (Nread != 1) {
		Error(rh, ERROR_LEVEL_2, argv[0], "Malformed input line:\n %.200s", line);
	}
	atmos.Nspace = geometry.grid->Ndep;

	geometry.grid->scale = COLUMN_MASS;
	geometry.grid->cmass = (double *) malloc(geometry.grid->Ndep * sizeof(double));
	atmos.T              = (double *) malloc(geometry.grid->Ndep * sizeof(double));
	atmos.ne             = (double *) malloc(geometry.grid->Ndep * sizeof(double));
	geometry.grid->vel   = (double *) calloc(geometry.grid->Ndep, sizeof(double));
	atmos.vturb          = (double *) malloc(geometry.grid->Ndep * sizeof(double));

	for (k = 0; k < geometry.grid->Ndep; k++) {
		sread = fgets(line, MAX_LINE_SIZE, fp_Kurucz);
		if (sread == NULL) {
			Error(rh, ERROR_LEVEL_2, argv[0], "Unexpected end of input file %s", argv[1]);
		}
		Nread = sscanf(line, "%lf %lf %lf %lf %lf %lf %lf",
					   &geometry.grid->cmass[k], &atmos.T[k], &pressure,
					   &atmos.ne[k], &Rosseland_opac, &rad_acc, &atmos.vturb[k]);
		if (Nread != 7) {
			Error(rh, ERROR_LEVEL_2, argv[0], "Malformed input line:\n %.200s", line);
		}

		atmos.vturb[k] *= CM_TO_M;
	}
	atmos.H_LTE = TRUE;

	atmos.B = NULL;

	fclose(fp_Kurucz);
	if (argc == 1)
		writeMULTIatmos(&geometry, &atmos, NULL);
	else
		writeMULTIatmos(&geometry, &atmos, argv[2]);
}
/* ------- end ---------------------------- readKurucz.c ------------ */
