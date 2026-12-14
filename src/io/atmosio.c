/* ------- file: -------------------------- atmosio.c ---------------

	   The atmosphere, the magnetic field and the boundary radiation of
	   a run (Q-74 c, library rh_io): the MULTI text atmosphere of 1-D,
	   the XDR atmospheres of 2-D and 3-D, the magnetic field file and
	   the irradiation files, parsed into the plain structures of
	   atmosio.h. The formats and the parsing code are those of the
	   readers that were in the geometries (multiatmos.c, the two
	   readatmos_xdr.c, readb_xdr.c); the geometries build the
	   atmosphere from the parsed values where they read it before, in
	   the units of the file converted there.

	   What is checked here is what the stream decides (the structure
	   of the file, the number of items, the NHydr that says how much
	   to read); what is checked of the values (the depth scale, the
	   boundary values, the monotonicity of the grid) is the build's.
	   An atmosphere file that cannot be opened is an error here, as
	   it always was (rule R does not apply: the atmosphere is always
	   needed).

	   --------------------------                      ----------RH-- */

#include <ctype.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <sys/types.h>
#include <sys/stat.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "atmosio.h"

#define MULTI_COMMENT_CHAR "*"

/* ------- begin -------------------------- atmosReader.c ----------- */

void atmosReaderInit(AtmosReader *ctx)
{
	memset(ctx, 0, sizeof(*ctx));
}

void atmosReaderClose(AtmosReader *ctx)
{
	if (ctx->xdrOpen) xdr_destroy(&ctx->xdrs);
	ctx->xdrOpen = FALSE;
	if (ctx->fp != NULL) fclose(ctx->fp);
	ctx->fp = NULL;
	/* the plan belongs to the atmosphere that the build made (written there),
	   not to the stream: a failed parse leaves it as it was */
}
/* ------- end ---------------------------- atmosReader.c ----------- */

/* ------- begin -------------------------- freeAtmosData.c --------- */

static void freeRows(RHState *rh, double ***m)
{
	if (*m != NULL) freeMatrix(rh, (void **) *m);
	*m = NULL;
}

void freeFieldData(FieldData *field)
{
	free(field->B);
	free(field->gamma_B);
	free(field->chi_B);
	memset(field, 0, sizeof(*field));
}

void freeAtmosData(RHState *rh, AtmosData *ad)
{
	Atmos1DData *d1 = &ad->u.d1;
	Atmos2DData *d2 = &ad->u.d2;
	Atmos3DData *d3 = &ad->u.d3;

	switch (ad->topology) {
	case ONE_D_PLANE:
		free(d1->dscale);
		free(d1->T);
		free(d1->ne);
		free(d1->vel);
		free(d1->vturb);
		freeRows(rh, &d1->nH);
		break;
	case TWO_D_PLANE:
		free(d2->dx);
		free(d2->z);
		free(d2->T);
		free(d2->ne);
		free(d2->vturb);
		free(d2->vx);
		free(d2->vz);
		freeRows(rh, &d2->nH);
		break;
	case THREE_D_PLANE:
		free(d3->z);
		free(d3->T);
		free(d3->ne);
		free(d3->vturb);
		free(d3->vx);
		free(d3->vy);
		free(d3->vz);
		freeRows(rh, &d3->nH);
		break;
	default:
		break;
	}
	freeFieldData(&ad->field);
	memset(&ad->u, 0, sizeof(ad->u));
}

void freeBoundaryData(RHState *rh, BoundaryData *bd)
{
	freeRows(rh, &bd->Itop);
	freeRows(rh, &bd->Ibottom);
	freeRows(rh, &bd->Ileft);
	freeRows(rh, &bd->Iright);
}
/* ------- end ---------------------------- freeAtmosData.c --------- */

/* ------- begin -------------------------- parseAtmos1D.c ---------- */

rh_status parseAtmos1D(RHState *rh, AtmosReader *ctx, Atmos1DData *d)
{
	const char   routineName[] = "MULTIatmos";
	register int k;

	char      inputLine[MAX_LINE_SIZE], IDTok[FIELD_SCRATCH_SIZE], scaleTok[FIELD_SCRATCH_SIZE];
	int       Nread, nScale, Ndep, Nrequired, checkPoint, length;
	FILE     *fp_atmos;
	rh_status result = RH_OK;

	memset(d, 0, sizeof(*d));
	atmosReaderClose(ctx);

	/* --- Open the input file for model atmosphere in MULTI format - - */

	if ((fp_atmos = fopen(rh->options->input.atmos_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", rh->options->input.atmos_input);
	}

	/* --- Read atmos ID, scale type, gravity, and number of depth
		   points --                                       ------------ */

	RH_TRY_GOTO(result, failed, getLine(rh, fp_atmos, rh->options->input.atmos_input, MULTI_COMMENT_CHAR, inputLine));
	Nread = sscanf(inputLine, SCAN_FIELD, IDTok);
	if (Nread == 1)
		RH_TRY_GOTO(result, failed, copyToken(rh, routineName, rh->options->input.atmos_input, "atmosphere ID", d->ID, sizeof(d->ID), IDTok));

	RH_TRY_GOTO(result, failed, getLine(rh, fp_atmos, rh->options->input.atmos_input, MULTI_COMMENT_CHAR, inputLine));
	nScale = sscanf(inputLine, SCAN_FIELD, scaleTok);
	Nread += nScale;
	if (nScale == 1)
		RH_TRY_GOTO(result, failed, copyToken(rh, routineName, rh->options->input.atmos_input, "depth scale type", d->scaleStr, sizeof(d->scaleStr), scaleTok));
	RH_TRY_GOTO(result, failed, getLine(rh, fp_atmos, rh->options->input.atmos_input, MULTI_COMMENT_CHAR, inputLine));
	Nread += sscanf(inputLine, "%lf", &d->gravity);
	RH_TRY_GOTO(result, failed, getLine(rh, fp_atmos, rh->options->input.atmos_input, MULTI_COMMENT_CHAR, inputLine));
	Nread += sscanf(inputLine, "%d", &d->Ndep);
	RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 4, routineName, checkPoint = 1));

	Ndep = d->Ndep;

	/* --- The columns of the depth points --              ------------ */

	d->T      = (double *) mallocOrAbort(Ndep * sizeof(double));
	d->ne     = (double *) mallocOrAbort(Ndep * sizeof(double));
	d->vturb  = (double *) mallocOrAbort(Ndep * sizeof(double));
	d->vel    = (double *) mallocOrAbort(Ndep * sizeof(double));
	d->dscale = (double *) mallocOrAbort(Ndep * sizeof(double));
	for (k = 0; k < Ndep; k++) {
		RH_TRY_GOTO(result, failed, getLine(rh, fp_atmos, rh->options->input.atmos_input, MULTI_COMMENT_CHAR, inputLine));
		Nread = sscanf(inputLine, "%lf %lf %lf %lf %lf",
					   &d->dscale[k], &d->T[k], &d->ne[k],
					   &d->vel[k], &d->vturb[k]);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 5, routineName, checkPoint = 2));
	}

	/* --- Read Hydrogen populations if present --       -------------- */

	d->nH = matrix_double(rh, N_HYDROGEN_MULTI, Ndep);
	for (k = 0; k < Ndep; k++) {
		RH_TRY_GOTO(result, failed, getLineOrEOF(rh, fp_atmos, rh->options->input.atmos_input, MULTI_COMMENT_CHAR, inputLine, &length));
		if (length == EOF) break;
		Nread = sscanf(inputLine, "%lf %lf %lf %lf %lf %lf",
					   &d->nH[0][k], &d->nH[1][k], &d->nH[2][k],
					   &d->nH[3][k], &d->nH[4][k], &d->nH[5][k]);
		RH_TRY_GOTO(result, failed, checkNread(rh, Nread, Nrequired = 6, routineName, checkPoint = 3));
	}
	if (k > 0 && k < Ndep) {
		result = Fail(rh, RH_E_DATA, routineName, "Reached end of input file %s before all data was read",
					  rh->options->input.atmos_input);
		goto failed;
	}
	d->NnH = k;

	fclose(fp_atmos);
	return RH_OK;

	/* --- A failure closes the file and frees what was made -- ------ */

failed:
	fclose(fp_atmos);
	free(d->dscale);
	free(d->T);
	free(d->ne);
	free(d->vturb);
	free(d->vel);
	freeRows(rh, &d->nH);
	memset(d, 0, sizeof(*d));
	return result;
}
/* ------- end ---------------------------- parseAtmos1D.c ---------- */

/* ------- begin -------------------------- parseAtmos2D.c ---------- */

/* --- The identification of an XDR atmosphere: the name of the file
	   and its last modification date -- --------------------------- */

static void atmosID(RHState *rh, char *ID)
{
	char       *filename;
	struct stat statBuffer;

	stat(rh->options->input.atmos_input, &statBuffer);
	if ((filename = strrchr(rh->options->input.atmos_input, '/')) != NULL)
		filename++;
	else
		filename = rh->options->input.atmos_input;
	/* --- The ID holds ATMOS_ID_WIDTH - 1 characters: a longer name is cut
		   (not the date after it), B-95 -- ------------------------- */

	/* --- The time as asctime gave it (cut to its 24 characters, without
		   the newline): "Thu Dec  3 14:07:21 2026", day and month in the
		   C locale (the program never calls setlocale). asctime and
		   localtime share static buffers between threads (Q-91) -- --- */

	{
		struct tm tmBuf;
		char      when[32] = "";

		if (localtime_r(&statBuffer.st_mtime, &tmBuf) == NULL ||
			strftime(when, sizeof when, "%a %b %e %H:%M:%S %Y", &tmBuf) == 0)
			when[0] = '\0';
		snprintf(ID, ATMOS_ID_WIDTH, "%.*s (%.24s)", ATMOS_ID_WIDTH - 1 - 3 - 24, filename, when);
	}
}

rh_status parseAtmos2D(RHState *rh, AtmosReader *ctx, Atmos2DData *d)
{
	const char routineName[] = "readAtmos";

	int       result, Nx, Nz, Nspace;
	XDR      *xdrs;
	rh_status status;

	memset(d, 0, sizeof(*d));
	atmosReaderClose(ctx);

	/* --- Open input file for model atmosphere --       -------------- */

	if ((ctx->fp = fopen(rh->options->input.atmos_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", rh->options->input.atmos_input);
	}
	/* --- Construct atmosID from filename and last modification date - */

	atmosID(rh, d->ID);

	xdrs = &ctx->xdrs;
	xdrstdio_create(xdrs, ctx->fp, XDR_DECODE);
	ctx->xdrOpen = TRUE;

	/* --- Read size of horizontal and vertical grids, --  ------------ */

	result = xdr_int(xdrs, &d->Nx);
	result &= xdr_int(xdrs, &d->Nz);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read grid size from file %s", rh->options->input.atmos_input);
		goto failed;
	}
	Nx     = d->Nx;
	Nz     = d->Nz;
	Nspace = Nx * Nz;

	/* --- Number of hydrogen levels to be used in background -- ------ */

	result = xdr_int(xdrs, &d->NHydr);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read NHydr from file %s", rh->options->input.atmos_input);
		goto failed;
	}
	if (d->NHydr < 2 && !rh->atmos->H_LTE) {
		status = Fail(rh, RH_E_DATA, routineName, "NHydr has to be at least 2, not %d to run with\n"
												  " NLTE hydrogen populations in background\n",
					  d->NHydr);
		goto failed;
	}

	/* --- The boundary conditions --                      ------------ */

	result = xdr_vector(xdrs, (char *) d->bc, 3,
						sizeof(int), (xdrproc_t) rh_xdr_int);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read boundary conditions from file %s", rh->options->input.atmos_input);
		goto failed;
	}

	/* --- The increments in x --                          -------------- */

	d->dx  = (double *) mallocOrAbort(Nx * sizeof(double));
	result = xdr_vector(xdrs, (char *) d->dx, Nx,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read x grid from file %s", rh->options->input.atmos_input);
		goto failed;
	}

	/* --- Vertical grid --                              -------------- */

	d->z   = (double *) mallocOrAbort(Nz * sizeof(double));
	result = xdr_vector(xdrs, (char *) d->z, Nz,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read z grid from file %s", rh->options->input.atmos_input);
		goto failed;
	}

	/* --- The atmospheric physics --                      ------------ */

	d->T     = (double *) mallocOrAbort(Nspace * sizeof(double));
	d->ne    = (double *) mallocOrAbort(Nspace * sizeof(double));
	d->vturb = (double *) mallocOrAbort(Nspace * sizeof(double));
	d->vx    = (double *) mallocOrAbort(Nspace * sizeof(double));
	d->vz    = (double *) mallocOrAbort(Nspace * sizeof(double));

	/* --- Read quantities from atmosFile --               ------------ */

	result = xdr_vector(xdrs, (char *) d->T, Nspace,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(xdrs, (char *) d->ne, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(xdrs, (char *) d->vturb, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(xdrs, (char *) d->vx, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(xdrs, (char *) d->vz, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read atmospheric quantities from file %s", rh->options->input.atmos_input);
		goto failed;
	}

	/* --- Finally, the hydrogen densities --            -------------- */

	d->nH  = matrix_double(rh, d->NHydr, Nspace);
	result = xdr_vector(xdrs, (char *) d->nH[0], d->NHydr * Nspace,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read hydrogen density from file %s", rh->options->input.atmos_input);
		goto failed;
	}
	return RH_OK;

	/* --- A failure destroys the XDR stream, closes the file and
		   frees what was made (on success the boundary parser reads
		   on and closes it) --                          -------------- */

failed:
	atmosReaderClose(ctx);
	{
		AtmosData ad;

		memset(&ad, 0, sizeof(ad));
		ad.topology = TWO_D_PLANE;
		ad.u.d2     = *d;
		freeAtmosData(rh, &ad);
	}
	memset(d, 0, sizeof(*d));
	return status;
}
/* ------- end ---------------------------- parseAtmos2D.c ---------- */

/* ------- begin -------------------------- parseAtmos3D.c ---------- */

rh_status parseAtmos3D(RHState *rh, AtmosReader *ctx, Atmos3DData *d)
{
	const char routineName[] = "readAtmos";

	int       result, Nx, Ny, Nplane, Nz, Nspace;
	XDR      *xdrs;
	rh_status status;

	memset(d, 0, sizeof(*d));
	atmosReaderClose(ctx);

	/* --- Open input file for atmospheric model --        ------------ */

	if ((ctx->fp = fopen(rh->options->input.atmos_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", rh->options->input.atmos_input);
	}
	/* --- Construct atmosID from filename and last modification date - */

	atmosID(rh, d->ID);

	xdrs = &ctx->xdrs;
	xdrstdio_create(xdrs, ctx->fp, XDR_DECODE);
	ctx->xdrOpen = TRUE;

	/* --- Read size of horizontal and vertical grids --   ------------ */

	result = xdr_int(xdrs, &d->Nx);
	result &= xdr_int(xdrs, &d->Ny);
	result &= xdr_int(xdrs, &d->Nz);

	result &= xdr_int(xdrs, &d->NHydr);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read grid size and NHydr from file %s", rh->options->input.atmos_input);
		goto failed;
	}
	if (d->NHydr < 2 && !rh->atmos->H_LTE) {
		status = Fail(rh, RH_E_DATA, routineName, "NHydr has to be at least 2, not %d to run with"
												  " NLTE hydrogen populations in background\n",
					  d->NHydr);
		goto failed;
	}
	Nx     = d->Nx;
	Ny     = d->Ny;
	Nz     = d->Nz;
	Nplane = Nx * Ny;
	Nspace = Nplane * Nz;

	/* --- The boundary conditions --                      ------------ */

	result = xdr_vector(xdrs, (char *) d->bc, 2,
						sizeof(int), (xdrproc_t) rh_xdr_int);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read boundary conditions from file %s", rh->options->input.atmos_input);
		goto failed;
	}

	/* --- Get horizontal grid spacing and vertical stratification --  */

	result = xdr_double(xdrs, &d->dx);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read dx from file %s", rh->options->input.atmos_input);
		goto failed;
	}
	result = xdr_double(xdrs, &d->dy);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read dy from file %s", rh->options->input.atmos_input);
		goto failed;
	}

	d->z   = (double *) mallocOrAbort(Nz * sizeof(double));
	result = xdr_vector(xdrs, (char *) d->z, Nz,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read z grid from file %s", rh->options->input.atmos_input);
		goto failed;
	}

	/* --- The atmospheric physics --                    -------------- */

	d->T     = (double *) mallocOrAbort(Nspace * sizeof(double));
	d->ne    = (double *) mallocOrAbort(Nspace * sizeof(double));
	d->vturb = (double *) mallocOrAbort(Nspace * sizeof(double));

	result = xdr_vector(xdrs, (char *) d->T, Nspace,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(xdrs, (char *) d->ne, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(xdrs, (char *) d->vturb, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read atmospheric quantities from file %s", rh->options->input.atmos_input);
		goto failed;
	}

	d->vx = (double *) mallocOrAbort(Nspace * sizeof(double));
	d->vy = (double *) mallocOrAbort(Nspace * sizeof(double));
	d->vz = (double *) mallocOrAbort(Nspace * sizeof(double));

	result = xdr_vector(xdrs, (char *) d->vx, Nspace,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(xdrs, (char *) d->vy, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	result &= xdr_vector(xdrs, (char *) d->vz, Nspace,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read velocities from file %s", rh->options->input.atmos_input);
		goto failed;
	}

	/* --- Finally, get the hydrogen density --          -------------- */

	d->nH  = matrix_double(rh, d->NHydr, Nspace);
	result = xdr_vector(xdrs, (char *) d->nH[0], d->NHydr * Nspace,
						sizeof(double), (xdrproc_t) rh_xdr_double);
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read hydrogen density from file %s", rh->options->input.atmos_input);
		goto failed;
	}
	return RH_OK;

failed:
	atmosReaderClose(ctx);
	{
		AtmosData ad;

		memset(&ad, 0, sizeof(ad));
		ad.topology = THREE_D_PLANE;
		ad.u.d3     = *d;
		freeAtmosData(rh, &ad);
	}
	memset(d, 0, sizeof(*d));
	return status;
}
/* ------- end ---------------------------- parseAtmos3D.c ---------- */

/* ------- begin -------------------------- readB.c ----------------- */

/* --- Reads the atmospheric magnetic field: the absolute value of the
	   field, and the angles gamma (the angle of the field with the
	   normal direction to the atmosphere) and chi (the angle of the
	   field with the positive x-axis, measured counter-clockwise).

 Note: Magnetic field strength should be given in Tesla (1 T = 10^4 Gauss)
	   Angles should be given in radians.

	   XDR (external data representation), or native binary for
	   XDR_ENDIAN = FALSE. --                          -------------- */

rh_status readB(RHState *rh, int Nspace, FieldData *field)
{
	const char routineName[] = "readB";

	bool_t    result = TRUE;
	size_t    recordsize;
	FILE     *fp_stokes;
	XDR       xdrs;
	rh_status status;

	/* --- field->present: whether a magnetic field was read -- ------- */

	memset(field, 0, sizeof(*field));
	if (!strcmp(rh->options->input.Stokes_input, "none")) return RH_OK;

	if ((fp_stokes = fopen(rh->options->input.Stokes_input, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", rh->options->input.Stokes_input);
	}

	field->B       = (double *) mallocOrAbort(Nspace * sizeof(double));
	field->gamma_B = (double *) mallocOrAbort(Nspace * sizeof(double));
	field->chi_B   = (double *) mallocOrAbort(Nspace * sizeof(double));

	if (rh->options->input.xdr_endian) {
		xdrstdio_create(&xdrs, fp_stokes, XDR_DECODE);

		result &= xdr_vector(&xdrs, (char *) field->B, Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) field->gamma_B, Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(&xdrs, (char *) field->chi_B, Nspace,
							 sizeof(double), (xdrproc_t) rh_xdr_double);

		xdr_destroy(&xdrs);
	} else {
		recordsize = Nspace;

		result &= (fread(field->B, sizeof(double), recordsize,
						 fp_stokes) == recordsize);
		result &= (fread(field->gamma_B, sizeof(double), recordsize,
						 fp_stokes) == recordsize);
		result &= (fread(field->chi_B, sizeof(double), recordsize,
						 fp_stokes) == recordsize);
	}
	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to read from input file %s",
					  rh->options->input.Stokes_input);
		fclose(fp_stokes);
		freeFieldData(field);
		return status;
	}
	fclose(fp_stokes);
	field->present = TRUE;
	return RH_OK;
}
/* ------- end ---------------------------- readB.c ----------------- */

/* ------- begin -------------------------- parseBoundary.c --------- */

/* --- The irradiation at the top of a 1-D atmosphere: Nspect x Nrays
	   doubles in a file of its own (ATMOS_ITOP), XDR -- ------------ */

rh_status parseBoundary1D(RHState *rh, int Nspect, int Nrays, BoundaryData *bd)
{
	const char routineName[] = "getBoundary";

	bool_t result = TRUE;
	FILE  *fp_Itop;
	XDR    xdrs;

	memset(bd, 0, sizeof(*bd));

	/* --- Open input file for irradiation at TOP --     -------------- */

	if ((fp_Itop = fopen(rh->options->input.Itop, "r")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open inputfile %s", rh->options->input.Itop);
	}
	bd->Itop = matrix_double(rh, Nspect, Nrays);
	xdrstdio_create(&xdrs, fp_Itop, XDR_DECODE);

	result &= xdr_vector(&xdrs, (char *) bd->Itop[0],
						 Nspect * Nrays,
						 sizeof(double), (xdrproc_t) rh_xdr_double);
	xdr_destroy(&xdrs);
	fclose(fp_Itop);
	if (!result) {
		freeBoundaryData(rh, bd);
		return Fail(rh, RH_E_DATA, routineName, "Unable to read irradiation data at TOP of atmosphere");
	}
	return RH_OK;
}

/* --- The rest of a 2-D atmosphere file, after the atmosphere data:
	   Itop and Ibottom (Nspect x Nx) if irradiated, and for FIXED
	   horizontal boundaries Ileft and Iright (Nspect x Nz); the
	   context is closed (the file is read) -- ----------------------- */

static rh_status noOpenAtmosphere(RHState *rh, const char *routineName)
{
	return Fail(rh, RH_E_STATE, routineName,
				"The atmosphere file %s is not open: the boundary radiation follows the atmosphere data in the same file",
				rh->options->input.atmos_input);
}

rh_status parseBoundary2D(RHState *rh, AtmosReader *ctx, int Nspect, BoundaryData *bd)
{
	const char routineName[] = "getBoundary";

	bool_t        result = TRUE;
	int           Nx = ctx->plan.Nhoriz, Nz = ctx->plan.Nvert;
	XDR          *xdrs = &ctx->xdrs;
	BoundaryPlan *plan = &ctx->plan;

	memset(bd, 0, sizeof(*bd));
	if (!ctx->xdrOpen) return noOpenAtmosphere(rh, routineName);

	/* --- Read boundary conditions and irradiation. First VERTICAL
		   boundary conditions --                        -------------- */

	if (plan->top) {
		bd->Itop = matrix_double(rh, Nspect, Nx);
		result &= xdr_vector(xdrs, (char *) bd->Itop[0], Nspect * Nx,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	if (plan->bottom) {
		bd->Ibottom = matrix_double(rh, Nspect, Nx);
		result &= xdr_vector(xdrs, (char *) bd->Ibottom[0], Nspect * Nx,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	/* --- Get the HORIZONTAL boundary conditions --        ----------- */

	if (plan->left_right) {
		bd->Ileft  = matrix_double(rh, Nspect, Nz);
		bd->Iright = matrix_double(rh, Nspect, Nz);

		result &= xdr_vector(xdrs, (char *) bd->Ileft[0], Nspect * Nz,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
		result &= xdr_vector(xdrs, (char *) bd->Iright[0], Nspect * Nz,
							 sizeof(double), (xdrproc_t) rh_xdr_double);
	}
	atmosReaderClose(ctx);
	if (!result) {
		freeBoundaryData(rh, bd);
		return Fail(rh, RH_E_DATA, routineName, "Unable to read proper amount from input atmosphere");
	}
	return RH_OK;
}

rh_status parseBoundary3D(RHState *rh, AtmosReader *ctx, int Nspect, BoundaryData *bd)
{
	const char routineName[] = "getBoundary";

	bool_t        result = TRUE;
	int           Nplane = ctx->plan.Nhoriz;
	XDR          *xdrs   = &ctx->xdrs;
	BoundaryPlan *plan   = &ctx->plan;

	memset(bd, 0, sizeof(*bd));
	if (!ctx->xdrOpen) return noOpenAtmosphere(rh, routineName);

	if (plan->top) {
		bd->Itop = matrix_double(rh, Nspect, Nplane);
		result &= xdr_vector(xdrs, (char *) bd->Itop[0],
							 Nspect * Nplane, sizeof(double),
							 (xdrproc_t) rh_xdr_double);
	}
	if (plan->bottom) {
		bd->Ibottom = matrix_double(rh, Nspect, Nplane);
		result &= xdr_vector(xdrs, (char *) bd->Ibottom[0],
							 Nspect * Nplane, sizeof(double),
							 (xdrproc_t) rh_xdr_double);
	}
	atmosReaderClose(ctx);
	if (!result) {
		freeBoundaryData(rh, bd);
		return Fail(rh, RH_E_DATA, routineName, "Unable to read boundary irradiation from file %s",
					rh->options->input.atmos_input);
	}
	return RH_OK;
}
/* ------- end ---------------------------- parseBoundary.c --------- */
