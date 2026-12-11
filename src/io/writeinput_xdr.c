/* ------- file: -------------------------- writeinput_xdr.c --------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Wed Apr  1 09:43:12 2009 --

	   --------------------------                      ----------RH-- */

/* --- XDR (external data representation) version. --  -------------- */

#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "xdr.h"
#include "state.h"
#include "outputpath.h"

#define INPUT_DOT_OUT "input.out"

/* --- Function prototypes --                          -------------- */

int is_big_endian(void);

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- writeInput.c ------------ */

rh_status writeInput(RHState *rh)
{
	const char routineName[] = "writeInput";
	char       path[OUTPUT_PATH_LENGTH];

	bool_t          result = TRUE, PRD_angle_dep, XRD, big_endian;
	enum StokesMode StokesMode;
	FILE           *fp_out;
	XDR             xdrs;
	rh_status       status = RH_OK;

	if (!strcmp(INPUT_DOT_OUT, "none")) return RH_OK;

	RH_TRY(rhOutputPath(rh, routineName, INPUT_DOT_OUT, path, sizeof(path)));
	if ((fp_out = fopen(path, "w")) == NULL) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to open output file %s",
					path);
	}
	xdrstdio_create(&xdrs, fp_out, XDR_ENCODE);

	PRD_angle_dep = (rh->options->input.PRD_angle_dep && rh->model->NPRDactive > 0);
	XRD           = (rh->options->input.XRD && rh->model->NPRDactive > 0);

	/* --- Write various input parameters to file --     -------------- */

	result &= xdr_bool(&xdrs, &rh->options->input.magneto_optical);
	result &= xdr_bool(&xdrs, &PRD_angle_dep);
	result &= xdr_bool(&xdrs, &XRD);

	result &= xdr_enum(&xdrs, (enum_t *) &rh->options->input.startJ);
	StokesMode = stokesMode(rh); /* as used by the final formal solution */
	result &= xdr_enum(&xdrs, (enum_t *) &StokesMode);

	result &= xdr_double(&xdrs, &rh->options->input.metallicity);

	result &= xdr_bool(&xdrs, &rh->options->input.backgr_pol);

	/* --- Write Endianness of compute architecture so that J can be
		   read properly in the analysis --              -------------- */

	big_endian = is_big_endian();
	result &= xdr_bool(&xdrs, &big_endian);

	if (!result) {
		status = Fail(rh, RH_E_DATA, routineName, "Unable to write proper amount to output file %s",
					  path);
	}
	xdr_destroy(&xdrs);
	fclose(fp_out);
	return status;
}
/* ------- end ---------------------------- writeInput.c ------------ */

/* ------- begin -------------------------- is_big_endian.c --------- */

int is_big_endian(void)
{
	unsigned char *b;
	short          i[1] = {1};

	/* --- Returns 1 if host machine is big endian, 0 otherwise -- ---- */

	b = (unsigned char *) i;
	return (b[0]) ? 0 : 1;
}
/* ------- end ---------------------------- is_big_endian.c --------- */
