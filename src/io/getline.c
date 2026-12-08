/* ------- file: -------------------------- getline.c ---------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Dec  9 11:43:18 1999 --

	   --------------------------                      ----------RH-- */

/* --- Routines for reading formatted input files. --  -------------- */

#include <ctype.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- copyToken.c ------------- */

rh_status copyToken(RHState *rh, const char *routineName, const char *file, const char *field,
					char *dest, size_t size, const char *token)
{
	/* --- A token that was read with SCAN_FIELD into a scratch
		   buffer: copied into dest (size characters, NUL included), or
		   an error if it does not fit (B-95), where the sscanf of old
		   overran the buffer -- ------------------------------------ */

	size_t length = strlen(token);

	if (length >= size) {
		return Fail(rh, RH_E_DATA, routineName,
					"%s: %s \"%.*s...\" is too long: at most %zu characters fit", file, field,
					(int) (size < 20 ? size : 20), token, size - 1);
	}
	memcpy(dest, token, length + 1);
	return RH_OK;
}
/* ------- end ---------------------------- copyToken.c ------------- */

/* ------- begin -------------------------- checkNread.c ------------ */

rh_status checkNread(RHState *rh, int Nread, int Nrequired, const char *routineName,
					 int checkPoint)
{
	/* --- Check whether Nread igreater or equal to Nrequired and issue
		   error otherwise --                           --------------- */

	if (Nread < Nrequired) {
		return Fail(rh, RH_E_DATA, routineName, "Unable to read input file\n"
												" At checkpoint %d. Needed at least %d, read %d item%s",
					checkPoint, Nrequired, Nread, (Nread > 1) ? "s" : "");
	}
	return RH_OK;
}
/* ------- end ---------------------------- checkNread.c ------------ */

/* ------- end ---------------------------- UpperCase.c ------------- */

void UpperCase(char *string)
{
	register int n;

	/* --- Change string content to upper case --        -------------- */

	for (n = 0; n < (int) strlen(string); n++)
		string[n] = toupper(string[n]);
}
/* ------- end ---------------------------- UpperCase.c ------------- */
