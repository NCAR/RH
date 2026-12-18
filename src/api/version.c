/* ------- file: -------------------------- version.c -----------------

	   The version of the library (Q-128): the RH_VERSION it was
	   built with and a string with the commit. Both come from
	   include/rh/rh.h (the number) and the generated rh_version.h
	   (the string, of the same MAJOR.MINOR.PATCH).

	   --------------------------                      ----------RH-- */

#include <rh/rh.h>

#include "rh_version.h"

int rh_version(void)
{
	return RH_VERSION;
}

const char *rh_version_string(void)
{
	return RH_VERSION_FULL;
}
