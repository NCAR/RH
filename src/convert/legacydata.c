/* ------- file: -------------------------- legacydata.c --------------

	   The data paths of the keyword file front end (rh-convert; Q-170,
	   moved from src/io/datapaths.c). See legacydata.h.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "inputs.h"
#include "datapaths.h"
#include "legacydata.h"

/* --- The legacy front end read its tables in the Atoms directory two
	   levels up from the run directory; a TOML run names its data
	   directory (data.dir). This is the one place the string lives -- */

#define LEGACY_DATA_DIR "../../Atoms"

const char *dataLegacyDir(void)
{
	return LEGACY_DATA_DIR;
}

/* ------- begin -------------------------- dataPlanConvert --------- */

/* A path "has the form <d>/<standard name>" when it ends in
   /<standard name>; d is the rest, with no normalisation. data.dir is
   the d of the first of the three keyword paths that has the form (the
   Barklem tables have no keyword), ../../Atoms (what legacy used for
   the Barklem tables) when none has; a table whose path is not
   data.dir/<name> has its own key. The converted document names the
   files the legacy run reads -- ---------------------------------- */

void dataPlanConvert(const RHState *rh, DataPlan *plan)
{
	int  n, found = -1;
	char path[MAX_VALUE_LENGTH];

	for (n = 0; n < DATA_NPATHS && found < 0; n++) {
		const DataPath *p = &dataPaths[n];
		const char     *v;
		size_t          lv, ln;

		if (p->keyword == NULL) continue;
		v  = dataPathValue(rh, p);
		lv = strlen(v);
		ln = strlen(p->name);
		if (lv > ln + 1 && v[lv - ln - 1] == '/' && !strcmp(v + lv - ln, p->name)) {
			found = n;
			memcpy(plan->dir, v, lv - ln - 1);
			plan->dir[lv - ln - 1] = '\0';
		}
	}
	if (found < 0) snprintf(plan->dir, sizeof(plan->dir), "%s", LEGACY_DATA_DIR);
	for (n = 0; n < DATA_NPATHS; n++) {
		plan->own[n] = !(dataJoin(plan->dir, dataPaths[n].name, path) && !strcmp(path, dataPathValue(rh, &dataPaths[n])));
	}
}
/* ------- end ---------------------------- dataPlanConvert --------- */

/* ------- end ---------------------------- legacydata.c ------------ */
