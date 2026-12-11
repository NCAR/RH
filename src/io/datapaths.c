/* ------- file: -------------------------- datapaths.c --------------

	   The paths of the physics tables (datapaths.h, Q-74 a): the table
	   of keys and keywords, the defaults of the legacy front end,
	   what --show-config says about them and what --convert writes.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "inputs.h"
#include "state.h"
#include "options.h"
#include "atmos.h"
#include "datapaths.h"

/* --- The directory of the installed tables (CMake sets it to
	   ${CMAKE_INSTALL_FULL_DATADIR}/rh at configure time) -- ------ */

#ifndef RH_DATA_DIR
#define RH_DATA_DIR "/usr/local/share/rh"
#endif

/* --- The legacy front end read its tables in the Atoms directory two
	   levels up from the run directory; a TOML run names its data
	   directory (data.dir). This is the one place the string lives:
	   phase 6 retires it with the legacy front end -- ------------- */

#define LEGACY_DATA_DIR "../../Atoms"

const DataPath dataPaths[DATA_NPATHS] = {{"data.kurucz_pf", "KURUCZ_PF_DATA", "pf_Kurucz.input", -1},
										 {"data.hminus_bf", "HMINUS_BF_DATA", "Hminus_bf.ecsv", -1},
										 {"data.gaunt_ff", "GAUNT_FF_DATA", "gauntff.dat", -1},
										 {"data.barklem_sp", NULL, "Barklem_spdata.dat", 0},
										 {"data.barklem_pd", NULL, "Barklem_pddata.dat", 1},
										 {"data.barklem_df", NULL, "Barklem_dfdata.dat", 2}};

const char *dataDefaultDir(void)
{
	return RH_DATA_DIR;
}

const char *dataLegacyDir(void)
{
	return LEGACY_DATA_DIR;
}

/* ------- begin -------------------------- fields ------------------ */

char *dataPathField(RHState *rh, const DataPath *p)
{
	if (p->barklem >= 0) return rh->options->input.BarklemData[p->barklem];
	if (!strcmp(p->keyword, "KURUCZ_PF_DATA")) return rh->options->input.pfData;
	if (!strcmp(p->keyword, "HMINUS_BF_DATA")) return rh->options->input.HminusBfData;
	return rh->options->input.GauntFfData;
}

const char *dataPathValue(const RHState *rh, const DataPath *p)
{
	return dataPathField((RHState *) rh, p);
}

bool_t dataJoin(const char *dir, const char *name, char *out)
{
	int n = snprintf(out, MAX_VALUE_LENGTH, "%s/%s", dir, name);

	return n >= 0 && n < MAX_VALUE_LENGTH;
}
/* ------- end ---------------------------- fields ------------------ */

/* ------- begin -------------------------- dataLegacyDefaults ------ */

void dataLegacyDefaults(RHState *rh)
{
	/* --- What the legacy front end always did: HMINUS_BF_DATA and
		   GAUNT_FF_DATA default to the files of ../../Atoms (the
		   default value of the keyword, so that overriding it warns
		   as before), the Barklem tables are there too (there is no
		   keyword), KURUCZ_PF_DATA is required -- ---------------- */

	int n;

	snprintf(rh->options->data.dir, sizeof(rh->options->data.dir), "%s", LEGACY_DATA_DIR);

	/* --- NON_ICE reads the file a run writes, in the working directory
		   (B-105: the legacy front end has no keyword for the name) -- */

	snprintf(rh->options->input.nonIceFile, sizeof(rh->options->input.nonIceFile), "%s", MOLECULAR_CONCENTRATION_FILE);
	for (n = 0; n < DATA_NPATHS; n++) {
		const DataPath *p = &dataPaths[n];
		char           *path;

		if (p->keyword != NULL && !strcmp(p->keyword, "KURUCZ_PF_DATA")) continue;
		path = (p->keyword != NULL) ? ((Keyword *) optionsFind(rh, p->keyword))->value : dataPathField(rh, p);
		(void) dataJoin(LEGACY_DATA_DIR, p->name, path);
	}
}
/* ------- end ---------------------------- dataLegacyDefaults ------ */

/* ------- begin -------------------------- dataDescribe ------------ */

void dataDescribe(const RHState *rh, const KeyDef *kd, Shown *s)
{
	int n;

	s->present = TRUE;
	if (!strcmp(kd->key, "data.dir")) {
		tomlFmtString(s->text, sizeof(s->text), rh->options->data.dir);
		s->marker = (rh->options->toml && rh->options->data.dirInFile) ? M_SET : M_DEFAULT;
		return;
	}
	for (n = 0; n < DATA_NPATHS; n++) {
		const DataPath *p = &dataPaths[n];

		if (strcmp(p->key, kd->key)) continue;
		tomlFmtString(s->text, sizeof(s->text), dataPathValue(rh, p));
		if (p->keyword != NULL) /* set: the keyword, or the key; derived: made from data.dir; else default */
			s->marker = tomlMarkerOf(rh, p->keyword);
		else if (rh->options->toml)
			s->marker = (rh->options->data.barklemInFile[p->barklem]) ? M_SET : M_DERIVED;
		else
			s->marker = M_DEFAULT;
		return;
	}
	s->present = FALSE;
}
/* ------- end ---------------------------- dataDescribe ------------ */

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

/* ------- end ---------------------------- datapaths.c ------------- */
