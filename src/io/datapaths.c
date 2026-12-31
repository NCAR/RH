/* ------- file: -------------------------- datapaths.c --------------

	   The paths of the physics tables (datapaths.h, Q-74 a): the table
	   of keys and keywords, the directory of the defaults of the legacy
	   front end (which rh-convert applies, legacyDataDefaults), what
	   --show-config says about them and what --convert writes.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "inputs.h"
#include "state.h"
#include "atmos.h"
#include "datapaths.h"

/* --- The directory of the installed tables (CMake sets it to
	   ${CMAKE_INSTALL_FULL_DATADIR}/rh at configure time) -- ------ */

#ifndef RH_DATA_DIR
#define RH_DATA_DIR "/usr/local/share/rh"
#endif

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

/* ------- begin -------------------------- dataDescribe ------------ */

void dataDescribe(const RHState *rh, const KeyDef *kd, Shown *s)
{
	int n;

	s->present = TRUE;
	if (!strcmp(kd->key, "data.dir")) {
		tomlFmtString(s->text, sizeof(s->text), rh->options->data.dir);
		s->marker = tomlMarkerOf(rh->options, KEY_DATA_DIR);
		return;
	}
	for (n = 0; n < DATA_NPATHS; n++) {
		const DataPath *p = &dataPaths[n];

		if (strcmp(p->key, kd->key)) continue;
		tomlFmtString(s->text, sizeof(s->text), dataPathValue(rh, p));

		/* --- set: the keyword, or the key; derived: made from data.dir
			   (TOML); else the default (the legacy defaults) -- ------ */

		s->marker = tomlMarkerOf(rh->options, (enum OptionKey)(kd - tomlKeys));
		return;
	}
	s->present = FALSE;
}
/* ------- end ---------------------------- dataDescribe ------------ */

/* ------- end ---------------------------- datapaths.c ------------- */
