/* ------- file: -------------------------- legacydata.h --------------

	   The data paths of the keyword file front end (rh-convert, library
	   rh_convert; Q-170, moved from src/io/datapaths.c): the directory
	   of the legacy defaults, and the plan of the [data] table of a
	   converted keyword file. The TOML reader and the core do not use
	   them; what they use is in src/io/datapaths.h.

	   --------------------------                      ----------RH-- */

#ifndef RH_LEGACYDATA_H
#define RH_LEGACYDATA_H

#include "rh.h"
#include "inputs.h"
#include "datapaths.h"

/* the directory of the legacy defaults: the files of ../../Atoms */
const char *dataLegacyDir(void);

/* --convert (CONFIG.md 4): the TOML for the paths of the legacy run as
   it reads them: data.dir, and the tables that are not <dir>/<name>
   (own[n]) */
typedef struct {
	char   dir[MAX_VALUE_LENGTH];
	bool_t own[DATA_NPATHS];
} DataPlan;

void dataPlanConvert(const RHState *rh, DataPlan *plan);

#endif /* RH_LEGACYDATA_H */

/* ------- end ---------------------------- legacydata.h -------------- */
