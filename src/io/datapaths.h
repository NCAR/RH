/* ------- file: -------------------------- datapaths.h --------------

	   The paths of the physics tables (Q-74 a, library rh_io): which
	   keys and keywords name them, their standard file names, and the
	   defaults of the two front ends. The core has no default of its
	   own (an empty path is a table that is not named); the TOML
	   reader makes every path it is not given from data.dir, the legacy
	   front end applies the defaults it always had, the files of
	   ../../Atoms.

	   Library rh_io only: private to src/io.

	   --------------------------                      ----------RH-- */

#ifndef __DATAPATHS_H__
#define __DATAPATHS_H__

#include "rh.h"
#include "inputs.h"
#include "tomlkeys.h"
#include "tomlwrite.h"

typedef struct {
	const char *key;     /* data.kurucz_pf */
	const char *keyword; /* KURUCZ_PF_DATA; NULL for the Barklem tables, which have none */
	const char *name;    /* the standard file name, pf_Kurucz.input */
	int         barklem; /* 0 to 2 (enum Barklemtype), -1 for the others */
} DataPath;

#define DATA_NPATHS 6

extern const DataPath dataPaths[DATA_NPATHS];

/* the compiled-in default of data.dir (RH_DATA_DIR, the installed data
   directory), and the directory of the legacy defaults */
const char *dataDefaultDir(void);
const char *dataLegacyDir(void);

/* the field of InputData that holds the path of a table */
char       *dataPathField(RHState *rh, const DataPath *p);
const char *dataPathValue(const RHState *rh, const DataPath *p);

/* dir/name into out (MAX_VALUE_LENGTH bytes): FALSE if it does not fit */
bool_t dataJoin(const char *dir, const char *name, char *out);

/* --show-config: the effective value and the marker of data.dir and of
   the table paths */
void dataDescribe(const RHState *rh, const KeyDef *kd, Shown *s);

/* --convert (CONFIG.md 4): the TOML for the paths of the legacy run as
   it reads them: data.dir, and the tables that are not <dir>/<name>
   (own[n]) */
typedef struct {
	char   dir[MAX_VALUE_LENGTH];
	bool_t own[DATA_NPATHS];
} DataPlan;

void dataPlanConvert(const RHState *rh, DataPlan *plan);

#endif /* !__DATAPATHS_H__ */

/* ------- end ---------------------------- datapaths.h ------------- */
