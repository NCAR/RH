/* ------- file: -------------------------- tables.c ----------------

	   The physics tables of a run (tables.h, Q-74 a): what the core
	   does with them besides using them -- the failure of a table
	   that is absent where it is needed, and freeing them. The
	   program reads the files (src/io/readtables.c) before the model
	   is built.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "error.h"
#include "state.h"
#include "tables.h"

/* ------- begin -------------------------- tableAbsent.c ----------- */

rh_status tableAbsent(RHState *rh, const char *routineName, const TableFile *file,
					  const char *what, const char *key, const char *unableText,
					  const char *unableSuffix)
{
	/* --- The table is needed and is not there: not named, or named
		   and the file could not be opened (the message of the old
		   reader) --                                    -------------- */

	if (file->path[0] == '\0')
		return Fail(rh, RH_E_DATA, routineName, "No %s named (%s)", what, key);
	return Fail(rh, RH_E_DATA, routineName, "%s %s%s%s", unableText, file->path, unableSuffix,
				(file->derived) ? ": the path is made from [data] dir, set dir to the directory with the"
								  " tables, or name this table"
								: "");
}
/* ------- end ---------------------------- tableAbsent.c ----------- */

/* ------- begin -------------------------- freeTablesData.c -------- */

static void freeTablesContent(RHState *rh, RHTables *t)
{
	int n, refs = t->refs; /* the references are not the data */

	for (n = 0; n < 3; n++) {
		Barklemstruct *bs = &t->barklem[n].bs;

		free(bs->neff1);
		free(bs->neff2);
		if (bs->cross != NULL) freeMatrix(rh, (void **) bs->cross);
		if (bs->alpha != NULL) freeMatrix(rh, (void **) bs->alpha);
	}
	free(t->hminus_bf.lambda);
	free(t->hminus_bf.sigma);
	free(t->gaunt_ff.lng);
	if (t->pf.pf != NULL) {
		for (n = 0; n < t->pf.Nelem; n++) {
			if (t->pf.pf[n] != NULL) freeMatrix(rh, (void **) t->pf.pf[n]);
			if (t->pf.ionpot != NULL) free(t->pf.ionpot[n]);
		}
	}
	free(t->pf.pf);
	free(t->pf.ionpot);
	free(t->pf.Nstage);
	free(t->pf.Tpf);
	memset(t, 0, sizeof(*t));
	t->refs = refs;
}

void freeTablesData(RHState *rh)
{
	freeTablesContent(rh, rh->tables);
}

RHTables *tablesRetain(RHTables *tables)
{
	if (tables != NULL) atomic_fetch_add_explicit(&tables->refs, 1, memory_order_relaxed);
	return tables;
}

void tablesRelease(RHState *rh, RHTables *tables)
{
	if (tables == NULL) return;
	RH_ASSERT(rh, atomic_load(&tables->refs) > 0, "tablesRelease", "the tables are released more often than retained");
	if (atomic_fetch_sub_explicit(&tables->refs, 1, memory_order_release) > 1) return;
	atomic_thread_fence(memory_order_acquire);
	freeTablesContent(rh, tables);
	free(tables);
}
/* ------- end ---------------------------- freeTablesData.c -------- */

/* ------- end ---------------------------- tables.c ---------------- */
