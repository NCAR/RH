/* ------- file: -------------------------- modelfiles.c ------------

	   The model files of a run (modelfiles.h, Q-74 a layer 2): what
	   the core does with them besides using them, freeing them. The
	   program reads the files (src/io/readmodelfiles.c) before the
	   model is built.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "error.h"
#include "state.h"
#include "modelfiles.h"

/* ------- begin -------------------------- freeKuruczRaw.c --------- */

void freeKuruczRaw(RHState *rh)
{
	/* --- The raw records of the line lists, once the lines are built
		   from them (readKuruczLines), and with the model -- ------- */

	KuruczRaw *k = &rh->model.files.kurucz;
	int        n;

	for (n = 0; n < k->Nfile; n++) {
		free(k->file[n].path);
		free(k->file[n].record);
	}
	free(k->file);
	k->file  = NULL;
	k->Nfile = 0;
}
/* ------- end ---------------------------- freeKuruczRaw.c --------- */

/* ------- begin -------------------------- freeModelFiles.c -------- */

void freeModelFiles(RHState *rh)
{
	ModelFiles *f = &rh->model.files;

	free(f->abund.entry);
	free(f->wave.lambda);
	free(f->fudge.lambda);
	if (f->fudge.fudge != NULL) freeMatrix(rh, (void **) f->fudge.fudge);
	freeKuruczRaw(rh);
	memset(f, 0, sizeof(*f));
}
/* ------- end ---------------------------- freeModelFiles.c -------- */

/* ------- end ---------------------------- modelfiles.c ------------ */
