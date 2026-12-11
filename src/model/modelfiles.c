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

	KuruczRaw *k = &rh->model->files.kurucz;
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

/* ------- begin -------------------------- freeParsedSpecies.c ----- */

/* --- The parsed atoms and molecules and the NON_ICE file (species.h):
	   what the builders adopted is NULL in the parsed record, so each is
	   freed whether it was built or not -- ------------------------- */

void freeParsedCollision(RHState *rh, ParsedCollision *pc)
{
	int n;

	for (n = 0; n < pc->N; n++) {
		free(pc->rec[n].coeff);
		free(pc->rec[n].T);
		if (pc->rec[n].rows != NULL) freeMatrix(rh, (void **) pc->rec[n].rows);
	}
	free(pc->rec);
	pc->rec = NULL;
	pc->N   = 0;
}

void freeParsedAtom(RHState *rh, ParsedAtom *pa)
{
	int n;

	free(pa->file.path);
	free(pa->E);
	free(pa->g);
	free(pa->stage);
	if (pa->label != NULL) {
		for (n = 0; n < pa->Nlevel; n++) free(pa->label[n]);
		free(pa->label);
	}
	if (pa->line != NULL) {
		for (n = 0; n < pa->Nline; n++) {
			free(pa->line[n].c_shift);
			free(pa->line[n].c_fraction);
		}
		free(pa->line);
	}
	if (pa->cont != NULL) {
		for (n = 0; n < pa->Ncont; n++) {
			free(pa->cont[n].lambda);
			free(pa->cont[n].alpha);
		}
		free(pa->cont);
	}
	free(pa->fixed);
	freeParsedCollision(rh, &pa->coll);
	memset(pa, 0, sizeof(*pa));
}

void freeParsedMolecule(ParsedMolecule *pm)
{
	int n;

	free(pm->file.path);
	free(pm->mol.pt_count);
	free(pm->mol.pt_index);
	free(pm->mol.pf_coef);
	free(pm->mol.eqc_coef);
	free(pm->mol.mrt);
	free(pm->element);
	if (pm->list != NULL) {
		for (n = 0; n < pm->Nlist; n++) {
			free(pm->list[n].file.path);
			free(pm->list[n].mrt);
		}
		free(pm->list);
	}
	memset(pm, 0, sizeof(*pm));
}

void freeNonIce(NonIce *ni)
{
	int n;

	if (ni->mol != NULL)
		for (n = 0; n < ni->Nmolecule; n++) free(ni->mol[n].n);
	free(ni->mol);
	free(ni->nHmin);
	memset(ni, 0, sizeof(*ni));
}

void freeParsedSpecies(RHState *rh)
{
	ParsedSpecies *ps = &rh->model->files.species;
	int            n;

	if (ps->atom != NULL) {
		for (n = 0; n < ps->Natom; n++) freeParsedAtom(rh, &ps->atom[n]);
		free(ps->atom);
	}
	if (ps->molecule != NULL) {
		for (n = 0; n < ps->Nmolecule; n++) freeParsedMolecule(&ps->molecule[n]);
		free(ps->molecule);
	}
	free(ps->nonIceFile.file.path);
	free(ps->nonIceFile.bytes);
	freeNonIce(&ps->nonIce);
	memset(ps, 0, sizeof(*ps));
}
/* ------- end ---------------------------- freeParsedSpecies.c ----- */

/* ------- begin -------------------------- freeModelFiles.c -------- */

void freeModelFiles(RHState *rh)
{
	ModelFiles *f = &rh->model->files;

	free(f->abund.entry);
	free(f->wave.lambda);
	free(f->fudge.lambda);
	if (f->fudge.fudge != NULL) freeMatrix(rh, (void **) f->fudge.fudge);
	freeKuruczRaw(rh);
	freeParsedSpecies(rh);
	memset(f, 0, sizeof(*f));
}
/* ------- end ---------------------------- freeModelFiles.c -------- */

/* ------- end ---------------------------- modelfiles.c ------------ */
