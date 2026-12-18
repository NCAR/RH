/* ------- file: -------------------------- h5snapshot.c --------------

	   What the analysis hook of the background keeps for state.h5 of a
	   TOML run (rh_io, Q-99): the number densities of the molecules and
	   of H^- as molecules.out has them. The background frees the
	   densities of the passive molecules when it is done, so the file,
	   which is written at the end of the run, has them from here.
	   Freed with the solver (rh->solver->analysis.snapshot_free).

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "state.h"
#include "alloc.h"
#include "h5writers.h"

/* ------- begin -------------------------- h5SnapshotMolecules --- */

/* --- The number densities of the molecules and of H^- at the end of the
	   background (the analysis hook, Background(analyze)), which is when
	   molecules.out has them: the background frees those of the passive
	   molecules when it is done, so state.h5 (written at the end of the
	   run) has them from here -- --------------------------------- */

typedef struct {
	int      Nmolecule;
	size_t   Nspace;
	double **n; /* per molecule: Nspace values, or NULL */
	double  *nHmin;
} MolSnapshot;

static void snapshotFree(void *p)
{
	MolSnapshot *s = (MolSnapshot *) p;
	int          k;

	for (k = 0; k < s->Nmolecule; k++) free(s->n[k]);
	free(s->n);
	free(s->nHmin);
	free(s);
}

void h5SnapshotMolecules(RHState *rh)
{
	MolSnapshot *s;
	int          k;
	size_t       Nspace = (size_t) rh->atmos->Nspace;

	if (rh->solver->analysis.snapshot != NULL) snapshotFree(rh->solver->analysis.snapshot);
	s            = (MolSnapshot *) callocOrAbort(1, sizeof(MolSnapshot));
	s->Nmolecule = rh->model->Nmolecule;
	s->Nspace    = Nspace;
	s->n         = (double **) callocOrAbort((size_t) (s->Nmolecule > 0 ? s->Nmolecule : 1), sizeof(double *));
	for (k = 0; k < s->Nmolecule; k++) {
		const double *n = moleculeState(rh, &rh->model->molecules[k])->n;

		if (n != NULL) {
			s->n[k] = (double *) mallocOrAbort(Nspace * sizeof(double));
			memcpy(s->n[k], n, Nspace * sizeof(double));
		}
	}
	if (rh->solver->nHmin != NULL) {
		s->nHmin = (double *) mallocOrAbort(Nspace * sizeof(double));
		memcpy(s->nHmin, rh->solver->nHmin, Nspace * sizeof(double));
	}
	rh->solver->analysis.snapshot      = s;
	rh->solver->analysis.snapshot_free = snapshotFree;
}

/* the density of molecule k kept, or fallback (the run has no snapshot) */
const double *h5SnapshotDensity(const RHState *rh, int k, const double *fallback)
{
	const MolSnapshot *s = (const MolSnapshot *) rh->solver->analysis.snapshot;

	return (s != NULL && k < s->Nmolecule && s->n[k] != NULL) ? s->n[k] : fallback;
}

const double *h5SnapshotNHmin(const RHState *rh, const double *fallback)
{
	const MolSnapshot *s = (const MolSnapshot *) rh->solver->analysis.snapshot;

	return (s != NULL && s->nHmin != NULL) ? s->nHmin : fallback;
}

/* ------- end ---------------------------- h5SnapshotMolecules --- */
