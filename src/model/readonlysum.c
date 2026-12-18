/* ------- file: -------------------------- readonlysum.c ---------------

	   A checksum of the options and of the model (Q-85 a3): the check
	   that nothing writes them during a solve. tests/e2e/readonly.py runs
	   cases that go through the places that used to write them and
	   compares the sums taken before and after a solve; they must be
	   equal.

	   --------------------------                      ----------RH-- */

#include <stdint.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "inputs.h"
#include "state.h"

/* --- FNV-1a over the bytes. Everything is hashed as it is in memory:
	   the structs whole (so the values of their pointers too: an array
	   that is made again at another address changes the sum), and what
	   the pointers point to, as far as the model owns it. A rewrite of
	   the same bytes at the same address is not a change of the data and
	   is not seen -- ------------------------------------------------ */

typedef uint64_t Sum;

#define SUM_START 14695981039346656037ULL

static void mix(Sum *h, const void *p, size_t n)
{
	const unsigned char *b = (const unsigned char *) p;
	size_t               i;

	for (i = 0; i < n; i++) *h = (*h ^ b[i]) * 1099511628211ULL;
}

#define MIXV(h, v) mix(h, &(v), sizeof(v))

/* An array of N elements of size each, or its absence (a tag, so that
   NULL and an empty array differ) -- */

static void mixArray(Sum *h, const void *p, long N, size_t size)
{
	unsigned char tag = (p != NULL);

	MIXV(h, tag);
	if (p != NULL && N > 0) mix(h, p, (size_t) N * size);
}

static void mixString(Sum *h, const char *s)
{
	mixArray(h, s, (s != NULL) ? (long) strlen(s) + 1 : 0, 1);
}

/* --- The options: the struct whole (the keyword table with the value
	   strings, the values, the flags) and the lists it owns -- ------ */

static void sumSpecies(Sum *h, const SpeciesList *l)
{
	int n;

	MIXV(h, l->count);
	mixArray(h, l->entry, l->count, sizeof(SpeciesEntry));
	for (n = 0; n < l->count; n++) {
		mixString(h, l->entry[n].file);
		mixString(h, l->entry[n].populations_file);
		mixString(h, l->entry[n].radrate_file);
	}
}

uint64_t rhOptionsChecksum(const RHState *rh)
{
	const Options *o = rh->options;
	Sum            h = SUM_START;
	int            n;

	/* --- Not the reference count, which another state changes -- -- */

	mix(&h, (const char *) o + sizeof(o->refs), sizeof(Options) - sizeof(o->refs));
	sumSpecies(&h, &o->atoms);
	sumSpecies(&h, &o->molecules);
	mixArray(&h, o->kurucz.file, o->kurucz.count, sizeof(char *));
	mixArray(&h, o->kurucz.line, o->kurucz.count, sizeof(char *));
	for (n = 0; n < o->kurucz.count; n++) {
		if (o->kurucz.file != NULL) mixString(&h, o->kurucz.file[n]);
		if (o->kurucz.line != NULL) mixString(&h, o->kurucz.line[n]);
	}
	mixArray(&h, o->ray.wave_index, o->ray.Nspect, sizeof(int));
	mixArray(&h, o->outputRays.entry, o->outputRays.count, sizeof(RayOptions));
	for (n = 0; n < o->outputRays.count; n++)
		mixArray(&h, o->outputRays.entry[n].wave_index, o->outputRays.entry[n].Nspect, sizeof(int));
	return h;
}

/* --- The model -- ------------------------------------------------- */

static void sumZeeman(Sum *h, const ZeemanMultiplet *zm)
{
	unsigned char tag = (zm != NULL);

	MIXV(h, zm); /* the address: a multiplet made again is another allocation */
	if (zm == NULL) return;
	MIXV(h, tag);
	MIXV(h, zm->Ncomponent);
	MIXV(h, zm->g_eff);
	mixArray(h, zm->q, zm->Ncomponent, sizeof(int));
	mixArray(h, zm->shift, zm->Ncomponent, sizeof(double));
	mixArray(h, zm->strength, zm->Ncomponent, sizeof(double));
}

static void sumPchip(Sum *h, const PchipTable *t)
{
	MIXV(h, t->N);
	MIXV(h, t->logx);
	MIXV(h, t->logy);
	mixArray(h, t->x, t->N, sizeof(double));
	mixArray(h, t->y, t->N, sizeof(double));
	mixArray(h, t->d, t->N, sizeof(double));
	mixArray(h, t->ylin, t->N, sizeof(double));
	mixArray(h, t->dlin, t->N, sizeof(double));
}

static void sumAtom(Sum *h, const Atom *atom)
{
	int n, k;

	mix(h, atom, sizeof(Atom));
	mixString(h, atom->popsinFile);
	mixString(h, atom->popsoutFile);
	mixArray(h, atom->label, atom->Nlevel, sizeof(char *));
	for (n = 0; atom->label != NULL && n < atom->Nlevel; n++) mixString(h, atom->label[n]);
	mixArray(h, atom->stage, atom->Nlevel, sizeof(int));
	mixArray(h, atom->g, atom->Nlevel, sizeof(double));
	mixArray(h, atom->E, atom->Nlevel, sizeof(double));

	mixArray(h, atom->line, atom->Nline, sizeof(AtomicLine));
	for (n = 0; atom->line != NULL && n < atom->Nline; n++) {
		const AtomicLine *line = &atom->line[n];

		mixArray(h, line->lambda, line->Nlambda, sizeof(double));
		mixArray(h, line->c_shift, line->Ncomponent, sizeof(double));
		mixArray(h, line->c_fraction, line->Ncomponent, sizeof(double));
		mixArray(h, line->wquad, line->Nlambda, sizeof(double));
		mixArray(h, line->xrd, line->Nxrd, sizeof(AtomicLine *));
		sumZeeman(h, line->zm);
	}
	mixArray(h, atom->continuum, atom->Ncont, sizeof(AtomicContinuum));
	for (n = 0; atom->continuum != NULL && n < atom->Ncont; n++) {
		const AtomicContinuum *c = &atom->continuum[n];

		mixArray(h, c->lambda, c->Nlambda, sizeof(double));
		mixArray(h, c->alpha, c->Nlambda, sizeof(double));
		mixArray(h, c->wquad, c->Nlambda, sizeof(double));
		sumPchip(h, &c->bftable);
	}
	mixArray(h, atom->ft, atom->Nfixed, sizeof(FixedTransition));
	mixArray(h, atom->coll, atom->Ncoll, sizeof(CollisionRecord));
	for (n = 0; atom->coll != NULL && n < atom->Ncoll; n++) {
		const CollisionRecord *r = &atom->coll[n];

		mixString(h, r->keyword);
		mixArray(h, r->coeff, r->Nitem, sizeof(double));
		mixArray(h, r->T, r->Nitem, sizeof(double)); /* the grid of a table type: as long as its values */
		if (r->rows != NULL) {
			/* BADNELL rows are Ncoef wide, AR85-CDI rows 5 (its Ncoef is 0) */

			int width = (r->keyword != NULL && !strcmp(r->keyword, "AR85-CDI")) ? 5 : r->Ncoef;

			for (k = 0; k < r->Nrow; k++) mixArray(h, r->rows[k], width, sizeof(double));
		}
		sumPchip(h, &r->table);
	}
}

static void sumMolecule(Sum *h, const Molecule *molecule)
{
	int n;

	mix(h, molecule, sizeof(Molecule));
	mixString(h, molecule->popsFile);
	mixString(h, molecule->popsinFile);
	mixString(h, molecule->configs);
	mixArray(h, molecule->pt_index, molecule->Nelement, sizeof(int));
	mixArray(h, molecule->pt_count, molecule->Nelement, sizeof(int));
	mixArray(h, molecule->pf_coef, molecule->Npf, sizeof(double));
	mixArray(h, molecule->eqc_coef, molecule->Neqc, sizeof(double));
	mixArray(h, molecule->mrt, molecule->Nrt, sizeof(MolecularLine));
	for (n = 0; molecule->mrt != NULL && n < molecule->Nrt; n++) {
		const MolecularLine *mrt = &molecule->mrt[n];

		mixArray(h, mrt->lambda, mrt->Nlambda, sizeof(double));
		mixArray(h, mrt->wquad, mrt->Nlambda, sizeof(double));
		sumZeeman(h, mrt->zm);
	}
}

static void sumActiveSet(Sum *h, const RHModel *m, const ActiveSet *as)
{
	int n, k;

	mixArray(h, as->Nactiveatomrt, m->Nactiveatom, sizeof(int));
	mixArray(h, as->Nactivemolrt, m->Nactivemol, sizeof(int));
	mixArray(h, as->Nlower, m->Nactiveatom, sizeof(int));
	mixArray(h, as->Nupper, m->Nactiveatom, sizeof(int));
	for (n = 0; as->art != NULL && n < m->Nactiveatom; n++) {
		for (k = 0; k < as->Nactiveatomrt[n]; k++) {
			MIXV(h, as->art[n][k].type);
			MIXV(h, as->art[n][k].ptype.line);
			MIXV(h, as->art[n][k].atom);
		}
		if (as->lower_levels != NULL) mixArray(h, as->lower_levels[n], as->Nlower[n], sizeof(int));
		if (as->upper_levels != NULL) mixArray(h, as->upper_levels[n], as->Nupper[n], sizeof(int));
	}
	for (n = 0; as->mrt != NULL && n < m->Nactivemol; n++) {
		for (k = 0; k < as->Nactivemolrt[n]; k++) {
			MIXV(h, as->mrt[n][k].type);
			MIXV(h, as->mrt[n][k].ptype.vrline);
			MIXV(h, as->mrt[n][k].molecule);
		}
	}
}

/* --- What the model owns of the files the program read: the parsed
	   tables (abundances, wavelength table, opacity fudge), the Kurucz
	   raw records if still there, the parsed atoms and molecules not yet
	   freed (a built one is freed, so these are the ones not built) and
	   the bytes of the NON_ICE file -- ------------------------------ */

static void sumFiles(Sum *h, const ModelFiles *f)
{
	int n, k;

	MIXV(h, f->abund.N);
	mixArray(h, f->abund.entry, f->abund.N, sizeof(AbundEntry));
	MIXV(h, f->wave.N);
	mixArray(h, f->wave.lambda, f->wave.N, sizeof(double));
	MIXV(h, f->fudge.N);
	mixArray(h, f->fudge.lambda, f->fudge.N, sizeof(double));
	if (f->fudge.fudge != NULL)
		for (n = 0; n < 3; n++) mixArray(h, f->fudge.fudge[n], f->fudge.N, sizeof(double));

	MIXV(h, f->kurucz.Nfile);
	mixArray(h, f->kurucz.file, f->kurucz.Nfile, sizeof(KuruczFile));
	for (n = 0; f->kurucz.file != NULL && n < f->kurucz.Nfile; n++) {
		mixString(h, f->kurucz.file[n].path);
		mixArray(h, f->kurucz.file[n].record, f->kurucz.file[n].N, sizeof(KuruczRecord));
	}

	MIXV(h, f->species.Natom);
	MIXV(h, f->species.Nmolecule);
	mixArray(h, f->species.atom, (f->species.Natom > 0) ? f->species.Natom : 0, sizeof(ParsedAtom));
	for (n = 0; f->species.atom != NULL && n < f->species.Natom; n++) {
		const ParsedAtom *pa = &f->species.atom[n];

		mixString(h, pa->file.path);
		mixArray(h, pa->E, pa->Nlevel, sizeof(double));
		mixArray(h, pa->g, pa->Nlevel, sizeof(double));
		mixArray(h, pa->stage, pa->Nlevel, sizeof(int));
		mixArray(h, pa->label, pa->Nlevel, sizeof(char *));
		for (k = 0; pa->label != NULL && k < pa->Nlevel; k++) mixString(h, pa->label[k]);
		mixArray(h, pa->line, pa->Nline, sizeof(ParsedLine));
		for (k = 0; pa->line != NULL && k < pa->Nline; k++) {
			mixArray(h, pa->line[k].c_shift, pa->line[k].Ncomponent, sizeof(double));
			mixArray(h, pa->line[k].c_fraction, pa->line[k].Ncomponent, sizeof(double));
		}
		mixArray(h, pa->cont, pa->Ncont, sizeof(ParsedContinuum));
		for (k = 0; pa->cont != NULL && k < pa->Ncont; k++) {
			mixArray(h, pa->cont[k].lambda, pa->cont[k].Nlambda, sizeof(double));
			mixArray(h, pa->cont[k].alpha, pa->cont[k].Nlambda, sizeof(double));
		}
		mixArray(h, pa->fixed, pa->Nfixed, sizeof(ParsedFixed));
		mixArray(h, pa->coll.rec, pa->coll.N, sizeof(ParsedCollRecord));
		for (k = 0; pa->coll.rec != NULL && k < pa->coll.N; k++) {
			const ParsedCollRecord *pr = &pa->coll.rec[k];
			int                     m;

			mixArray(h, pr->coeff, pr->Nitem, sizeof(double));
			mixArray(h, pr->T, pr->Nitem, sizeof(double));
			if (pr->rows != NULL) {
				int width = !strcmp(pr->keyword, "AR85-CDI") ? 5 : pr->Ncoef;

				for (m = 0; m < pr->Nrow; m++) mixArray(h, pr->rows[m], width, sizeof(double));
			}
		}
	}
	mixArray(h, f->species.molecule, (f->species.Nmolecule > 0) ? f->species.Nmolecule : 0, sizeof(ParsedMolecule));
	for (n = 0; f->species.molecule != NULL && n < f->species.Nmolecule; n++) {
		const ParsedMolecule *pm = &f->species.molecule[n];

		mixString(h, pm->file.path);
		mixArray(h, pm->list, pm->Nlist, sizeof(ParsedMolLines));
		for (k = 0; pm->list != NULL && k < pm->Nlist; k++)
			mixArray(h, pm->list[k].mrt, pm->list[k].N, sizeof(MolecularLine));
	}
	mix(h, f->species.nonIceFile.bytes, f->species.nonIceFile.size);
}

/* --- The physics tables (rh->tables, tables.h): const physics data
	   that a solve only reads -- ----------------------------------- */

static void sumTables(Sum *h, const RHTables *t)
{
	int n;

	for (n = 0; n < 3; n++) {
		const Barklemstruct *bs = &t->barklem[n].bs;

		MIXV(h, bs->N1);
		MIXV(h, bs->N2);
		mixArray(h, bs->neff1, bs->N1, sizeof(double));
		mixArray(h, bs->neff2, bs->N2, sizeof(double));
		mixArray(h, bs->cross != NULL ? bs->cross[0] : NULL, (long) bs->N1 * bs->N2, sizeof(double));
		mixArray(h, bs->alpha != NULL ? bs->alpha[0] : NULL, (long) bs->N1 * bs->N2, sizeof(double));
	}
	MIXV(h, t->hminus_bf.N);
	mixArray(h, t->hminus_bf.lambda, t->hminus_bf.N, sizeof(double));
	mixArray(h, t->hminus_bf.sigma, t->hminus_bf.N, sizeof(double));
	MIXV(h, t->gaunt_ff.Ng);
	MIXV(h, t->gaunt_ff.Nu);
	mixArray(h, t->gaunt_ff.lng, (long) t->gaunt_ff.Ng * t->gaunt_ff.Nu, sizeof(double));
	MIXV(h, t->pf.Npf);
	MIXV(h, t->pf.Nelem);
	mixArray(h, t->pf.Tpf, t->pf.Npf, sizeof(double));
	mixArray(h, t->pf.Nstage, t->pf.Nelem, sizeof(int));
	for (n = 0; t->pf.Nstage != NULL && n < t->pf.Nelem; n++) {
		if (t->pf.pf != NULL && t->pf.pf[n] != NULL)
			mixArray(h, t->pf.pf[n][0], (long) t->pf.Nstage[n] * t->pf.Npf, sizeof(double));
		if (t->pf.ionpot != NULL) mixArray(h, t->pf.ionpot[n], t->pf.Nstage[n], sizeof(double));
	}
}

uint64_t rhModelChecksum(const RHState *rh)
{
	const RHModel *m = rh->model;
	Sum            h = SUM_START;
	int            n;

	/* --- The struct whole: the counts, the flags, the pointers, the
		   files the program read (walked in sumFiles) -- ------------ */

	mix(&h, (const char *) m + sizeof(m->refs), sizeof(RHModel) - sizeof(m->refs)); /* not the reference count */
	sumFiles(&h, &m->files);
	if (rh->tables != NULL) sumTables(&h, rh->tables);

	/* --- The rays and the wavelength grid with its active sets -- --- */

	mixArray(&h, m->rays.mux, m->rays.Nrays, sizeof(double));
	mixArray(&h, m->rays.muy, m->rays.Nrays, sizeof(double));
	mixArray(&h, m->rays.muz, m->rays.Nrays, sizeof(double));
	mixArray(&h, m->rays.wmu, m->rays.Nrays, sizeof(double));
	mixArray(&h, m->spectrum.lambda, m->spectrum.Nspect, sizeof(double));
	mixArray(&h, m->spectrum.as, m->spectrum.Nspect, sizeof(ActiveSet));
	for (n = 0; m->spectrum.as != NULL && n < m->spectrum.Nspect; n++) sumActiveSet(&h, m, &m->spectrum.as[n]);

	/* --- The elements and the partition function grid -- ----------- */

	mixArray(&h, m->Tpf, m->Npf, sizeof(double));
	mixArray(&h, m->elements, m->Nelem, sizeof(Element));
	for (n = 0; m->elements != NULL && n < m->Nelem; n++) {
		const Element *e = &m->elements[n];

		mixArray(&h, e->ionpot, e->Nstage, sizeof(double));
		mixArray(&h, e->pf != NULL ? e->pf[0] : NULL, (long) e->Nstage * m->Npf, sizeof(double));
		mixArray(&h, e->mol_index, e->Nmolecule, sizeof(int));
	}

	/* --- The atoms, the molecules and the Kurucz lines -- ---------- */

	mixArray(&h, m->atoms, m->Natom, sizeof(Atom));
	for (n = 0; m->atoms != NULL && n < m->Natom; n++) sumAtom(&h, &m->atoms[n]);
	mixArray(&h, m->activeatoms, m->Nactiveatom, sizeof(Atom *));
	mixArray(&h, m->molecules, m->Nmolecule, sizeof(Molecule));
	for (n = 0; m->molecules != NULL && n < m->Nmolecule; n++) sumMolecule(&h, &m->molecules[n]);
	mixArray(&h, m->activemols, m->Nactivemol, sizeof(Molecule *));
	mixArray(&h, m->rlk_lines, m->Nrlk, sizeof(RLK_Line));
	for (n = 0; m->rlk_lines != NULL && n < m->Nrlk; n++) sumZeeman(&h, m->rlk_lines[n].zm);
	return h;
}
/* ------- end ---------------------------- readonlysum.c ---------------- */
