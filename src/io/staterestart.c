/* ------- file: -------------------------- staterestart.c --------------

	   What a TOML run takes from the state.h5 of an earlier run
	   (rh_io, Q-100): restart.state_file names it, and what is taken is
	   chosen as before: the populations of the atoms and molecules that
	   start from initial = "old_populations", J (and J20 with
	   background polarization) with restart.j, Jgas with restart.jgas,
	   the radiative rates of the active atoms when the run restarts with
	   PRD lines, and, with chemistry.non_ice, the molecular
	   concentrations. The readers fill the same records the readers of
	   the XDR files filled (popsrestart.c, restartfiles.c, jgasfile.c,
	   readspecies.c), so the core does not know where they come from.

	   Every reader opens the file, reads what it needs and closes it
	   before it returns: nothing of the run is written while the file is
	   open, so the file a run writes may be the file it restarts from
	   (B-36).

	   What is checked (R2 of Q-100): the schema, the dimensions, and

		 J, J20, Jgas     the wavelength grid and the atmosphere are those
						  of the run (grid_sha256 and atmosphere_sha256
						  of /provenance): refused otherwise;
		 populations,     the dimensions and each atom's levels (and, for
		 rates, NON_ICE   the rates, its transitions) are those of the
						  run; another atmosphere is a warning, as seeding
						  a run from a similar atmosphere is legitimate.

	   A refusal is RH_E_DATA naming the file, the quantity and what
	   differs.

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "species.h"
#include "error.h"
#include "inputs.h"
#include "alloc.h"
#include "xdr.h"
#include "state.h"
#include "h5in.h"
#include "h5writers.h"

#define HASH_TEXT 65

/* ------- begin -------------------------- helpers --------------- */

static const char *stateFile(RHState *rh)
{
	return rh->options->input.stateRestartFile;
}

static rh_status openState(RHState *rh, const char *who, H5In **in)
{
	int       vouched = 1;
	rh_status status  = h5inOpen(rh, who, stateFile(rh), in);

	/* --- A file made from the files of a keyword run (rh --convert --to-state, Q-107) says its hashes are those of
		   the inputs at conversion time, not of the old run -- --------------------------------------- */

	if (status == RH_OK && h5inAttrI32(*in, "provenance", "inputs_vouched", &vouched) && vouched == 0)
		Warning(rh, who,
				"%s was converted from the files of a keyword run: its inputs are not vouched for (the checks made are in"
				" /provenance/converted)",
				h5inPath(*in));
	return status;
}

/* the hash text of an attribute of /provenance, "" if the file has none */
static void fileHash(H5In *in, const char *name, char text[HASH_TEXT])
{
	if (!h5inAttrString(in, "provenance", name, text, HASH_TEXT)) text[0] = '\0';
}

/* the atmosphere the file was made for (the ID that its first atom or molecule records), "" if it has none */
static void fileAtmosphereId(RHState *rh, H5In *in, char *text, size_t size)
{
	static const char *const top[2] = {"atoms", "molecules"};
	int                      t, n, N;
	char                   **name;

	text[0] = '\0';
	for (t = 0; t < 2 && text[0] == '\0'; t++) {
		if (!h5inHas(in, top[t]) || h5inGroups(rh, "fileAtmosphereId", in, top[t], &name, &N) != RH_OK) {
			ClearError(rh);
			continue;
		}
		for (n = 0; n < N && text[0] == '\0'; n++) {
			char path[160];

			snprintf(path, sizeof path, "%s/%s", top[t], name[n]);
			(void) h5inAttrString(in, path, "atmosphere_id", text, size);
		}
		h5inFreeNames(name, N);
	}
}

static void runAtmosphereHash(RHState *rh, char text[HASH_TEXT])
{
	h5HashHex(rh->atmos->asread_sha256, text);
}

static void runGridHash(RHState *rh, char text[HASH_TEXT])
{
	unsigned char d[32];

	h5GridSha256(rh, d);
	h5HashHex(d, text);
}

/* the atmosphere of the file against the run's: strict, a difference is an error; else a warning (once per call
   of the caller: *warned) */
static rh_status checkAtmosphere(RHState *rh, const char *who, H5In *in, const char *quantity, bool_t strict, bool_t *warned)
{
	char fileHashText[HASH_TEXT], runHashText[HASH_TEXT], fileId[ATMOS_ID_WIDTH + 1];

	fileHash(in, "atmosphere_sha256", fileHashText);
	runAtmosphereHash(rh, runHashText);
	if (!strcmp(fileHashText, runHashText)) return RH_OK;
	fileAtmosphereId(rh, in, fileId, sizeof fileId);
	if (strict)
		return Fail(rh, RH_E_DATA, who,
					"Cannot restart from %s: its %s is for another atmosphere (the atmosphere differs: ID \"%s\", atmosphere_sha256 %s in the file;"
					" ID \"%s\", %s in this run)",
					h5inPath(in), quantity, (fileId[0] != '\0') ? fileId : "(not recorded)", (fileHashText[0] != '\0') ? fileHashText : "(none)",
					rh->atmos->ID, runHashText);
	if (warned != NULL && !*warned) {
		Warning(rh, who,
				"%s of %s are for another atmosphere (ID \"%s\", atmosphere_sha256 %s in the file; ID \"%s\", %s in this run):"
				" they only seed this run",
				quantity, h5inPath(in), (fileId[0] != '\0') ? fileId : "(not recorded)",
				(fileHashText[0] != '\0') ? fileHashText : "(none)", rh->atmos->ID, runHashText);
		*warned = TRUE;
	}
	return RH_OK;
}

static rh_status checkGrid(RHState *rh, const char *who, H5In *in, const char *quantity)
{
	char fileHashText[HASH_TEXT], runHashText[HASH_TEXT];

	fileHash(in, "grid_sha256", fileHashText);
	runGridHash(rh, runHashText);
	if (!strcmp(fileHashText, runHashText)) return RH_OK;
	return Fail(rh, RH_E_DATA, who,
				"Cannot restart from %s: its %s is on another wavelength grid (the wavelength grid differs: grid_sha256 %s in the file,"
				" %s in this run)",
				h5inPath(in), quantity, (fileHashText[0] != '\0') ? fileHashText : "(none)", runHashText);
}

/* the space dimensions of the run as the state file lays them out (h5SpaceDims: depth; z,x; z,y,x), that is the
   atmosphere's N[] reversed. Returns their number */
static int runSpaceDims(RHState *rh, size_t dims[8])
{
	int k, nd = rh->atmos->Ndim;

	if (nd < 1 || nd > 3 || rh->atmos->N == NULL) {
		dims[0] = (size_t) rh->atmos->Nspace;
		return 1;
	}
	for (k = 0; k < nd; k++) dims[k] = (size_t) rh->atmos->N[nd - 1 - k];
	return nd;
}

static void shapeText(char *text, size_t size, long lead, const size_t *dims, int n)
{
	int    k;
	size_t len = 0;

	text[0] = '\0';
	if (lead >= 0) len = (size_t) snprintf(text, size, "%ld", lead);
	for (k = 0; k < n && len < size; k++) len += (size_t) snprintf(text + len, size - len, "%s%zu", (len > 0) ? " x " : "", dims[k]);
}

/* the dataset path has the shape [lead, space...]: lead values (lead < 0: any, the rest counts) and then the space
   dimensions of the run (not only their product: a (Nz, Nx) = (50, 100) state is not a (100, 50) run's) */
static rh_status checkShape(RHState *rh, const char *who, H5In *in, const char *path, const char *quantity, long lead,
							long *leadFound)
{
	int    rank = 0, k, nspace, ok = 1;
	size_t dims[8], want[8];
	char   haveText[96], wantText[96];

	if (!h5inDims(in, path, &rank, dims))
		return Fail(rh, RH_E_DATA, who, "Cannot restart from %s: it has no %s (/%s)", h5inPath(in), quantity, path);
	if (rank < 2)
		return Fail(rh, RH_E_DATA, who, "Cannot restart from %s: its %s (/%s) has the dimensions of another layout (rank %d)", h5inPath(in),
					quantity, path, rank);
	nspace = runSpaceDims(rh, want);
	if (leadFound != NULL) *leadFound = (long) dims[0];
	if (lead >= 0 && dims[0] != (size_t) lead) ok = 0;
	if (rank - 1 != nspace) ok = 0;
	for (k = 0; ok && k < nspace; k++)
		if (dims[1 + k] != want[k]) ok = 0;
	if (ok) return RH_OK;
	shapeText(haveText, sizeof haveText, -1, dims, rank);
	shapeText(wantText, sizeof wantText, (lead >= 0) ? lead : (long) dims[0], want, nspace);
	return Fail(rh, RH_E_DATA, who, "Cannot restart from %s: its %s (/%s) has the dimensions %s, this run needs %s (the dimensions differ)",
				h5inPath(in), quantity, path, haveText, wantText);
}

static void freeStrings(char **s, int n)
{
	h5inFreeNames(s, n);
}

/* the levels of the atom in the group of the file: their number, labels, statistical weights, energies and stages */
static rh_status checkLevels(RHState *rh, const char *who, H5In *in, const char *group, const Atom *atom, const char *quantity)
{
	char      path[192];
	int       rank = 0, k, *stage = NULL;
	size_t    dims[8];
	double   *E = NULL, *g = NULL;
	char    **label = NULL;
	rh_status status;

	snprintf(path, sizeof path, "%s/E", group);
	if (!h5inDims(in, path, &rank, dims) || rank != 1)
		return Fail(rh, RH_E_DATA, who, "Cannot restart from %s: its %s has no level structure (/%s)", h5inPath(in), quantity, path);
	if (dims[0] != (size_t) atom->Nlevel)
		return Fail(rh, RH_E_DATA, who,
					"Cannot restart from %s: the level structure of atom %s differs: %zu levels in the file (%s), %d in the model",
					h5inPath(in), atom->ID, dims[0], quantity, atom->Nlevel);
	RH_TRY(h5inReadF64(rh, who, in, path, (size_t) atom->Nlevel, &E));
	snprintf(path, sizeof path, "%s/g", group);
	status = h5inReadF64(rh, who, in, path, (size_t) atom->Nlevel, &g);
	if (status == RH_OK) {
		snprintf(path, sizeof path, "%s/stage", group);
		status = h5inReadI32(rh, who, in, path, (size_t) atom->Nlevel, &stage);
	}
	if (status == RH_OK) {
		snprintf(path, sizeof path, "%s/label", group);
		status = h5inReadStrings(rh, who, in, path, (size_t) atom->Nlevel, &label);
	}
	for (k = 0; k < atom->Nlevel && status == RH_OK; k++) {
		const char *what = NULL;
		double      f = 0, m = 0;

		if (E[k] != atom->E[k])
			what = "E", f = E[k], m = atom->E[k];
		else if (g[k] != atom->g[k])
			what = "g", f = g[k], m = atom->g[k];
		if (what != NULL)
			status = Fail(rh, RH_E_DATA, who,
						  "Cannot restart from %s: the level structure of atom %s differs: level %d has %s = %.17g in the file (%s), %.17g in the model",
						  h5inPath(in), atom->ID, k, what, f, quantity, m);
		else if (stage[k] != atom->stage[k])
			status = Fail(rh, RH_E_DATA, who,
						  "Cannot restart from %s: the level structure of atom %s differs: level %d has stage %d in the file (%s), %d in the model",
						  h5inPath(in), atom->ID, k, stage[k], quantity, atom->stage[k]);
		else if (strcmp(label[k], atom->label[k]) != 0)
			status = Fail(rh, RH_E_DATA,
						  who, "Cannot restart from %s: the level structure of atom %s differs: level %d is \"%s\" in the file (%s), \"%s\" in the model",
						  h5inPath(in), atom->ID, k, label[k], quantity, atom->label[k]);
	}
	free(E);
	free(g);
	free(stage);
	if (label != NULL) freeStrings(label, atom->Nlevel);
	return status;
}

/* the level structure of the molecule in the group of the file, as stateMolecules writes it: Nv, NJ, the dissociation
   energy and the energies E[v][J] of the (v, J) levels */
static rh_status checkMolLevels(RHState *rh, const char *who, H5In *in, const char *group, const Molecule *mol, const char *quantity)
{
	char      path[192];
	int       rank = 0, k, NJ = -1, Nv = -1;
	size_t    dims[8];
	double    Ediss, *E = NULL, *want = NULL;
	rh_status status = RH_OK;

	if (!h5inAttrI32(in, group, "Nv", &Nv) || Nv != mol->Nv)
		return Fail(rh, RH_E_DATA, who,
					"Cannot restart from %s: the vibrational structure of molecule %s differs: Nv = %d in the file (%s), %d in the model",
					h5inPath(in), mol->ID, Nv, quantity, mol->Nv);
	if (!h5inAttrI32(in, group, "NJ", &NJ) || NJ != mol->NJ)
		return Fail(rh, RH_E_DATA, who,
					"Cannot restart from %s: the rotational structure of molecule %s differs: NJ = %d in the file (%s), %d in the model",
					h5inPath(in), mol->ID, NJ, quantity, mol->NJ);
	if (h5inAttrF64(in, group, "Ediss", &Ediss) && Ediss != mol->Ediss)
		return Fail(rh, RH_E_DATA, who,
					"Cannot restart from %s: the dissociation energy of molecule %s differs: Ediss = %.17g in the file (%s), %.17g in the model",
					h5inPath(in), mol->ID, Ediss, quantity, mol->Ediss);
	if (mol->Nv <= 0 || mol->NJ <= 0) return RH_OK;
	snprintf(path, sizeof path, "%s/E", group);
	if (!h5inDims(in, path, &rank, dims) || rank != 2)
		return Fail(rh, RH_E_DATA, who, "Cannot restart from %s: its %s has no level structure (/%s)", h5inPath(in), quantity, path);
	if (dims[0] != (size_t) mol->Nv || dims[1] != (size_t) mol->NJ)
		return Fail(rh, RH_E_DATA, who,
					"Cannot restart from %s: the level structure of molecule %s differs: E is %zu x %zu (v x J) in the file (%s), %d x %d in the model",
					h5inPath(in), mol->ID, dims[0], dims[1], quantity, mol->Nv, mol->NJ);
	RH_TRY(h5inReadF64(rh, who, in, path, (size_t) mol->Nv * (size_t) mol->NJ, &E));
	want = (double *) callocOrAbort((size_t) mol->Nv * (size_t) mol->NJ, sizeof(double));
	for (k = 0; k < mol->Nrt; k++) {
		const MolecularLine *mrt = mol->mrt + k;

		want[(size_t) mrt->vi * (size_t) mol->NJ + (size_t) ((int) (mrt->gi - 1) / 2)] = mrt->Ei;
		want[(size_t) mrt->vj * (size_t) mol->NJ + (size_t) ((int) (mrt->gj - 1) / 2)] = mrt->Ej;
	}
	for (k = 0; k < mol->Nv * mol->NJ && status == RH_OK; k++)
		if (E[k] != want[k])
			status = Fail(rh, RH_E_DATA, who,
						  "Cannot restart from %s: the level structure of molecule %s differs: level (v = %d, J = %d) has E = %.17g in the file (%s),"
						  " %.17g in the model",
						  h5inPath(in), mol->ID, k / mol->NJ, k % mol->NJ, E[k], quantity, want[k]);
	free(E);
	free(want);
	return status;
}

/* the transitions of the atom, as the rates of the file have them: lines, then continua (the levels they join) */
static rh_status checkTransitions(RHState *rh, const char *who, H5In *in, const char *group, const Atom *atom, const char *quantity)
{
	char      path[192];
	int      *ci = NULL, *cj = NULL, kr;
	rh_status status = RH_OK;
	int       pass;

	for (pass = 0; pass < 2 && status == RH_OK; pass++) {
		const char *kind = pass ? "continuum" : "line";
		int         N    = pass ? atom->Ncont : atom->Nline;

		if (N == 0) continue;
		snprintf(path, sizeof path, "%s/%s_i", group, kind);
		status = h5inReadI32(rh, who, in, path, (size_t) N, &ci);
		if (status != RH_OK) {
			/* (the count is that of the dataset: say what differs) */
			int    rank = 0;
			size_t dims[8];

			if (h5inDims(in, path, &rank, dims) && rank == 1) {
				ClearError(rh);
				status = Fail(rh, RH_E_DATA, who,
							  "Cannot restart from %s: the transitions of atom %s differ: %zu %ss in the file (%s), %d in the model",
							  h5inPath(in), atom->ID, dims[0], kind, quantity, N);
			}
			break;
		}
		snprintf(path, sizeof path, "%s/%s_j", group, kind);
		status = h5inReadI32(rh, who, in, path, (size_t) N, &cj);
		for (kr = 0; kr < N && status == RH_OK; kr++) {
			int mi = pass ? atom->continuum[kr].i : atom->line[kr].i, mj = pass ? atom->continuum[kr].j : atom->line[kr].j;

			if (ci[kr] != mi || cj[kr] != mj)
				status = Fail(rh, RH_E_DATA, who,
							  "Cannot restart from %s: the transitions of atom %s differ: %s %d joins levels %d and %d in the file (%s), %d and %d in the model",
							  h5inPath(in), atom->ID, kind, kr, ci[kr], cj[kr], quantity, mi, mj);
		}
		free(ci);
		free(cj);
		ci = cj = NULL;
	}
	free(ci);
	free(cj);
	return status;
}

static void groupOf(const char *top, const char *ID, char *group, size_t size)
{
	/* the ID without the blanks around it, as the files have it (h5Trim: h5state.c, which needs the geometry writers) */

	char   trimmed[32];
	size_t begin = 0, end = strlen(ID);

	while (ID[begin] == ' ') begin++;
	while (end > begin && ID[end - 1] == ' ') end--;
	if (end - begin >= sizeof trimmed) end = begin + sizeof trimmed - 1;
	memcpy(trimmed, ID + begin, end - begin);
	trimmed[end - begin] = '\0';
	snprintf(group, size, "%s/%s", top, trimmed);
}
/* ------- end ---------------------------- helpers --------------- */

/* ------- begin -------------------------- rhReadStatePopsRestart -- */

static bool_t takesState(const RHState *rh)
{
	return rh->options->toml && rh->options->input.stateRestartFile[0] != '\0';
}

static RHPopsRestart *popsRecord(RHState *rh, double *n, int Nlevel)
{
	RHPopsRestart *r = (RHPopsRestart *) callocOrAbort(1, sizeof(RHPopsRestart));

	/* --- The atmosphere has been checked here (a difference is a warning), so the record says it is that of this
		   run: the core compares the identification strings of the atmospheres and has no say in what a restart
		   from a similar atmosphere is -- ---------------------------------------------------------------- */

	r->atmosID = (char *) mallocOrAbort(strlen(rh->atmos->ID) + 1);
	strcpy(r->atmosID, rh->atmos->ID);
	r->Nlevel = Nlevel;
	r->Nspace = rh->atmos->Nspace;
	r->n      = n;
	return r;
}

rh_status rhReadStatePopsRestart(RHState *rh)
{
	/* --- Called after the model is built: the levels of the atoms are
		   known, which the populations of the file are checked against.
		   The entries that start from OLD_POPULATIONS are those of
		   rhReadPopsRestart: atoms (not passive hydrogen) and active
		   molecules -- ------------------------------------------- */

	const char routineName[] = "rhReadStatePopsRestart";
	H5In      *in            = NULL;
	bool_t     warned        = FALSE;
	rh_status  status        = RH_OK;
	int        n;

	if (!takesState(rh)) return RH_OK;
	RH_TRY(rhMakeSpeciesRecords(rh));
	for (n = 0; n < rh->options->atoms.count && status == RH_OK; n++) {
		const SpeciesEntry *entry = &rh->options->atoms.entry[n];
		const Atom         *atom;
		char                group[96], path[128], quantity[64];
		RHPopsRestart      *r;
		double             *data;
		long                lead = 0;

		if (n >= rh->solver->species.Natom || n >= rh->model->Natom) break;
		if (entry->initial != OLD_POPULATIONS || entry->populations_file == NULL) continue;
		if (!entry->active && n == 0) continue;
		if (in == NULL) RH_TRY(openState(rh, routineName, &in));
		atom = &rh->model->atoms[n];
		freePopsRestart(rh->solver->species.atoms[n].pops_restart);
		rh->solver->species.atoms[n].pops_restart = NULL;
		groupOf("atoms", atom->ID, group, sizeof group);
		snprintf(quantity, sizeof quantity, "populations of atom %s", atom->ID);
		snprintf(path, sizeof path, "%s/n", group);
		if (!h5inHas(in, path)) {
			status = Fail(rh, RH_E_DATA, routineName,
						  "Cannot restart from %s: it has no %s (/%s): atom %s was not active in the run that wrote it", h5inPath(in),
						  quantity, path, atom->ID);
			break;
		}
		if ((status = checkLevels(rh, routineName, in, group, atom, quantity)) != RH_OK) break;
		if ((status = checkShape(rh, routineName, in, path, quantity, atom->Nlevel, &lead)) != RH_OK) break;
		if ((status = checkAtmosphere(rh, routineName, in, "the populations", FALSE, &warned)) != RH_OK) break;
		if ((status = h5inReadF64(rh, routineName, in, path, (size_t) atom->Nlevel * (size_t) rh->atmos->Nspace, &data)) != RH_OK) break;
		r                                         = popsRecord(rh, data, atom->Nlevel);
		rh->solver->species.atoms[n].pops_restart = r;
	}
	for (n = 0; n < rh->options->molecules.count && status == RH_OK; n++) {
		const SpeciesEntry *entry = &rh->options->molecules.entry[n];
		const Molecule     *mol;
		char                group[96], path[128], quantity[64];
		double             *data;

		if (n >= rh->solver->species.Nmolecule || n >= rh->model->Nmolecule) break;
		if (!entry->active || entry->initial != OLD_POPULATIONS || entry->populations_file == NULL) continue;
		if (in == NULL) RH_TRY(openState(rh, routineName, &in));
		mol = &rh->model->molecules[n];
		freePopsRestart(rh->solver->species.molecules[n].pops_restart);
		rh->solver->species.molecules[n].pops_restart = NULL;
		groupOf("molecules", mol->ID, group, sizeof group);
		snprintf(quantity, sizeof quantity, "populations of molecule %s", mol->ID);
		snprintf(path, sizeof path, "%s/nv", group);
		if (!h5inHas(in, path)) {
			status = Fail(rh, RH_E_DATA, routineName,
						  "Cannot restart from %s: it has no %s (/%s): molecule %s was not active in the run that wrote it", h5inPath(in),
						  quantity, path, mol->ID);
			break;
		}
		if ((status = checkMolLevels(rh, routineName, in, group, mol, quantity)) != RH_OK) break;
		if ((status = checkShape(rh, routineName, in, path, quantity, mol->Nv, NULL)) != RH_OK) break;
		if ((status = checkAtmosphere(rh, routineName, in, "the populations", FALSE, &warned)) != RH_OK) break;
		if ((status = h5inReadF64(rh, routineName, in, path, (size_t) mol->Nv * (size_t) rh->atmos->Nspace, &data)) != RH_OK) break;
		rh->solver->species.molecules[n].pops_restart = popsRecord(rh, data, mol->Nv);
	}
	h5inClose(in);
	return status;
}
/* ------- end ---------------------------- rhReadStatePopsRestart -- */

/* ------- begin -------------------------- rhReadStateAtmosphere --- */

/* a dataset of the file that has the space dimensions of the run and nothing else (rank 1 in 1-D) */
static rh_status checkSpaceShape(RHState *rh, const char *who, H5In *in, const char *path, const char *quantity)
{
	int    rank = 0, k, nspace, ok = 1;
	size_t dims[8], want[8];
	char   haveText[96], wantText[96];

	if (!h5inDims(in, path, &rank, dims))
		return Fail(rh, RH_E_DATA, who, "Cannot take %s from %s: it has no %s (/%s)", quantity, h5inPath(in), quantity, path);
	nspace = runSpaceDims(rh, want);
	if (rank != nspace) ok = 0;
	for (k = 0; ok && k < nspace; k++)
		if (dims[k] != want[k]) ok = 0;
	if (ok) return RH_OK;
	shapeText(haveText, sizeof haveText, -1, dims, rank);
	shapeText(wantText, sizeof wantText, -1, want, nspace);
	return Fail(rh, RH_E_DATA, who, "Cannot take %s from %s: /%s has the dimensions %s, this run needs %s (the dimensions differ)", quantity,
				h5inPath(in), path, haveText, wantText);
}

static rh_status noDensity(RHState *rh, const char *who, H5In *in, const char *path)
{
	return Fail(rh, RH_E_DATA, who,
				"Cannot take the electron density of the main run from %s: it has no /%s (the file was written before"
				" B-112, or by a run that did not write it): run the main run again",
				h5inPath(in), path);
}

rh_status rhReadStateAtmosphere(RHState *rh, double **cmass)
{
	/* --- A ray run in the TOML front end (run.mode = "ray") of a main run that changed the atmosphere (the
		   electron density it solved, chemistry.solve_ne "once" or "iteration", or the hydrostatic equilibrium)
		   takes the converged n_e and n_Htot (and the column mass of a hydrostatic run) from the state.h5 of the
		   main run, as the rays of the run do from the state in memory (B-112), and does not solve n_e again.
		   The atmosphere must be the main run's: n_e of another one means nothing here. Called after the
		   atmosphere is read, before anything uses n_e -- --------------------------------------------------- */

	const char routineName[] = "rhReadStateAtmosphere";
	InputData *input         = &rh->options->input;
	H5In      *in            = NULL;
	double    *ne = NULL, *nHtot = NULL;
	size_t     Nspace = (size_t) rh->atmos->Nspace;
	rh_status  status;

	*cmass = NULL;
	if (!takesState(rh) || (input->solve_ne == NONE && !input->hydrostatic)) return RH_OK;
	RH_TRY(openState(rh, routineName, &in));
	if ((status = checkAtmosphere(rh, routineName, in, "electron density", TRUE, NULL)) != RH_OK) goto done;
	if (!h5inHas(in, "atmosphere/ne")) {
		status = noDensity(rh, routineName, in, "atmosphere/ne");
		goto done;
	}
	if (!h5inHas(in, "atmosphere/nHtot")) {
		status = noDensity(rh, routineName, in, "atmosphere/nHtot");
		goto done;
	}
	if (input->hydrostatic && !h5inHas(in, "atmosphere/cmass")) {
		status = noDensity(rh, routineName, in, "atmosphere/cmass");
		goto done;
	}
	if ((status = checkSpaceShape(rh, routineName, in, "atmosphere/ne", "the electron density")) != RH_OK) goto done;
	if ((status = checkSpaceShape(rh, routineName, in, "atmosphere/nHtot", "the total hydrogen density")) != RH_OK) goto done;
	if ((status = h5inReadF64(rh, routineName, in, "atmosphere/ne", Nspace, &ne)) != RH_OK) goto done;
	if ((status = h5inReadF64(rh, routineName, in, "atmosphere/nHtot", Nspace, &nHtot)) != RH_OK) goto done;
	if (input->hydrostatic) {
		int    rank = 0;
		size_t dims[8];

		if (!h5inDims(in, "atmosphere/cmass", &rank, dims) || rank != 1 || dims[0] != Nspace) {
			status = Fail(rh, RH_E_DATA, routineName, "Cannot take the column mass of the main run from %s: /atmosphere/cmass does not have the %zu depth points of this run",
						  h5inPath(in), Nspace);
			goto done;
		}
		if ((status = h5inReadF64(rh, routineName, in, "atmosphere/cmass", Nspace, cmass)) != RH_OK) goto done;
	}
	memcpy(rh->atmos->ne, ne, Nspace * sizeof(double));
	memcpy(rh->atmos->nHtot, nHtot, Nspace * sizeof(double));
	rh->solver->background.ne_given = TRUE; /* n_e is the main run's: Background() does not solve it */
done:
	free(ne);
	free(nHtot);
	h5inClose(in);
	if (status != RH_OK) {
		free(*cmass);
		*cmass = NULL;
	}
	return status;
}
/* ------- end ---------------------------- rhReadStateAtmosphere --- */

/* ------- begin -------------------------- rhReadStateJ ----------- */

rh_status rhReadStateJ(RHState *rh)
{
	/* --- J, and J20 with background polarization, into the matrices
		   the core adopts (radiation.J_restart); the caller has freed the
		   earlier ones. The grid and the atmosphere must be those of the run -- */

	const char routineName[] = "rhReadRestart";
	H5In      *in            = NULL;
	rh_status  status;
	size_t     Nvalues = (size_t) rh->model->spectrum.Nspect * (size_t) rh->atmos->Nspace;
	Radiation *rad     = &rh->solver->radiation;

	RH_TRY(openState(rh, routineName, &in));
	status = checkGrid(rh, routineName, in, "J");
	if (status == RH_OK) status = checkAtmosphere(rh, routineName, in, "J", TRUE, NULL);
	if (status == RH_OK) status = checkShape(rh, routineName, in, "radiation/J", "J (radiation/J, written with output.j = true)", rh->model->spectrum.Nspect, NULL);
	if (status == RH_OK) status = allocMatrixDouble(rh, rh->model->spectrum.Nspect, rh->atmos->Nspace, &rad->J_restart);
	if (status == RH_OK) status = h5inReadF64Into(rh, routineName, in, "radiation/J", Nvalues, &rad->J_restart[0][0]);
	if (status == RH_OK && rh->options->input.backgr_pol) {
		status = checkGrid(rh, routineName, in, "J20");
		if (status == RH_OK) status = checkAtmosphere(rh, routineName, in, "J20", TRUE, NULL);
		if (status == RH_OK) status = checkShape(rh, routineName, in, "radiation/J20", "J20 (radiation/J20, written with output.j = true and background_polarization)", rh->model->spectrum.Nspect, NULL);
		if (status == RH_OK) status = allocMatrixDouble(rh, rh->model->spectrum.Nspect, rh->atmos->Nspace, &rad->J20_restart);
		if (status == RH_OK) status = h5inReadF64Into(rh, routineName, in, "radiation/J20", Nvalues, &rad->J20_restart[0][0]);
	}
	h5inClose(in);
	if (status != RH_OK) {
		freeMatrixClear(rh, (void ***) &rad->J_restart);
		freeMatrixClear(rh, (void ***) &rad->J20_restart);
	}
	return status;
}
/* ------- end ---------------------------- rhReadStateJ ----------- */

/* ------- begin -------------------------- rhReadStateJgas -------- */

rh_status rhReadStateJgas(RHState *rh)
{
	const char routineName[] = "jgasReadRestart";
	H5In      *in            = NULL;
	rh_status  status;
	Radiation *rad = &rh->solver->radiation;

	RH_TRY(openState(rh, routineName, &in));
	status = checkGrid(rh, routineName, in, "Jgas");
	if (status == RH_OK) status = checkAtmosphere(rh, routineName, in, "Jgas", TRUE, NULL);
	if (status == RH_OK) status = checkShape(rh, routineName, in, "radiation/Jgas", "Jgas (radiation/Jgas, written with output.jgas = true)", rh->model->spectrum.Nspect, NULL);
	if (status == RH_OK) status = allocMatrixDouble(rh, rh->model->spectrum.Nspect, rh->atmos->Nspace, &rad->Jgas_restart);
	if (status == RH_OK)
		status = h5inReadF64Into(rh, routineName, in, "radiation/Jgas", (size_t) rh->model->spectrum.Nspect * (size_t) rh->atmos->Nspace,
								 &rad->Jgas_restart[0][0]);
	h5inClose(in);
	if (status != RH_OK) freeMatrixClear(rh, (void ***) &rad->Jgas_restart);
	return status;
}
/* ------- end ---------------------------- rhReadStateJgas -------- */

/* ------- begin -------------------------- rhRestartPrdRays ------- */

rh_status rhRestartPrdRays(RHState *rh)
{
	/* --- Ray mode with full angle-dependent PRD (N-78): the incoming
		   directions of the PRD integral are those of the main run, whose
		   Imu the run reads: /radiation/prd_rays of the state file, an
		   owned copy that prd_in holds (freed with the run). The ray's own
		   direction replaces the model's rays, which these are not -- -- */

	static const char *const names[4] = {"radiation/prd_rays/mux", "radiation/prd_rays/muy", "radiation/prd_rays/muz",
										 "radiation/prd_rays/wmu"};

	const char    routineName[] = "rhRestartPrdRays";
	H5In         *in            = NULL;
	Radiation    *rad           = &rh->solver->radiation;
	PRDQuadrature q;
	double       *data[4] = {NULL, NULL, NULL, NULL};
	int           rank, n;
	size_t        dims[8], N = 0;
	rh_status     status;

	if (rh->options->input.startJ != OLD_J || rh->model->NPRDactive <= 0 || rh->options->input.PRD_angle_dep != PRD_ANGLE_DEP)
		return RH_OK;
	if (rad->prd_in.N > 0) return RH_OK;
	RH_TRY(openState(rh, routineName, &in));
	status = RH_OK;
	for (n = 0; n < 4 && status == RH_OK; n++) {
		if (!h5inDims(in, names[n], &rank, dims)) {
			status = Fail(rh, RH_E_DATA, routineName,
						  "Cannot restart from %s: it has no /%s, the directions of the angle quadrature of the main run that"
						  " ray mode with prd.angle_dependence = \"full\" needs as its incoming directions. Run the main run again with"
						  " this version, or use prd.angle_dependence = \"averaged\" or \"approximate\"",
						  h5inPath(in), names[n]);
		} else if (rank != 1 || dims[0] == 0 || (n > 0 && dims[0] != N)) {
			status = Fail(rh, RH_E_DATA, routineName, "Cannot restart from %s: /%s has the dimensions of another layout", h5inPath(in), names[n]);
		} else {
			N      = dims[0];
			status = h5inReadF64(rh, routineName, in, names[n], N, &data[n]);
		}
	}
	h5inClose(in);
	if (status != RH_OK) {
		for (n = 0; n < 4; n++) free(data[n]);
		return status;
	}
	q.N         = (int) N;
	q.mux       = data[0];
	q.muy       = data[1];
	q.muz       = data[2];
	q.wmu       = data[3];
	q.owned     = TRUE;
	rad->prd_in = q;
	return RH_OK;
}
/* ------- end ---------------------------- rhRestartPrdRays ------- */

/* ------- begin -------------------------- rhReadStateRates ------- */

static rh_status readRates(RHState *rh, const char *who, H5In *in, const char *group, const Atom *atom, double *rates)
{
	/* --- Rij and Rji of the file ([transition, space]; lines, then continua) laid out as radrate.<ID>.out had them:
		   per transition Rij, then Rji -- ----------------------------- */

	size_t  Nspace = (size_t) rh->atmos->Nspace, Ntr = (size_t) atom->Nline + (size_t) atom->Ncont, kr;
	double *tmp;
	char    path[192];
	int     pass;

	tmp = (double *) mallocOrAbort((Ntr * Nspace > 0 ? Ntr * Nspace : 1) * sizeof(double));
	for (pass = 0; pass < 2; pass++) {
		rh_status status;

		snprintf(path, sizeof path, "%s/%s", group, pass ? "Rji" : "Rij");
		status = h5inReadF64Into(rh, who, in, path, Ntr * Nspace, tmp);
		if (status != RH_OK) {
			free(tmp);
			return status;
		}
		for (kr = 0; kr < Ntr; kr++) memcpy(rates + (2 * kr + (size_t) pass) * Nspace, tmp + kr * Nspace, Nspace * sizeof(double));
	}
	free(tmp);
	return RH_OK;
}

rh_status rhReadStateRates(RHState *rh)
{
	/* --- The rates of the atoms radrateRestartNeeded names, into the
		   solver's record of the atom as rhReadRadrateRestart put them -- */

	const char routineName[] = "rhReadRadrateRestart";
	H5In      *in            = NULL;
	bool_t     warned        = FALSE;
	rh_status  status        = RH_OK;
	int        n;

	for (n = 0; n < rh->model->Natom && status == RH_OK; n++) {
		const Atom *atom = &rh->model->atoms[n];
		char        group[96], path[128], quantity[64];
		long        lead = 0;
		size_t      Nvalues;
		double     *rates;

		free(atomState(rh, atom)->radrate_restart);
		atomState(rh, atom)->radrate_restart = NULL;
		if (!radrateRestartNeeded(rh, atom)) continue;
		if (in == NULL) {
			status = openState(rh, routineName, &in);
			if (status != RH_OK) break;
		}
		groupOf("atoms", atom->ID, group, sizeof group);
		snprintf(quantity, sizeof quantity, "radiative rates of atom %s", atom->ID);
		snprintf(path, sizeof path, "%s/Rij", group);
		if (!h5inHas(in, path)) {
			/* (output.radrate = false in the run that wrote it: the rates are written for atoms with PRD lines only; an atom
			   without them restarts without rates, as it did with no radrate file) */
			if (atom->Nprd == 0) continue;
			status = Fail(rh, RH_E_DATA, routineName,
						  "Cannot restart from %s: it has no %s (/%s) for atom %s, which has PRD lines: the run that wrote it had the atom inactive",
						  h5inPath(in), quantity, path, atom->ID);
			break;
		}
		if ((status = checkLevels(rh, routineName, in, group, atom, quantity)) != RH_OK) break;
		if ((status = checkShape(rh, routineName, in, path, quantity, atom->Nline + atom->Ncont, &lead)) != RH_OK) break;
		if ((status = checkTransitions(rh, routineName, in, group, atom, quantity)) != RH_OK) break;
		if ((status = checkAtmosphere(rh, routineName, in, "the radiative rates", FALSE, &warned)) != RH_OK) break;
		Nvalues = 2 * ((size_t) atom->Nline + (size_t) atom->Ncont) * (size_t) rh->atmos->Nspace;
		rates   = (double *) mallocOrAbort((Nvalues > 0 ? Nvalues : 1) * sizeof(double));
		if ((status = readRates(rh, routineName, in, group, atom, rates)) != RH_OK) {
			free(rates);
			break;
		}
		atomState(rh, atom)->radrate_restart = rates;
	}
	h5inClose(in);
	return status;
}
/* ------- end ---------------------------- rhReadStateRates ------- */

/* ------- begin -------------------------- rhReadNonIceState ------ */

/* --- NON_ICE (chemistry.non_ice_file): the molecular concentrations of the
	   /molecules of a state file, as the bytes of molecules.out would hold
	   them, so that the decoder (parseNonIceBytes), the checks against the
	   model (applyNonIce) and the keys that hash the bytes stay as they
	   are. The bytes are made in the order of the model's molecules (their
	   IDs are known, the files are parsed); the file must have exactly
	   them. Nspace is that of the file's concentrations: parseNonIce
	   compares it with the atmosphere's. The molecules.out of a keyword run
	   has Nspace nowhere; the state file says -- ---------------------- */

static bool_t putBytes(XDR *xdrs, const char *id, int Nv, int NJ, double Ediss, double Tmin, double Tmax, const double *n,
					   size_t Nspace, const double *E)
{
	bool_t ok;
	char  *text = (char *) id;
	double d;
	int    k;

	ok = xdr_counted_string(xdrs, &text) && xdr_int(xdrs, &Nv) && xdr_int(xdrs, &NJ) && xdr_double(xdrs, &Ediss) && xdr_double(xdrs, &Tmin) &&
		 xdr_double(xdrs, &Tmax);
	for (k = 0; ok && (size_t) k < Nspace; k++) {
		d  = n[k];
		ok = xdr_double(xdrs, &d);
	}
	if (E != NULL)
		for (k = 0; ok && k < Nv * NJ; k++) {
			d  = E[k];
			ok = xdr_double(xdrs, &d);
		}
	return ok;
}

rh_status rhReadNonIceState(RHState *rh, NonIceFile *nf)
{
	const char     routineName[] = "readMolecules";
	ParsedSpecies *ps            = &rh->model->files.species;
	H5In          *in            = NULL;
	FILE          *fp            = NULL;
	XDR            xdrs;
	char         **groups = NULL;
	int            Ngroup = 0, n, Nmol = ps->Nmolecule;
	char          *bytes = NULL;
	size_t         size = 0, Nspace = 0;
	rh_status      status = RH_OK;
	bool_t         ok = TRUE, xdrOpen = FALSE;
	double        *nHmin = NULL;

	free(nf->bytes);
	nf->bytes = NULL;
	nf->size  = 0;

	/* --- A file that is not there is recorded as absent, not an error (rule R: the core fails
		   where it first needs it). This is the reader that has files: the loader is for the bytes
		   of the model files, readNonIceFile (readspecies.c) leaves this one to the hook -- ---- */

	if ((fp = fopen(nf->file.path, "r")) == NULL) {
		nf->file.err = errno;
		return RH_OK;
	}
	fclose(fp);
	fp = NULL;
	RH_TRY(h5inOpen(rh, routineName, nf->file.path, &in));
	if ((status = h5inGroups(rh, routineName, in, "molecules", &groups, &Ngroup)) != RH_OK) goto done;
	if (Ngroup != Nmol) {
		status = Fail(rh, RH_E_DATA, routineName,
					  "The file %s holds %d molecules, the model has %d: it is the file of a run with another list of molecules", nf->file.path,
					  Ngroup, Nmol);
		goto done;
	}
	fileHash(in, "atmosphere_sha256", nf->atmosphere_sha256);
	fileAtmosphereId(rh, in, nf->atmosphere_id, sizeof nf->atmosphere_id);
	if ((fp = open_memstream(&bytes, &size)) == NULL) {
		status = Fail(rh, RH_E_NOMEM, routineName, "Unable to make the molecular concentrations of %s", nf->file.path);
		goto done;
	}
	xdrstdio_create(&xdrs, fp, XDR_ENCODE);
	xdrOpen = TRUE;
	ok      = xdr_int(&xdrs, &Nmol);
	for (n = 0; n < Nmol && ok && status == RH_OK; n++) {
		const Molecule *mol = &ps->molecule[n].mol;
		char            group[96], path[128];
		int             Nv, NJ, rank = 0;
		double          Ediss, Tmin, Tmax, *conc = NULL, *E = NULL;
		size_t          dims[8], count = 1;
		int             k;

		groupOf("molecules", mol->ID, group, sizeof group);
		snprintf(path, sizeof path, "%s/n", group);
		if (!h5inHas(in, path)) {
			status = Fail(rh, RH_E_DATA, routineName,
						  "The file %s has no molecule %s (/%s): it is the file of a run with another list of molecules", nf->file.path,
						  mol->ID, path);
			break;
		}
		if (!h5inAttrI32(in, group, "Nv", &Nv) || !h5inAttrI32(in, group, "NJ", &NJ) || !h5inAttrF64(in, group, "Ediss", &Ediss) ||
			!h5inAttrF64(in, group, "Tmin", &Tmin) || !h5inAttrF64(in, group, "Tmax", &Tmax)) {
			status = Fail(rh, RH_E_DATA, routineName, "The file %s has no Nv, NJ, Ediss, Tmin and Tmax for molecule %s", nf->file.path, mol->ID);
			break;
		}
		if (!h5inDims(in, path, &rank, dims)) {
			status = Fail(rh, RH_E_DATA, routineName, "Unable to read /%s of %s", path, nf->file.path);
			break;
		}
		for (k = 0; k < rank; k++) count *= dims[k];
		if (n == 0)
			Nspace = count;
		else if (count != Nspace) {
			status = Fail(rh, RH_E_DATA, routineName, "The concentrations of /%s of %s have %zu values, those of the first molecule %zu", path,
						  nf->file.path, count, Nspace);
			break;
		}
		if ((status = h5inReadF64(rh, routineName, in, path, count, &conc)) != RH_OK) break;
		if (Nv > 0 && NJ > 0) {
			char epath[128];

			snprintf(epath, sizeof epath, "%s/E", group);
			if ((status = h5inReadF64(rh, routineName, in, epath, (size_t) Nv * (size_t) NJ, &E)) != RH_OK) {
				free(conc);
				break;
			}
		}
		ok = putBytes(&xdrs, mol->ID, Nv, NJ, Ediss, Tmin, Tmax, conc, Nspace, E);
		free(conc);
		free(E);
	}
	if (status == RH_OK && ok) {
		status = h5inReadF64(rh, routineName, in, "molecules/nHmin", Nspace, &nHmin);
		for (n = 0; status == RH_OK && ok && (size_t) n < Nspace; n++) {
			double d = nHmin[n];

			ok = xdr_double(&xdrs, &d);
		}
	}
done:
	if (xdrOpen) xdr_destroy(&xdrs);
	if (fp != NULL) fclose(fp);
	free(nHmin);
	if (groups != NULL) h5inFreeNames(groups, Ngroup);
	h5inClose(in);
	if (status == RH_OK && !ok) status = Fail(rh, RH_E_NOMEM, routineName, "Unable to make the molecular concentrations of %s", nf->file.path);
	if (status != RH_OK) {
		free(bytes);
		return status;
	}
	nf->bytes   = (unsigned char *) bytes;
	nf->size    = size;
	nf->Nspace  = (int) Nspace;
	nf->from_h5 = TRUE;
	return RH_OK;
}

rh_status rhCheckNonIceState(RHState *rh, const NonIceFile *nf)
{
	/* --- After the atmosphere is read: the file's concentrations are
		   for as many points, and for this atmosphere or a similar one
		   (a warning) -- --------------------------------------------- */

	const char routineName[] = "parseNonIce";
	char       runHashText[HASH_TEXT];

	if (!nf->from_h5) return RH_OK;
	if (nf->Nspace != rh->atmos->Nspace)
		return Fail(rh, RH_E_DATA, routineName,
					"The molecular concentrations of %s have %d points (the dimensions differ), the atmosphere has %d", nf->file.path, nf->Nspace,
					rh->atmos->Nspace);
	runAtmosphereHash(rh, runHashText);
	if (strcmp(nf->atmosphere_sha256, runHashText) != 0)
		Warning(rh, routineName,
				"The molecular concentrations of %s are for another atmosphere (ID \"%s\", atmosphere_sha256 %s in the file; ID \"%s\", %s in"
				" this run): they only seed this run",
				nf->file.path, (nf->atmosphere_id[0] != '\0') ? nf->atmosphere_id : "(not recorded)",
				(nf->atmosphere_sha256[0] != '\0') ? nf->atmosphere_sha256 : "(none)", rh->atmos->ID, runHashText);
	return RH_OK;
}
/* ------- end ---------------------------- rhReadNonIceState ------ */

void rhIoWriteInstallHooks(RHState *rh)
{
	/* --- What rh_io_read calls of this file (species.h, RHReadHooks): set by every program
		   after rhStateCreate; a ray state takes those of its main state (rayStateWith) -- */

	rh->readHooks.readNonIceState  = rhReadNonIceState;
	rh->readHooks.checkNonIceState = rhCheckNonIceState;
}

/* ------- end ---------------------------- staterestart.c ----------- */
