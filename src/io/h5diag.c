/* ------- file: -------------------------- h5diag.c ------------------

	   diagnostics.h5 of a TOML run (rh_io, Q-99): the files of the
	   analysis of a run, opt-in, from the final state, as the XDR files
	   opacity.out and asrs.out, collrate.<ID>.out, damping.<ID>.out,
	   metals.out and the background records hold them (docs/OUTPUT.md
	   is the list of the datasets):

		 /opacity            chi and eta of the active transitions
							 (record tables as asrs.out), with output.opacity
		 /atoms/<ID>         C with output.collrate; vbroad and adamp
							 with output.damping
		 /passive_atoms/<ID> hydrogen and every passive atom, with
							 output.metals
		 /background         chi_c, eta_c and sca_c of the background
							 records and their flags, with output.background

	   The file is written when at least one of the switches is on.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "store.h"
#include "outputpath.h"
#include "h5out.h"
#include "h5writers.h"

/* ------- begin -------------------------- diagOpacity ------------ */

typedef struct {
	H5Out       *out;
	H5OutStream *chi, *eta;
	size_t       n, Nrec;
} OpacityH5;

static bool_t opacityH5Sink(void *ctx, const double *chi, const double *eta)
{
	OpacityH5 *k = (OpacityH5 *) ctx;

	if (k->n >= k->Nrec) return FALSE;
	h5outStreamWrite(k->chi, k->n, chi);
	h5outStreamWrite(k->eta, k->n, eta);
	k->n++;
	return !h5outFailed(k->out);
}

/* the records are written as they are computed, into datasets made at their full size */
static rh_status diagOpacity(RHState *rh, H5Out *out, const char *space)
{
	OpacityH5 k;
	char      dims[96];
	int       Nrecord, Nrec, *record;
	bool_t    perRay = rhOpacityPerRay(rh);
	rh_status status;

	RH_TRY(rhOpacityCount(rh, &Nrecord, &Nrec));
	if (perRay) h5outDim(out, "ray", (size_t) rh->model->rays.Nrays);
	h5outDim(out, "active_record", (size_t) Nrec);
	snprintf(dims, sizeof dims, "active_record,%s", space);
	k.out  = out;
	k.n    = 0;
	k.Nrec = (size_t) Nrec;
	k.chi  = h5outF64Stream(out, "opacity/chi", dims, 1, "m^-1", "opacity of the active transitions");
	k.eta  = h5outF64Stream(out, "opacity/eta", dims, 1, "W m^-3 Hz^-1 sr^-1", "emissivity of the active transitions");
	record = (int *) mallocOrAbort((size_t) (Nrecord > 0 ? Nrecord : 1) * sizeof(int));
	status = rhOpacityStream(rh, opacityH5Sink, &k, record);
	h5outStreamClose(k.chi);
	h5outStreamClose(k.eta);
	if (status == RH_OK && k.n != k.Nrec) status = Fail(rh, RH_E_DATA, "rhWriteDiagnosticsH5", "The opacity records are %zu, not the %d counted", k.n, Nrec);
	if (status == RH_OK) {
		if (perRay)
			h5outI32(out, "opacity/record", "lambda,ray", record, "1", "record of chi and eta of the wavelength and ray in the arrays; -1 = none");
		else
			h5outI32(out, "opacity/record", "lambda", record, "1", "record of chi and eta of the wavelength in the arrays; -1 = none");
	}
	free(record);
	return status;
}
/* ------- end ---------------------------- diagOpacity ------------ */

/* ------- begin -------------------------- diagAtoms -------------- */

static rh_status diagAtoms(RHState *rh, H5Out *out, const char *space)
{
	const InputData *in = &rh->options->input;
	int              nact;
	size_t           Nspace = (size_t) rh->atmos->Nspace;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		Atom            *atom = rh->model->activeatoms[nact];
		const AtomState *as   = atomState(rh, atom);
		char             ID[ATOM_ID_WIDTH + 1], group[64], path[160], dl[64], dlj[72], dline[64], dims[200];
		int              kr, ij, Nlevel = atom->Nlevel;

		h5Trim(atom->ID, ID, sizeof ID);
		snprintf(group, sizeof group, "atoms/%s", ID);
		snprintf(dl, sizeof dl, "level_%s", ID);
		snprintf(dlj, sizeof dlj, "level_%s_j", ID);
		snprintf(dline, sizeof dline, "line_%s", ID);

		if (strcmp(in->collrateFile, "none") != 0 && as->C != NULL) {
			H5OutStream *sC;

			h5outDim(out, dl, (size_t) Nlevel);
			h5outDim(out, dlj, (size_t) Nlevel);
			snprintf(dims, sizeof dims, "%s,%s,%s", dl, dlj, space);
			snprintf(path, sizeof path, "%s/C", group);
			sC = h5outF64Stream(out, path, dims, 2, "s^-1", "collision rate i to j");
			for (ij = 0; ij < Nlevel * Nlevel; ij++) h5outStreamWrite(sC, (size_t) ij, as->C[ij]);
			h5outStreamClose(sC);
		}
		if (strcmp(in->dampingFile, "none") != 0) {
			H5OutStream *sA;
			rh_status    dstatus = RH_OK;
			double      *a       = (double *) mallocOrAbort(Nspace * sizeof(double));

			/* --- As xdr_damping: the damping parameter of the Voigt lines, 0 for the others -- */

			snprintf(path, sizeof path, "%s/vbroad", group);
			h5outF64(out, path, space, as->vbroad, "m s^-1", "Doppler width velocity");
			h5outDim(out, dline, (size_t) atom->Nline);
			snprintf(dims, sizeof dims, "%s,%s", dline, space);
			snprintf(path, sizeof path, "%s/adamp", group);
			sA = h5outF64Stream(out, path, dims, 1, "1", "damping parameter");
			for (kr = 0; kr < atom->Nline; kr++) {
				if (atom->line[kr].Voigt) {
					if ((dstatus = Damping(rh, &atom->line[kr], a)) != RH_OK) break;
				} else
					memset(a, 0, Nspace * sizeof(double));
				h5outStreamWrite(sA, (size_t) kr, a);
			}
			h5outStreamClose(sA);
			free(a);
			if (dstatus != RH_OK) return dstatus;
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- diagAtoms -------------- */

/* ------- begin -------------------------- diagPassive ------------ */

static void diagPassive(RHState *rh, H5Out *out)
{
	int  n;
	char ID[ATOM_ID_WIDTH + 1], group[64];

	/* --- As writeMetals: hydrogen first, then every atom that is not active -- */

	h5Trim(rh->model->H->ID, ID, sizeof ID);
	snprintf(group, sizeof group, "passive_atoms/%s", ID);
	h5WriteAtomStructure(rh, out, group, ID, rh->model->H);
	for (n = 1; n < rh->model->Natom; n++) {
		const Atom *atom = &rh->model->atoms[n];

		if (atom->active) continue;
		h5Trim(atom->ID, ID, sizeof ID);
		snprintf(group, sizeof group, "passive_atoms/%s", ID);
		h5WriteAtomStructure(rh, out, group, ID, atom);
	}
}
/* ------- end ---------------------------- diagPassive ------------ */

/* ------- begin -------------------------- diagBackground --------- */

static rh_status diagBackground(RHState *rh, H5Out *out, const char *space)
{
	const int    Nspect = rh->model->spectrum.Nspect, Nrays = rh->model->rays.Nrays;
	const bool_t angle = rh->atmos->moving || rh->atmos->Stokes;
	const size_t per   = angle ? (size_t) 2 * (size_t) Nrays : 1; /* records of a wavelength: ray, to_obs */
	H5OutStream *chi, *eta, *sca;
	int         *hasline, *ispol;
	char         dims[160];
	int          nspect, mu, to_obs;
	rh_status    status = RH_OK;

	if (angle) {
		h5outDim(out, "ray", (size_t) Nrays);
		h5outDim(out, "to_obs", 2);
		snprintf(dims, sizeof dims, "lambda,ray,to_obs,%s", space);
	} else {
		snprintf(dims, sizeof dims, "lambda,%s", space);
	}
	/* --- one record at a time, into datasets of their full size -- --- */

	chi     = h5outF64Stream(out, "background/chi_c", dims, angle ? 3 : 1, "m^-1", "background opacity (Stokes I part)");
	eta     = h5outF64Stream(out, "background/eta_c", dims, angle ? 3 : 1, "W m^-3 Hz^-1 sr^-1", "background emissivity (Stokes I part)");
	sca     = h5outF64Stream(out, "background/sca_c", dims, angle ? 3 : 1, "m^-1", "background scattering");
	hasline = (int *) mallocOrAbort((size_t) (Nspect > 0 ? Nspect : 1) * sizeof(int));
	ispol   = (int *) mallocOrAbort((size_t) (Nspect > 0 ? Nspect : 1) * sizeof(int));

	for (nspect = 0; nspect < Nspect && status == RH_OK; nspect++) {
		bool_t crosscoupling;

		hasline[nspect] = rh->solver->background.backgrflags[nspect].hasline ? 1 : 0;
		ispol[nspect]   = rh->solver->background.backgrflags[nspect].ispolarized ? 1 : 0;
		if ((status = alloc_as(rh, nspect, crosscoupling = FALSE)) != RH_OK) break;
		for (mu = 0; mu < (angle ? Nrays : 1) && status == RH_OK; mu++) {
			for (to_obs = 0; to_obs < (angle ? 2 : 1) && status == RH_OK; to_obs++) {
				const ActiveBuffers *ab  = &rh->solver->opacity.buf[nspect];
				size_t               rec = (size_t) nspect * per + (size_t) (angle ? 2 * mu + to_obs : 0);

				status = readBackground(rh, nspect, mu, to_obs ? TRUE : FALSE);
				if (status != RH_OK) break;
				h5outStreamWrite(chi, rec, ab->chi_c);
				h5outStreamWrite(eta, rec, ab->eta_c);
				h5outStreamWrite(sca, rec, ab->sca_c);
			}
		}
		free_as(rh, nspect, crosscoupling = FALSE);
	}
	h5outStreamClose(chi);
	h5outStreamClose(eta);
	h5outStreamClose(sca);
	if (status == RH_OK) {
		h5outI32(out, "background/hasline", "lambda", hasline, "1", "the wavelength has a background line (0, 1)");
		h5outI32(out, "background/ispolarized", "lambda", ispol, "1", "the background of the wavelength is polarized (0, 1)");
	}
	free(hasline);
	free(ispol);
	return status;
}
/* ------- end ---------------------------- diagBackground --------- */

/* ------- begin -------------------------- rhWriteDiagnosticsH5 --- */

rh_status rhWriteDiagnosticsH5(RHState *rh, H5Pending *pending)
{
	const char       routineName[] = "rhWriteDiagnosticsH5";
	const InputData *in            = &rh->options->input;
	char             path[OUTPUT_PATH_LENGTH];
	H5Out           *out = NULL;
	const char      *space;
	bool_t           opacity  = strcmp(in->opac_output, "none") != 0;
	bool_t           collrate = strcmp(in->collrateFile, "none") != 0;
	bool_t           damping  = strcmp(in->dampingFile, "none") != 0;
	rh_status        status;

	if (in->diagnosticsFile[0] == '\0') return RH_OK;
	if (!opacity && !collrate && !damping && !in->outputMetals && !in->outputBRS) return RH_OK;

	RH_TRY(rhOutputPath(rh, routineName, in->diagnosticsFile, path, sizeof(path)));
	RH_TRY(h5outOpen(rh, routineName, path, "diagnostics", h5GeometryName(rh), &out));

	space = h5SpaceDims(rh);
	h5Lambda(rh, out);
	rhCoordinatesH5(rh, out);
	if (opacity && (status = diagOpacity(rh, out, space)) != RH_OK) return h5outAbort(rh, routineName, out, status);
	if ((status = diagAtoms(rh, out, space)) != RH_OK) return h5outAbort(rh, routineName, out, status);
	if (in->outputMetals) diagPassive(rh, out);
	if (in->outputBRS && (status = diagBackground(rh, out, space)) != RH_OK) return h5outAbort(rh, routineName, out, status);
	h5WriteProvenance(rh, out);
	RH_TRY(h5outClose(rh, routineName, out));
	h5PendingAdd(pending, path);
	return RH_OK;
}
/* ------- end ---------------------------- rhWriteDiagnosticsH5 --- */
