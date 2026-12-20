/* ------- file: -------------------------- h5state.c -----------------

	   state.h5 of a TOML run (rh_io, Q-99): what a restart reads and
	   the populations and rates, from the final state of the run, as
	   the XDR files atom.<ID>.out, pops.<ID>.out, radrate.<ID>.out,
	   pops_mol.<ID>.out, molecules.out, J.dat, J20.out, Jgas.dat and
	   atmos.out (ne) hold them (docs/OUTPUT.md is the list of the
	   datasets):

		 /atoms/<ID>        the active atoms: the structure of the atom
							(h5WriteAtomStructure, also used for the passive
							atoms of diagnostics.h5), n and nstar, and Rij
							and Rji when output.radrate is on or the atom
							has PRD lines
		 /molecules/<ID>    every molecule: the dissociation data, n, E,
							and nv, nvstar for an active molecule;
							/molecules/nHmin
		 /radiation         J, J20 and Jgas when their switches are on
		 /atmosphere        ne
		 /provenance

	   The number densities of the molecules and of H^- (n, nHmin) are
	   those of molecules.out: the analysis hook of the background keeps a
	   copy (h5snapshot.c, called from writeanalysis.c) because the
	   background frees the densities of the passive molecules when it is
	   done. Everything else (E, nv, nvstar, the atoms, J) is written from
	   the final state, from the memory of the run as it is: the same values
	   as the XDR files, in the same order.

	   --------------------------                      ----------RH-- */

#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "outputpath.h"
#include "h5out.h"
#include "h5writers.h"

#define RADIANCE "W m^-2 Hz^-1 sr^-1"

/* ------- begin -------------------------- h5Trim ----------------- */

/* the ID without the blanks around it (as the file names of the XDR files take it) */
void h5Trim(const char *ID, char *out, size_t size)
{
	size_t begin = 0, end = strlen(ID);

	while (ID[begin] == ' ') begin++;
	while (end > begin && ID[end - 1] == ' ') end--;
	if (end - begin >= size) end = begin + size - 1;
	memcpy(out, ID + begin, end - begin);
	out[end - begin] = '\0';
}
/* ------- end ---------------------------- h5Trim ----------------- */

/* ------- begin -------------------------- h5WriteAtomStructure --- */

/* the datasets of one family of columns: a name per field of a record */
static int *intColumn(int n)
{
	return (int *) mallocOrAbort((size_t) (n > 0 ? n : 1) * sizeof(int));
}

static double *doubleColumn(int n)
{
	return (double *) mallocOrAbort((size_t) (n > 0 ? n : 1) * sizeof(double));
}

void h5WriteAtomStructure(RHState *rh, H5Out *out, const char *group, const char *ID, const Atom *atom)
{
	char    path[160], dl[96], dline[96], dcont[96], dfix[96], dpoint[96], dtable[96];
	int     kr, Nline = atom->Nline, Ncont = atom->Ncont, Nfixed = atom->Nfixed, Nlevel = atom->Nlevel;
	int    *ci, *cj, *cx, *cy, *cz, *cs;
	double *lam, *alpha, *ca, *point;
	size_t  Npoint = 0, Ntable = 0, np = 0, nt = 0;

	(void) rh;
	snprintf(dl, sizeof dl, "level_%s", ID);
	snprintf(dline, sizeof dline, "line_%s", ID);
	snprintf(dcont, sizeof dcont, "continuum_%s", ID);
	snprintf(dfix, sizeof dfix, "fixed_%s", ID);
	snprintf(dpoint, sizeof dpoint, "continuum_point_%s", ID);
	snprintf(dtable, sizeof dtable, "continuum_table_%s", ID);

	h5outAttrF64(out, group, "abundance", atom->abundance);
	h5outAttrF64(out, group, "weight", atom->weight);
	h5outAttrBool(out, group, "active", atom->active);

	h5outDim(out, dl, (size_t) Nlevel);
	h5outDim(out, dline, (size_t) Nline);
	h5outDim(out, dcont, (size_t) Ncont);
	h5outDim(out, dfix, (size_t) Nfixed);

	snprintf(path, sizeof path, "%s/label", group);
	h5outStrings(out, path, dl, (const char *const *) atom->label, (size_t) Nlevel, "level label (as written, not trimmed)");
	snprintf(path, sizeof path, "%s/g", group);
	h5outF64(out, path, dl, atom->g, "1", "statistical weight");
	snprintf(path, sizeof path, "%s/E", group);
	h5outF64(out, path, dl, atom->E, "J", "level energy");
	snprintf(path, sizeof path, "%s/stage", group);
	h5outI32(out, path, dl, atom->stage, "1", "ionization stage");

	/* --- The lines -- ----------------------------------------------- */

	ci  = intColumn(Nline);
	cj  = intColumn(Nline);
	cx  = intColumn(Nline);
	cy  = intColumn(Nline);
	cz  = intColumn(Nline);
	cs  = intColumn(Nline);
	lam = doubleColumn(Nline);
	ca  = doubleColumn(Nline);
	for (kr = 0; kr < Nline; kr++) {
		const AtomicLine *line = atom->line + kr;

		ci[kr]  = (int) ATOMIC_LINE;
		cj[kr]  = line->i;
		cx[kr]  = line->j;
		cy[kr]  = line->Nlambda;
		cz[kr]  = line->Nblue;
		cs[kr]  = line->Voigt ? (line->PRD ? 2 : 1) : 0;
		lam[kr] = line->lambda0;
		ca[kr]  = line->Aji;
	}
	snprintf(path, sizeof path, "%s/line_type", group);
	h5outI32(out, path, dline, ci, "1", "type of the transition (enum type: 0 line)");
	snprintf(path, sizeof path, "%s/line_i", group);
	h5outI32(out, path, dline, cj, "1", "lower level of the line (0-based)");
	snprintf(path, sizeof path, "%s/line_j", group);
	h5outI32(out, path, dline, cx, "1", "upper level of the line (0-based)");
	snprintf(path, sizeof path, "%s/line_nlambda", group);
	h5outI32(out, path, dline, cy, "1", "number of wavelengths of the line profile");
	snprintf(path, sizeof path, "%s/line_nblue", group);
	h5outI32(out, path, dline, cz, "1", "number of the blue-side wavelengths");
	snprintf(path, sizeof path, "%s/line_shape", group);
	h5outI32(out, path, dline, cs, "1", "0 Gaussian, 1 Voigt, 2 PRD");
	snprintf(path, sizeof path, "%s/line_lambda0", group);
	h5outF64(out, path, dline, lam, "nm", "line wavelength in vacuum");
	snprintf(path, sizeof path, "%s/line_Aji", group);
	h5outF64(out, path, dline, ca, "s^-1", "Einstein A coefficient");
	free(ci);
	free(cj);
	free(cx);
	free(cy);
	free(cz);
	free(cs);
	free(lam);
	free(ca);

	/* --- The continua, and their wavelength and cross section tables
		   (a hydrogenic continuum has one wavelength and no table) -- --- */

	for (kr = 0; kr < Ncont; kr++) {
		const AtomicContinuum *c = atom->continuum + kr;

		Npoint += c->hydrogenic ? 1 : (size_t) c->Nlambda;
		if (!c->hydrogenic) Ntable += (size_t) c->Nlambda;
	}
	ci    = intColumn(Ncont);
	cj    = intColumn(Ncont);
	cx    = intColumn(Ncont);
	cy    = intColumn(Ncont);
	cz    = intColumn(Ncont);
	cs    = intColumn(Ncont);
	lam   = doubleColumn(Ncont);
	ca    = doubleColumn(Ncont);
	point = (double *) mallocOrAbort((Npoint + 1) * sizeof(double));
	alpha = (double *) mallocOrAbort((Ntable + 1) * sizeof(double));
	for (kr = 0; kr < Ncont; kr++) {
		const AtomicContinuum *c = atom->continuum + kr;

		ci[kr]  = (int) ATOMIC_CONTINUUM;
		cj[kr]  = c->i;
		cx[kr]  = c->j;
		cy[kr]  = c->Nlambda;
		cz[kr]  = c->Nblue;
		cs[kr]  = c->hydrogenic ? 3 : 4;
		lam[kr] = c->lambda0;
		ca[kr]  = c->alpha0;
		if (c->hydrogenic) {
			point[np++] = c->lambda[0];
		} else {
			memcpy(point + np, c->lambda, (size_t) c->Nlambda * sizeof(double));
			np += (size_t) c->Nlambda;
			memcpy(alpha + nt, c->alpha, (size_t) c->Nlambda * sizeof(double));
			nt += (size_t) c->Nlambda;
		}
	}
	snprintf(path, sizeof path, "%s/continuum_type", group);
	h5outI32(out, path, dcont, ci, "1", "type of the transition (enum type: 1 continuum)");
	snprintf(path, sizeof path, "%s/continuum_i", group);
	h5outI32(out, path, dcont, cj, "1", "lower level of the continuum (0-based)");
	snprintf(path, sizeof path, "%s/continuum_j", group);
	h5outI32(out, path, dcont, cx, "1", "upper level of the continuum (0-based)");
	snprintf(path, sizeof path, "%s/continuum_nlambda", group);
	h5outI32(out, path, dcont, cy, "1", "number of wavelengths of the continuum");
	snprintf(path, sizeof path, "%s/continuum_nblue", group);
	h5outI32(out, path, dcont, cz, "1", "number of the blue-side wavelengths");
	snprintf(path, sizeof path, "%s/continuum_shape", group);
	h5outI32(out, path, dcont, cs, "1", "3 hydrogenic, 4 tabulated");
	snprintf(path, sizeof path, "%s/continuum_lambda0", group);
	h5outF64(out, path, dcont, lam, "nm", "edge wavelength in vacuum");
	snprintf(path, sizeof path, "%s/continuum_alpha0", group);
	h5outF64(out, path, dcont, ca, "m^2", "cross section at the edge");
	h5outDim(out, dpoint, np);
	h5outDim(out, dtable, nt);
	snprintf(path, sizeof path, "%s/continuum_lambda", group);
	h5outF64(out, path, dpoint, point, "nm", "wavelength table of the continua, concatenated (a hydrogenic continuum contributes one value)");
	snprintf(path, sizeof path, "%s/continuum_alpha", group);
	h5outF64(out, path, dtable, alpha, "m^2", "cross section table of the tabulated continua, concatenated");
	free(ci);
	free(cj);
	free(cx);
	free(cy);
	free(cz);
	free(cs);
	free(lam);
	free(ca);
	free(point);
	free(alpha);

	/* --- The fixed transitions -- ----------------------------------- */

	ci    = intColumn(Nfixed);
	cj    = intColumn(Nfixed);
	cx    = intColumn(Nfixed);
	cy    = intColumn(Nfixed);
	lam   = doubleColumn(Nfixed);
	ca    = doubleColumn(Nfixed);
	alpha = doubleColumn(Nfixed);
	for (kr = 0; kr < Nfixed; kr++) {
		const FixedTransition *ft = atom->ft + kr;

		ci[kr]    = (int) ft->type;
		cj[kr]    = (int) ft->option;
		cx[kr]    = ft->i;
		cy[kr]    = ft->j;
		lam[kr]   = ft->lambda0;
		ca[kr]    = ft->strength;
		alpha[kr] = ft->Trad;
	}
	snprintf(path, sizeof path, "%s/fixed_type", group);
	h5outI32(out, path, dfix, ci, "1", "type of the fixed transition (enum ftype)");
	snprintf(path, sizeof path, "%s/fixed_option", group);
	h5outI32(out, path, dfix, cj, "1", "radiation temperature option (enum)");
	snprintf(path, sizeof path, "%s/fixed_i", group);
	h5outI32(out, path, dfix, cx, "1", "lower level (0-based)");
	snprintf(path, sizeof path, "%s/fixed_j", group);
	h5outI32(out, path, dfix, cy, "1", "upper level (0-based)");
	snprintf(path, sizeof path, "%s/fixed_lambda0", group);
	h5outF64(out, path, dfix, lam, "nm", "wavelength in vacuum");
	snprintf(path, sizeof path, "%s/fixed_strength", group);
	h5outF64(out, path, dfix, ca, "1", "strength");
	snprintf(path, sizeof path, "%s/fixed_Trad", group);
	h5outF64(out, path, dfix, alpha, "K", "radiation temperature");
	free(ci);
	free(cj);
	free(cx);
	free(cy);
	free(lam);
	free(ca);
	free(alpha);
}
/* ------- end ---------------------------- h5WriteAtomStructure --- */

/* ------- begin -------------------------- stateAtoms ------------- */

static void stateAtoms(RHState *rh, H5Out *out, const char *space)
{
	const InputData *in = &rh->options->input;
	int              nact;

	for (nact = 0; nact < rh->model->Nactiveatom; nact++) {
		const Atom      *atom = rh->model->activeatoms[nact];
		const AtomState *as   = atomState(rh, atom);
		char             ID[ATOM_ID_WIDTH + 1], group[64], path[160], dl[64], dt[64], dims[160];
		int              Ntr = atom->Nline + atom->Ncont, kr;

		h5Trim(atom->ID, ID, sizeof ID);
		snprintf(group, sizeof group, "atoms/%s", ID);
		h5WriteAtomStructure(rh, out, group, ID, atom);
		h5outAttrString(out, group, "atmosphere_id", rh->atmos->ID);

		snprintf(dl, sizeof dl, "level_%s", ID);
		snprintf(dims, sizeof dims, "%s,%s", dl, space);
		snprintf(path, sizeof path, "%s/n", group);
		h5outF64(out, path, dims, as->n != NULL ? as->n[0] : NULL, "m^-3", "NLTE population");
		snprintf(path, sizeof path, "%s/nstar", group);
		h5outF64(out, path, dims, as->nstar != NULL ? as->nstar[0] : NULL, "m^-3", "LTE population");

		if (strcmp(in->radrateFile, "none") != 0 || atom->Nprd > 0) {
			/* --- written a transition at a time from the rows, no copy -- */

			H5OutStream *sRij, *sRji;

			snprintf(dt, sizeof dt, "transition_%s", ID);
			h5outDim(out, dt, (size_t) Ntr);
			snprintf(dims, sizeof dims, "%s,%s", dt, space);
			snprintf(path, sizeof path, "%s/Rij", group);
			sRij = h5outF64Stream(out, path, dims, 1, "s^-1", "radiative rate i to j; lines, then continua");
			snprintf(path, sizeof path, "%s/Rji", group);
			sRji = h5outF64Stream(out, path, dims, 1, "s^-1", "radiative rate j to i; lines, then continua");
			for (kr = 0; kr < atom->Nline; kr++) {
				h5outStreamWrite(sRij, (size_t) kr, lineState(rh, &atom->line[kr])->Rij);
				h5outStreamWrite(sRji, (size_t) kr, lineState(rh, &atom->line[kr])->Rji);
			}
			for (kr = 0; kr < atom->Ncont; kr++) {
				h5outStreamWrite(sRij, (size_t) (atom->Nline + kr), continuumState(rh, &atom->continuum[kr])->Rij);
				h5outStreamWrite(sRji, (size_t) (atom->Nline + kr), continuumState(rh, &atom->continuum[kr])->Rji);
			}
			h5outStreamClose(sRij);
			h5outStreamClose(sRji);
		}
	}
}
/* ------- end ---------------------------- stateAtoms ------------- */

/* ------- begin -------------------------- stateMolecules --------- */

static void stateMolecules(RHState *rh, H5Out *out, const char *space)
{
	int n;

	for (n = 0; n < rh->model->Nmolecule; n++) {
		const Molecule      *mol = &rh->model->molecules[n];
		const MoleculeState *ms  = moleculeState(rh, mol);
		char                 ID[MOLECULE_ID_WIDTH + 1], group[64], path[160], dv[64], dJ[64], dims[160];
		int                  kr;

		h5Trim(mol->ID, ID, sizeof ID);
		snprintf(group, sizeof group, "molecules/%s", ID);
		h5outAttrString(out, group, "id", mol->ID);
		h5outAttrI32(out, group, "Nv", mol->Nv);
		h5outAttrI32(out, group, "NJ", mol->NJ);
		h5outAttrF64(out, group, "Ediss", mol->Ediss);
		h5outAttrF64(out, group, "Tmin", mol->Tmin);
		h5outAttrF64(out, group, "Tmax", mol->Tmax);
		snprintf(path, sizeof path, "%s/n", group);
		h5outF64(out, path, space, h5SnapshotDensity(rh, n, ms->n), "m^-3", "number density");

		snprintf(dv, sizeof dv, "v_%s", ID);
		snprintf(dJ, sizeof dJ, "J_%s", ID);
		h5outDim(out, dv, (size_t) mol->Nv);
		h5outDim(out, dJ, (size_t) mol->NJ);
		if (mol->Nv > 0 && mol->NJ > 0) {
			double *E = (double *) callocOrAbort((size_t) mol->Nv * (size_t) mol->NJ, sizeof(double));

			for (kr = 0; kr < mol->Nrt; kr++) {
				const MolecularLine *mrt = mol->mrt + kr;

				E[(size_t) mrt->vi * (size_t) mol->NJ + (size_t) ((int) (mrt->gi - 1) / 2)] = mrt->Ei;
				E[(size_t) mrt->vj * (size_t) mol->NJ + (size_t) ((int) (mrt->gj - 1) / 2)] = mrt->Ej;
			}
			snprintf(path, sizeof path, "%s/E", group);
			snprintf(dims, sizeof dims, "%s,%s", dv, dJ);
			h5outF64(out, path, dims, E, "J", "energy of the (v, J) level");
			free(E);
		}
		if (mol->active) {
			h5outAttrString(out, group, "atmosphere_id", rh->atmos->ID);
			snprintf(dims, sizeof dims, "%s,%s", dv, space);
			snprintf(path, sizeof path, "%s/nv", group);
			h5outF64(out, path, dims, ms->nv != NULL ? ms->nv[0] : NULL, "m^-3", "NLTE population of vibrational level");
			snprintf(path, sizeof path, "%s/nvstar", group);
			h5outF64(out, path, dims, ms->nvstar != NULL ? ms->nvstar[0] : NULL, "m^-3", "LTE population of vibrational level");
		}
	}
	h5outF64(out, "molecules/nHmin", space, h5SnapshotNHmin(rh, rh->solver->nHmin), "m^-3", "H- number density");
}
/* ------- end ---------------------------- stateMolecules --------- */

/* ------- begin -------------------------- stateRadiation --------- */

static void stateRadiation(RHState *rh, H5Out *out, const char *space)
{
	const InputData *in  = &rh->options->input;
	const Radiation *rad = &rh->solver->radiation;
	char             dims[96];

	snprintf(dims, sizeof dims, "lambda,%s", space);
	if (!rad->updateJ) return;
	if (in->JFile[0] != '\0' && rad->J != NULL) {
		h5outF64(out, "radiation/J", dims, rad->J[0], RADIANCE, "mean intensity");
		if (in->backgr_pol && rad->J20 != NULL) h5outF64(out, "radiation/J20", dims, rad->J20[0], RADIANCE, "radiation anisotropy tensor component J20");
	}
	if (in->JgasFile[0] != '\0' && rh->model->NPRDactive > 0 && in->PRD_angle_dep == PRD_ANGLE_APPROX && rad->Jgas != NULL)
		h5outF64(out, "radiation/Jgas", dims, rad->Jgas[0], RADIANCE, "mean intensity of the gas (hybrid PRD)");

	/* --- The directions and weights of the quadrature that made the Imu of full angle-dependent PRD: a ray
		   run needs them as its incoming directions (N-78) -- ------- */

	if (rh->model->NPRDactive > 0 && in->PRD_angle_dep == PRD_ANGLE_DEP) {
		PRDQuadrature q = prdIncoming(rh);

		h5outDim(out, "prd_ray", (size_t) q.N);
		h5outF64(out, "radiation/prd_rays/mux", "prd_ray", q.mux, "1", "direction cosine along x of the angle quadrature of the Imu");
		h5outF64(out, "radiation/prd_rays/muy", "prd_ray", q.muy, "1", "direction cosine along y of the angle quadrature of the Imu");
		h5outF64(out, "radiation/prd_rays/muz", "prd_ray", q.muz, "1", "direction cosine along z of the angle quadrature of the Imu");
		h5outF64(out, "radiation/prd_rays/wmu", "prd_ray", q.wmu, "1", "weight of the angle quadrature of the Imu");
	}
}
/* ------- end ---------------------------- stateRadiation --------- */

/* ------- begin -------------------------- rhWriteStateH5 -------- */

rh_status rhWriteStateH5(RHState *rh, H5Pending *pending)
{
	const char  routineName[] = "rhWriteStateH5";
	char        path[OUTPUT_PATH_LENGTH];
	H5Out      *out = NULL;
	const char *space;

	RH_TRY(rhOutputPath(rh, routineName, rh->options->input.stateFile, path, sizeof(path)));
	RH_TRY(h5outOpen(rh, routineName, path, "state", h5GeometryName(rh), &out));

	space = h5SpaceDims(rh);
	h5Lambda(rh, out);
	rhCoordinatesH5(rh, out);
	stateAtoms(rh, out, space);
	stateMolecules(rh, out, space);
	stateRadiation(rh, out, space);
	h5outF64(out, "atmosphere/ne", space, rh->atmos->ne, "m^-3", "electron density of the run (a ray run from this state takes it)");
	h5outF64(out, "atmosphere/nHtot", space, rh->atmos->nHtot, "m^-3", "total hydrogen density of the run (a ray run from this state takes it)");
	rhStateGeometryH5(rh, out);
	h5WriteProvenance(rh, out);
	RH_TRY(h5outClose(rh, routineName, out));
	h5PendingAdd(pending, path);
	return RH_OK;
}
/* ------- end ---------------------------- rhWriteStateH5 -------- */
