/* ------- file: -------------------------- abundance.c -------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu May 20 13:52:41 2021 --

	   --------------------------                      ----------RH-- */

/* --- Defines the content of the elements structure of atmosphere atmos.
	   The periodic table index pt_index and atomic weight weight are
	   hard wired for all the elements. The abundance values are the
	   entries of the file defined by the keyword ABUND_FILE, which the
	   program has read (rhReadData, modelfiles.h); this routine replays
	   them in file order.
	   (see atom.h for a structure definition of struct Element.)

	   struct Element {
		 char     ID[ATOM_ID_WIDTH+1];
		 int     *mol_index, Nstage, Nmolecule;
		 double   weight, abund, *ionpot, **pf, double **n;
		 struct   Atom *model;
	   };

	   ID        -- Two-character atom ID
	   mol_index -- Index of molecules in which element can be bound
	   Nstage    -- Number of stages for which partition function is given
	   Nmolecule -- Size of array mol_index
	   weight    -- Atomic weight in atomic units
	   abund     -- Abundance ratio to hydrogen
	   ionpot    -- Array for ionization potential for successive stages
	   pf        -- Matrix with depth-dependent partition function
					 pf[Nstage][Nspace]
	   n         -- Matrix with populations for each stage n[Nstage][Nspace]
	   model     -- Pointer to atomic model if present in list of metals

	   If the Hydrogen abundance equals 12.0 the routine assumes that
	   abundances are given on a DEX scale. They are then converted to
	   base 10 numbers (i.e. A = 10^A - 12.0).

	   A metallicity factor is applied to elements other than hydrogen.
	   metallicity = POW10(input.metallicity).

	   Also evaluates the mean molecular weight avgWeight and stores it
	   in the Atmos structure.

 Note: List of elements and their atomic weights are taken from the
	   Atlas 9 code of R. L. Kurucz.
	   --                                              -------------- */

#include <stdlib.h>
#include <ctype.h>
#include <string.h>
#include <math.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "constant.h"
#include "error.h"
#include "inputs.h"
#include "atomweights.h"
#include "state.h"
#include "tables.h"
#include "modelfiles.h"

#define COMMENT_CHAR          "#"
#define MINIMUM_LOG_ABUNDANCE -8.0

/* --- Function prototypes --                          -------------- */

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- readAbundance.c --------- */

rh_status readAbundance(RHState *rh)
{
	const char   routineName[] = "readAbundance";
	register int n, k, i;

	char                 *match;
	bool_t                DEX = FALSE;
	double                totalAbund, avgWeight, metallicity;
	Element              *element;
	const PartitionTable *pft = &rh->tables->pf;
	const AbundTable     *abt = &rh->model->files.abund;
	const AbundEntry     *entry;

	rh->model->Nelem    = sizeof(atomweight) / sizeof(struct AtomWeight);
	rh->model->elements = (Element *) mallocOrAbort(rh->model->Nelem * sizeof(Element));

	/* --- Their solver records (Q-66), zeroed --        -------------- */

	free(rh->solver->species.elements);
	rh->solver->species.elements = (ElementState *) callocOrAbort(rh->model->Nelem, sizeof(ElementState));
	rh->solver->species.Nelem    = rh->model->Nelem;
	for (n = 0; n < rh->model->Nelem; n++) {
		element        = &rh->model->elements[n];
		element->index = n;
		strcpy(element->ID, atomweight[n].ID);
		element->abundance_set = FALSE;
		element->abund         = 0.0;
		element->mol_index     = NULL;
		element->Nstage = element->Nmolecule = 0;
		element->weight                      = atomweight[n].weight;
		element->ionpot                      = NULL;
		element->pf                          = NULL;
		element->model                       = NULL;
	}

	/* --- The abundances, as the program read the file (rhReadData),
		   replayed in file order: a later entry for an element
		   replaces an earlier one --                    -------------- */

	if (!abt->file.present)
		return tableAbsent(rh, routineName, &abt->file, "abundance file", "abundances.file",
						   "Unable to open input file", "");

	for (i = 0; i < abt->N; i++) {
		entry = &abt->entry[i];

		match = NULL;
		for (n = 0; n < rh->model->Nelem; n++) {
			if ((match = strstr(rh->model->elements[n].ID, entry->ID))) {
				rh->model->elements[n].abund = entry->value;
				if (strstr(entry->ID, "H ") && (entry->value == 12.0)) DEX = TRUE;
				rh->model->elements[n].abundance_set = TRUE;
				break;
			}
		}
		if (!match) {
			Warning(rh, routineName, "Abundance for element %s not used", entry->ID);
		}
	}

	/* --- Multiply with metallicity factor if different from 1.0 -- -- */

	metallicity = POW10(rh->options->input.metallicity);
	if (rh->options->input.metallicity != 0.0) {
		Message(rh, "\nMultiplying metal abundances by metallicity of %5.3f\n\n",
				metallicity);
	}
	/* --- The partition functions, as the program read them (the file
		   of the Kurucz tables, rhReadData): absent, this is where they
		   are first needed. The copies are scaled below, the table in
		   rh->tables stays as read --                   -------------- */

	if (!pft->file.present)
		return tableAbsent(rh, routineName, &pft->file, "Kurucz partition function table",
						   "data.kurucz_pf", "Unable to open input file", " for partition function data");
	RH_ASSERT(rh, pft->Nelem == rh->model->Nelem, routineName,
			  "the partition function table has %d elements, the periodic table %d", pft->Nelem,
			  rh->model->Nelem);

	rh->model->Npf = pft->Npf;
	rh->model->Tpf = (double *) mallocOrAbort(rh->model->Npf * sizeof(double));
	memcpy(rh->model->Tpf, pft->Tpf, rh->model->Npf * sizeof(double));

	totalAbund = avgWeight = 0.0;
	for (n = 0; n < rh->model->Nelem; n++) {
		element = rh->model->elements + n;

		if (!element->abundance_set) {
			Warning(rh, routineName, "Found no abundance for element %s",
					element->ID);
		} else {

			/* --- Convert if abundances were given on logarithmic scale -- */

			if (DEX) element->abund = POW10(element->abund - 12.0);

			/* --- Apply metallicity factor to elements other than hydrogen */

			if (metallicity != 1.0 && !strstr(element->ID, "H "))
				element->abund *= metallicity;

			totalAbund += element->abund;
			avgWeight += element->abund * element->weight;
		}
		/* --- Partition function information for all elements, to
			   prevent complications in the PF input file processing -- */

		element->Nstage = pft->Nstage[n];
		element->pf     = matrix_double(rh, element->Nstage, rh->model->Npf);
		element->ionpot = (double *) mallocOrAbort(element->Nstage * sizeof(double));
		memcpy(element->pf[0], pft->pf[n][0], (size_t) element->Nstage * rh->model->Npf * sizeof(double));
		memcpy(element->ionpot, pft->ionpot[n], element->Nstage * sizeof(double));

		/* --- Store the logarithmic values of the partition functions
		   to facilitate logarithmic interpolation in temperature
		   for the calculation of population numbers. Do this only
			   if the abundance of this element is actually set -- ---- */

		if (element->abundance_set) {
			for (i = 0; i < element->Nstage; i++) {
				element->ionpot[i] *= (HPLANCK * CLIGHT) / CM_TO_M;
				for (k = 0; k < rh->model->Npf; k++)
					element->pf[i][k] = log(element->pf[i][k]);
			}
		}
	}
	rh->model->totalAbund = totalAbund;
	rh->model->wght_per_H = avgWeight;
	rh->model->avgMolWght = avgWeight / totalAbund;

	return RH_OK;
}
/* ------- end ---------------------------- readAbundance.c --------- */
