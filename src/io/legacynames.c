/* ------- file: -------------------------- legacynames.c -----------
	   The names of the radrate files of a keyword run, for --show-config
	   (rh_io_read, Q-87 c): the rates a restart reads, in the list that is
	   printed. The rest of what the keyword front end names is in
	   src/convert/legacynames.c (rh_convert, Q-120).
	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "options.h"
#include "species.h"
#include "state.h"

/* ------- begin -------------------------- legacyRadrateFile.c ---- */

rh_status legacyRadrateFile(RHState *rh, const char *atomFile, char **radrateFile)
{
	/* --- radrate.<ID>.out of the atom file, as the legacy program names
		   the rates of an atom (writeRadRate): the atom ID is its first
		   token, which parseAtomFile reads (passive: no collision data).
		   *radrateFile is that name, or NULL, with the error cleared, if the
		   file is not an atom file (does not open, or does not parse: any
		   status but an allocation failure). RH_E_NOMEM is returned, its
		   error kept: that says nothing about the file -- ----------- */

	ParsedAtom pa;
	char       name[32];
	rh_status  status;

	*radrateFile = NULL;
	status       = parseAtomFile(rh, atomFile, FALSE, &pa);
	if (status == RH_E_NOMEM) {
		freeParsedAtom(rh, &pa);
		return status;
	}
	if (status == RH_OK && pa.file.present) {
		snprintf(name, sizeof(name), (pa.ID[1] == ' ') ? "radrate.%.1s.out" : "radrate.%.2s.out", pa.ID);
		*radrateFile = (char *) mallocOrAbort(strlen(name) + 1);
		strcpy(*radrateFile, name);
	}
	ClearError(rh);
	freeParsedAtom(rh, &pa);
	return RH_OK;
}

rh_status legacyRadrateFiles(RHState *rh)
{
	/* --- For --show-config of a keyword file with STARTING_J = OLD_J:
		   the names the restart reads, in the list that is printed.
		   Not for a TOML configuration, which names its own -- -------- */

	int n;

	if (rh->options->toml || rh->options->input.startJ != OLD_J) return RH_OK;
	for (n = 0; n < rh->options->atoms.count; n++) {
		SpeciesEntry *e = &rh->options->atoms.entry[n];

		if (e->active && e->radrate_file == NULL) RH_TRY(legacyRadrateFile(rh, e->file, &e->radrate_file));
	}
	return RH_OK;
}
/* ------- end ---------------------------- legacyRadrateFile.c ---- */
