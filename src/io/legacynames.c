/* ------- file: -------------------------- legacynames.c -----------
	   What the keyword file front end sets that a TOML configuration
	   names itself (rh_io_read, Q-87 c): the rule that a restart starts
	   the active atoms from their old populations, the names of the
	   output and restart files, and the radrate files of --show-config.
	   They were in popsrestart.c, outputpath.c and restartfiles.c, with
	   the writers and the stores on files; readInput and --show-config
	   call them, so they move to the readers (they only set options).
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

/* ------- begin -------------------------- popsRestartForce.c ------ */

void popsRestartForce(RHState *rh)
{
	/* --- A restart of the legacy front end (STARTING_J = OLD_J) starts
		   every ACTIVE atom from its old populations, whatever its list
		   line says; silent, as the core's rule was (an initial solution
		   that is not known stays an error of the core) -- ---------- */

	int n;

	if (rh->options->input.startJ != OLD_J) return;
	for (n = 0; n < rh->options->atoms.count; n++)
		if (rh->options->atoms.entry[n].active && rh->options->atoms.entry[n].initial != UNKNOWN)
			rh->options->atoms.entry[n].initial = OLD_POPULATIONS;
}
/* ------- end ---------------------------- popsRestartForce.c ------ */

/* ------- begin -------------------------- legacyOutputNames.c ---- */

void legacyOutputNames(RHState *rh)
{
	/* --- What the keyword file front end writes: in the working
		   directory, the analysis files in every run, Jgas.dat for the
		   hybrid PRD (J_FILE is required). A TOML configuration says it
		   in [output] -- ------------------------------------------- */

	rh->options->input.outputDir[0] = '\0';
	snprintf(rh->options->input.JgasFile, sizeof(rh->options->input.JgasFile), "%s", "Jgas.dat");
	rh->options->input.outputMetals    = TRUE;
	rh->options->input.outputMolecules = TRUE;
	rh->options->input.outputBRS       = TRUE;
	rh->options->input.resultFile[0] = rh->options->input.stateFile[0] = '\0';
	rh->options->input.diagnosticsFile[0] = rh->options->input.raysFile[0] = '\0';
}
/* ------- end ---------------------------- legacyOutputNames.c ---- */

/* ------- begin -------------------------- legacyRadrateFile.c ---- */

char *legacyRadrateFile(RHState *rh, const char *atomFile)
{
	/* --- radrate.<ID>.out of the atom file, as the legacy program names
		   the rates of an atom (writeRadRate): the atom ID is its first
		   token, which parseAtomFile reads (passive: no collision data).
		   NULL, with the error cleared, if the file cannot be parsed -- */

	ParsedAtom pa;
	char       name[32];
	char      *copy = NULL;

	if (parseAtomFile(rh, atomFile, FALSE, &pa) == RH_OK && pa.file.present) {
		snprintf(name, sizeof(name), (pa.ID[1] == ' ') ? "radrate.%.1s.out" : "radrate.%.2s.out", pa.ID);
		copy = (char *) mallocOrAbort(strlen(name) + 1);
		strcpy(copy, name);
	}
	ClearError(rh);
	freeParsedAtom(rh, &pa);
	return copy;
}

void legacyRadrateFiles(RHState *rh)
{
	/* --- For --show-config of a keyword file with STARTING_J = OLD_J:
		   the names the restart reads, in the list that is printed.
		   Not for a TOML configuration, which names its own -- -------- */

	int n;

	if (rh->options->toml || rh->options->input.startJ != OLD_J) return;
	for (n = 0; n < rh->options->atoms.count; n++) {
		SpeciesEntry *e = &rh->options->atoms.entry[n];

		if (e->active && e->radrate_file == NULL) e->radrate_file = legacyRadrateFile(rh, e->file);
	}
}
/* ------- end ---------------------------- legacyRadrateFile.c ---- */

/* ------- begin -------------------------- legacyRestartNames.c --- */

void legacyRestartNames(RHState *rh)
{
	/* --- The files of an earlier run, as the keyword file front end
		   names them: J_FILE (read and written), Imu.dat, and Jgas.dat
		   of the working directory, which it probes for (B-104). A TOML
		   configuration names them in [restart] -- ----------------- */

	snprintf(rh->options->input.JRestartFile, sizeof(rh->options->input.JRestartFile), "%s", rh->options->input.JFile);
	snprintf(rh->options->input.ImuRestartFile, sizeof(rh->options->input.ImuRestartFile), "%s", IMU_FILENAME);
	snprintf(rh->options->input.JgasRestartFile, sizeof(rh->options->input.JgasRestartFile), "%s", "Jgas.dat");
	rh->commandline.restartJgas = TRUE;
}
/* ------- end ---------------------------- legacyRestartNames.c --- */
