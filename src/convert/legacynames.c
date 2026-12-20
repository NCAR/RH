/* ------- file: -------------------------- legacynames.c -----------
	   What the keyword file front end sets that a TOML configuration
	   names itself (src/convert, library rh_convert, Q-120): the rule that a
	   restart starts the active atoms from their old populations, the
	   names of the output and restart files, and what --to-state sets.
	   They were in popsrestart.c, outputpath.c and restartfiles.c, with
	   the writers and the stores on files; readInput (readkeywords.c)
	   calls them; they only set options. The radrate files that
	   --show-config of a keyword file prints are still in src/io/legacynames.c
	   (rh_io_read: showconfig.c calls them).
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

/* ------- begin -------------------------- toState.c ------------- */

RH_NODISCARD static rh_status legacyPopsFile(RHState *rh, const char *atomFile, char **popsFile)
{
	/* --- pops.<ID>.out of the atom file, as writePopulations names it (readatom.c); NULL if the file cannot be
		   parsed, with the error cleared (any status but an allocation failure: the file is not an atom file); RH_E_NOMEM is
		   returned with its error kept -- ---------------------------------------------------- */

	ParsedAtom pa;
	char       name[32];
	rh_status  status;

	*popsFile = NULL;
	status    = parseAtomFile(rh, atomFile, FALSE, &pa);
	if (status == RH_E_NOMEM) {
		freeParsedAtom(rh, &pa);
		return status;
	}
	if (status == RH_OK && pa.file.present) {
		snprintf(name, sizeof(name), (pa.ID[1] == ' ') ? "pops.%.1s.out" : "pops.%.2s.out", pa.ID);
		*popsFile = (char *) mallocOrAbort(strlen(name) + 1);
		strcpy(*popsFile, name);
	}
	ClearError(rh);
	freeParsedAtom(rh, &pa);
	return RH_OK;
}

rh_status toStateLists(RHState *rh)
{
	int n;

	for (n = 0; n < rh->options->atoms.count; n++) {
		SpeciesEntry *e = &rh->options->atoms.entry[n];

		if (e->active && e->initial != UNKNOWN && e->populations_file == NULL)
			RH_TRY(legacyPopsFile(rh, e->file, &e->populations_file));
		if (!e->active && e->initial == OLD_POPULATIONS) {
			Warning(rh, "toStateLists",
					"%s is a passive atom with OLD_POPULATIONS: state.h5 holds the populations of the active species only, so it starts"
					" from LTE_POPULATIONS in the converted configuration",
					e->file);
			e->initial = LTE_POPULATIONS;
			free(e->populations_file);
			e->populations_file = NULL;
		}
	}
	return RH_OK;
}

void toStateOptions(RHState *rh)
{
	InputData *in = &rh->options->input;

	/* --- The name of the state file, in the working directory as given; no write into the directory of the old run
		   but the state file (the analysis files, brs.out, the statistics; the stores in memory, so that no
		   background.dat, PRD or Imu scratch file is written, and no reuse of a background.dat of the old run, which has
		   no header, F-17) -- -------------------------------------------------------------------- */

	snprintf(in->stateFile, sizeof(in->stateFile), "%s", rh->commandline.toStateFile);
	snprintf(in->resultFile, sizeof(in->resultFile), "%s", rh->commandline.toResultFile);
	in->outputMetals = in->outputMolecules = in->outputBRS = FALSE;
	in->background_store                                   = BG_STORE_MEMORY;
	in->prd_store                                          = PRD_STORE_MEMORY;
	in->imu_store                                          = IMU_STORE_MEMORY;
	in->old_background                                     = FALSE;
	rh->options->outputStats                               = FALSE;
}
/* ------- end ---------------------------- toState.c ------------- */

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
