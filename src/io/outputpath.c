/* ------- file: -------------------------- outputpath.c ------------

	   The path of an output (outputpath.h, rh_io, Q-78 c).

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "rh.h"
#include "constant.h"
#include "error.h"
#include "inputs.h"
#include "state.h"
#include "outputpath.h"

/* ------- begin -------------------------- rhOutputPath.c --------- */

rh_status rhOutputPath(RHState *rh, const char *who, const char *name, char *path, size_t size)
{
	const char *dir = rh->options->input.outputDir;
	int         n;

	/* --- No directory, or the working directory itself ("." and "./"):
		   the name as it is, so that the names of a TOML run with
		   dir = "." are those of the keyword file twin, and a path is
		   compared with the restart file's by its text -- ---------- */

	if (dir[0] == '\0' || !strcmp(dir, ".") || !strcmp(dir, "./") || name[0] == '/')
		n = snprintf(path, size, "%s", name);
	else
		n = snprintf(path, size, "%s%s%s", dir, (dir[strlen(dir) - 1] == '/') ? "" : "/", name);
	if (n < 0 || (size_t) n >= size)
		return Fail(rh, RH_E_DATA, who, "The path of the output file %s in %s is longer than %d characters", name, dir,
					(int) size - 1);
	return RH_OK;
}
/* ------- end ---------------------------- rhOutputPath.c --------- */

/* ------- begin -------------------------- rhCheckOutputDir.c ------ */

rh_status rhCheckOutputDir(RHState *rh)
{
	const char routineName[] = "rhCheckOutputDir";

	const char *dir = rh->options->input.outputDir;
	struct stat st;

	/* --- No directory: the working directory, which a run that cannot
		   write in it would find out in its first output file, or crash
		   (B-119) -- ---------------------------------------------- */

	if (dir[0] == '\0') {
		if (access(".", W_OK | X_OK) != 0) return Fail(rh, RH_E_INPUT, routineName, "output directory \".\" is not writable");
		return RH_OK;
	}
	if (stat(dir, &st) != 0) return Fail(rh, RH_E_INPUT, routineName, "output.dir \"%s\" does not exist", dir);
	if (!S_ISDIR(st.st_mode)) return Fail(rh, RH_E_INPUT, routineName, "output.dir \"%s\" is not a directory", dir);
	if (access(dir, W_OK | X_OK) != 0) return Fail(rh, RH_E_INPUT, routineName, "output.dir \"%s\" is not writable", dir);
	return RH_OK;
}
/* ------- end ---------------------------- rhCheckOutputDir.c ------ */

/* ------- begin -------------------------- rhJ20Path.c ------------ */

rh_status rhJ20Path(RHState *rh, const char *who, const char *jpath, char *path, size_t size)
{
	const char *slash;
	int         n;

	if (!rh->options->toml || (slash = strrchr(jpath, '/')) == NULL)
		n = snprintf(path, size, "%s", J20_DOT_OUT);
	else
		n = snprintf(path, size, "%.*s%s", (int) (slash - jpath + 1), jpath, J20_DOT_OUT);
	if (n < 0 || (size_t) n >= size)
		return Fail(rh, RH_E_DATA, who, "The path of %s next to %s is longer than %d characters", J20_DOT_OUT, jpath,
					(int) size - 1);
	return RH_OK;
}
/* ------- end ---------------------------- rhJ20Path.c ------------ */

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

/* ------- begin -------------------------- rhStoragePath.c -------- */

rh_status rhStoragePath(RHState *rh, const char *who, const char *name, char *path, size_t size)
{
	const char *dir = rh->options->input.storageDir;
	int         n;

	if (dir[0] == '\0' || !strcmp(dir, ".") || !strcmp(dir, "./") || name[0] == '/')
		n = snprintf(path, size, "%s", name);
	else
		n = snprintf(path, size, "%s%s%s", dir, (dir[strlen(dir) - 1] == '/') ? "" : "/", name);
	if (n < 0 || (size_t) n >= size)
		return Fail(rh, RH_E_DATA, who, "The path of the scratch file %s in %s is longer than %d characters", name, dir,
					(int) size - 1);
	return RH_OK;
}
/* ------- end ---------------------------- rhStoragePath.c -------- */

/* ------- begin -------------------------- rhCheckStorageDir.c ---- */

rh_status rhCheckStorageDir(RHState *rh)
{
	const char routineName[] = "rhCheckStorageDir";

	const char *dir = rh->options->input.storageDir;
	struct stat st;

	/* --- Only a run with a file store has scratch files; no directory
		   or the working directory is what the run could not write to
		   anyway -- ------------------------------------------------ */

	if (rh->options->input.background_store != BG_STORE_FILE && rh->options->input.prd_store != PRD_STORE_FILE &&
		rh->options->input.imu_store != IMU_STORE_FILE)
		return RH_OK;
	if (dir[0] == '\0' || !strcmp(dir, ".") || !strcmp(dir, "./")) return RH_OK;
	if (stat(dir, &st) != 0) return Fail(rh, RH_E_INPUT, routineName, "storage.dir \"%s\" does not exist", dir);
	if (!S_ISDIR(st.st_mode)) return Fail(rh, RH_E_INPUT, routineName, "storage.dir \"%s\" is not a directory", dir);
	if (access(dir, W_OK | X_OK) != 0) return Fail(rh, RH_E_INPUT, routineName, "storage.dir \"%s\" is not writable", dir);
	return RH_OK;
}
/* ------- end ---------------------------- rhCheckStorageDir.c ---- */
