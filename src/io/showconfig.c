/* ------- file: -------------------------- showconfig.c ------------

	   --show-config (Q-72 b2, library rh_io): the effective
	   configuration as TOML, after the keywords or the TOML file
	   have been read and checked, whichever front end read them
	   (readInput calls printConfig). It is for reading, not for
	   reading again: the tables are in the order of docs/CONFIG.md
	   section 3, and each key that applies to the geometry and the
	   solver method of the run is a line
		   key = value                  set in the input
		   # key = value  # default     not set, the default
		   # key = value  # derived     not set, a value that follows
										from other keys (optionsFinish),
										or a keyword the TOML reader
										synthesised
	   Keys that are absent (optional files that are not named) and
	   the keys of later steps are not printed. With the leading "# "
	   of the commented lines removed the output is a TOML document.
	   The values are those of the target fields after optionsFinish
	   (the pointers of the keyword table), the enumerations turned
	   back to their TOML strings. "Set" means named in the input:
	   present in the keyword file (legacy) or in the document
	   (TOML), where a switch that has no keyword of its own
	   (output.radrate = false, polarization.field_format = "xdr",
	   an explicit "gauss_legendre") shows as the default.

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rh.h"
#include "atmos.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "options.h"
#include "tomlkeys.h"
#include "tomlwrite.h"
#include "datapaths.h"

/* ------- begin -------------------------- describe ---------------- */

static void describeSpecial(const RHState *rh, const KeyDef *kd, Shown *s)
{
	const InputData *in   = &rh->options->input;
	const AngleSet  *as   = &rh->options->input.angleSet;
	bool_t           oneD = (rh->model->topology == ONE_D_PLANE);

	s->present = TRUE;
	s->marker  = M_DEFAULT;

	if (!strcmp(kd->key, "run.geometry")) {
		tomlFmtString(s->text, sizeof(s->text),
					  (rh->commandline.columns)                ? "columns"
					  : (rh->model->topology == TWO_D_PLANE)   ? "plane_2d"
					  : (rh->model->topology == THREE_D_PLANE) ? "plane_3d"
															   : "plane_1d");
		/* set in the file or by --geometry, else the program's own */
		s->marker = (rh->options->runGeometryInFile || rh->commandline.geometryGiven) ? M_SET : M_DERIVED;
	} else if (!strncmp(kd->key, "columns.", 8)) {
		/* --- The geometry "columns" only (Q-89) -- ------------------- */

		const ColumnsOptions *co = &rh->options->columns;
		int                   i;

		static const char *const name[COLUMNS_N_KEYS] = {"columns.snapshot", "columns.x_start", "columns.x_end", "columns.x_step",
														 "columns.y_start", "columns.y_end", "columns.y_step", "columns.gravity",
														 "columns.vturb_multiplier", "columns.warm_start", "columns.precision",
														 "columns.write_populations", "columns.max_failures", "columns.rerun"};

		for (i = 0; i < COLUMNS_N_KEYS && strcmp(name[i], kd->key) != 0; i++) {
		}
		s->marker = (co->set[i]) ? M_SET : M_DEFAULT;
		if (!rh->commandline.columns) s->present = FALSE;
		switch (i) {
		case COLUMNS_KEY_SNAPSHOT: tomlFmtInt(s->text, sizeof(s->text), co->snapshot); break;
		case COLUMNS_KEY_X_START: tomlFmtInt(s->text, sizeof(s->text), co->xStart); break;
		case COLUMNS_KEY_X_END:
			if (co->xEnd < 0) s->present = FALSE; /* absent: all */
			tomlFmtInt(s->text, sizeof(s->text), co->xEnd);
			break;
		case COLUMNS_KEY_X_STEP: tomlFmtInt(s->text, sizeof(s->text), co->xStep); break;
		case COLUMNS_KEY_Y_START: tomlFmtInt(s->text, sizeof(s->text), co->yStart); break;
		case COLUMNS_KEY_Y_END:
			if (co->yEnd < 0) s->present = FALSE;
			tomlFmtInt(s->text, sizeof(s->text), co->yEnd);
			break;
		case COLUMNS_KEY_Y_STEP: tomlFmtInt(s->text, sizeof(s->text), co->yStep); break;
		case COLUMNS_KEY_GRAVITY: tomlFmtFloat(s->text, sizeof(s->text), co->gravity); break;
		case COLUMNS_KEY_VTURB_MULTIPLIER: tomlFmtFloat(s->text, sizeof(s->text), co->vturbMultiplier); break;
		case COLUMNS_KEY_WARM_START: tomlFmtBool(s->text, sizeof(s->text), co->warmStart); break;
		case COLUMNS_KEY_PRECISION: tomlFmtString(s->text, sizeof(s->text), co->singlePrecision ? "single" : "double"); break;
		case COLUMNS_KEY_WRITE_POPULATIONS: tomlFmtBool(s->text, sizeof(s->text), co->writePopulations); break;
		case COLUMNS_KEY_MAX_FAILURES: tomlFmtInt(s->text, sizeof(s->text), co->maxFailures); break;
		default: tomlFmtBool(s->text, sizeof(s->text), co->rerun); break;
		}
	} else if (!strcmp(kd->key, "output.columns_file")) {
		if (!rh->commandline.columns) s->present = FALSE;
		tomlFmtString(s->text, sizeof(s->text), in->columnsFile);
		s->marker = (rh->options->columns.columnsFileInFile) ? M_SET : M_DEFAULT;
	} else if (!strcmp(kd->key, "run.stop_file")) {
		/* --- No stop file by default; a keyword file run polls STOP_RH -- */

		tomlFmtString(s->text, sizeof(s->text), (rh->options->toml) ? rh->options->stopFile : "STOP_RH");
		if (rh->options->toml && rh->options->stopFile[0] == '\0') s->present = FALSE;
		s->marker = (rh->options->toml) ? M_SET : M_DERIVED;
	} else if (!strcmp(kd->key, "run.mode")) {
		tomlFmtString(s->text, sizeof(s->text),
					  (rh->commandline.mode == RUN_MODE_GCHECK) ? "gcheck" : (rh->commandline.mode == RUN_MODE_RAY) ? "ray"
																													: "run");
		s->marker = (rh->options->runModeInFile || rh->commandline.modeGiven) ? M_SET : M_DERIVED;
	} else if (!strncmp(kd->key, "ray.", 4)) {
		const RayOptions *ray = &rh->options->ray;

		/* --- Ray mode only; the direction is in the input (set) -- --- */

		if (rh->commandline.mode != RUN_MODE_RAY || rh->options->outputRays.count > 0) {
			s->present = FALSE; /* (the directions are in [[output.rays]]) */
		} else if (!strcmp(kd->key, "ray.muz")) {
			tomlFmtFloat(s->text, sizeof(s->text), ray->muz);
			s->marker = M_SET;
		} else if (!strcmp(kd->key, "ray.mux")) {
			tomlFmtFloat(s->text, sizeof(s->text), ray->mux);
			s->marker = M_SET;
		} else if (!strcmp(kd->key, "ray.muy")) {
			tomlFmtFloat(s->text, sizeof(s->text), ray->muy);
			s->marker = M_SET;
		} else if (!strcmp(kd->key, "ray.wavelengths")) {
			s->isWaves = TRUE;
			s->marker  = (!rh->options->toml || ray->wavelengthsInFile) ? M_SET : M_DEFAULT;
		} else { /* ray.ascii_table */
			tomlFmtBool(s->text, sizeof(s->text), ray->ascii_table);
			s->marker = (rh->options->toml) ? ((ray->asciiInFile) ? M_SET : M_DEFAULT)
											: ((ray->ascii_table) ? M_DERIVED : M_DEFAULT);
		}
	} else if (!strcmp(kd->key, "angles.set")) {
		tomlFmtString(s->text, sizeof(s->text), tomlAngleName(as));
		s->marker = tomlMarkerOf(rh, "ANGLE_SET");
	} else if (!strcmp(kd->key, "angles.n_rays")) {
		if (!oneD || as->set == SET_VERTICAL || as->set == SET_EDDINGTON) s->present = FALSE;
		tomlFmtInt(s->text, sizeof(s->text), rh->options->input.Nrays);
		s->marker = tomlMarkerOf(rh, "NRAYS");
	} else if (!strcmp(kd->key, "angles.n_inclination")) {
		if (as->set != SET_GL) s->present = FALSE;
		tomlFmtInt(s->text, sizeof(s->text), as->Ninclination);
		s->marker = tomlMarkerOf(rh, "ANGLE_SET");
	} else if (!strcmp(kd->key, "angles.n_azimuth")) {
		if (as->set != SET_GL) s->present = FALSE;
		tomlFmtInt(s->text, sizeof(s->text), as->Nazimuth);
		s->marker = tomlMarkerOf(rh, "ANGLE_SET");
	} else if (!strcmp(kd->key, "chemistry.non_ice_file")) {
		/* --- Only with NON_ICE; named in the input (a legacy run reads
			   molecules.out, which is what a converted file names) -- */

		if (!in->NonICE) s->present = FALSE;
		tomlFmtString(s->text, sizeof(s->text), in->nonIceFile);
		s->marker = M_SET;
	} else if (!strcmp(kd->key, "polarization.field_format")) {
		tomlFmtString(s->text, sizeof(s->text), in->xdr_endian ? "xdr" : "native");
		s->marker = tomlMarkerOf(rh, "XDR_ENDIAN");
		if (s->marker == M_DEFAULT && !in->xdr_endian) s->marker = M_DERIVED;
	} else if (!strcmp(kd->key, "storage.background.store")) {
		tomlFmtString(s->text, sizeof(s->text), (in->background_store == BG_STORE_MEMORY) ? "memory" : "file");
		s->marker = (rh->options->toml) ? ((rh->options->backgroundStoreInFile) ? M_SET : M_DEFAULT) : M_DERIVED;
	} else if (!strcmp(kd->key, "storage.prd_weights.store")) {
		tomlFmtString(s->text, sizeof(s->text), (in->prd_store == PRD_STORE_MEMORY) ? "memory" : "file");
		s->marker = (rh->options->toml) ? ((rh->options->prdStoreInFile) ? M_SET : M_DEFAULT) : M_DERIVED;
	} else if (!strcmp(kd->key, "storage.imu.store")) {
		tomlFmtString(s->text, sizeof(s->text), (in->imu_store == IMU_STORE_MEMORY) ? "memory" : "file");
		s->marker = (rh->options->toml) ? ((rh->options->imuStoreInFile) ? M_SET : M_DEFAULT) : M_DERIVED;
	} else if (!strcmp(kd->key, "restart.state_file")) {
		/* --- A TOML run names the state.h5 it restarts from; a keyword file restarts from XDR files, which its
			   TOML form (state.h5 of the same names) stands for -- ----------------------------------------- */

		if (rh->options->toml) {
			if (in->stateRestartFile[0] == '\0') s->present = FALSE;
			tomlFmtString(s->text, sizeof(s->text), in->stateRestartFile);
			s->marker = M_SET;
		} else {
			bool_t any = (in->startJ == OLD_J);
			int    n;

			for (n = 0; n < rh->options->atoms.count; n++) any = any || rh->options->atoms.entry[n].initial == OLD_POPULATIONS;
			for (n = 0; n < rh->options->molecules.count; n++) any = any || rh->options->molecules.entry[n].initial == OLD_POPULATIONS;
			if (!any) s->present = FALSE;
			tomlFmtString(s->text, sizeof(s->text), "state.h5");
			s->marker = M_DERIVED;
		}
	} else if (!strcmp(kd->key, "restart.j")) {
		if (in->startJ != OLD_J) s->present = FALSE;
		tomlFmtBool(s->text, sizeof(s->text), TRUE);
		s->marker = (rh->options->toml) ? M_SET : tomlMarkerOf(rh, "STARTING_J");
	} else if (!strcmp(kd->key, "restart.imu_file")) {
		/* --- A keyword file always restarts from Imu.dat; a TOML file
			   says its own -- ---------------------------------------- */

		if (in->startJ != OLD_J || (rh->options->toml && in->ImuRestartFile[0] == '\0') ||
			(!rh->options->toml && (in->PRD_angle_dep != PRD_ANGLE_DEP)))
			s->present = FALSE;
		tomlFmtString(s->text, sizeof(s->text), (rh->options->toml) ? in->ImuRestartFile : IMU_FILENAME);
		s->marker = (rh->options->toml) ? M_SET : tomlMarkerOf(rh, "STARTING_J");
	} else if (!strcmp(kd->key, "restart.jgas")) {
		/* --- Never for a keyword file (it probes for Jgas.dat, B-104) -- */

		if (!rh->options->toml || in->JgasRestartFile[0] == '\0') s->present = FALSE;
		tomlFmtBool(s->text, sizeof(s->text), TRUE);
		s->marker = M_SET;
	} else if (!strcmp(kd->key, "checkpoint.file") || !strcmp(kd->key, "checkpoint.every_iterations") || !strcmp(kd->key, "checkpoint.level") ||
			   !strcmp(kd->key, "checkpoint.level_on_stop")) {
		/* --- Printed only when the file has the table (Q-113): a run without one has the configuration it had -- */

		const CheckpointOptions *ck = &rh->options->checkpoint;

		if (!ck->present) s->present = FALSE;
		if (!strcmp(kd->key, "checkpoint.file")) {
			tomlFmtString(s->text, sizeof(s->text), ck->file);
			s->marker = (ck->fileInFile) ? M_SET : M_DEFAULT;
		} else if (!strcmp(kd->key, "checkpoint.every_iterations")) {
			tomlFmtInt(s->text, sizeof(s->text), ck->everyIterations);
			s->marker = (ck->everyInFile) ? M_SET : M_DEFAULT;
		} else if (!strcmp(kd->key, "checkpoint.level")) {
			tomlFmtString(s->text, sizeof(s->text), ck->level ? "compact" : "exact");
			s->marker = (ck->levelInFile) ? M_SET : M_DEFAULT;
		} else {
			tomlFmtString(s->text, sizeof(s->text), ck->levelOnStop ? "compact" : "exact");
			s->marker = (ck->levelOnStopInFile) ? M_SET : M_DEFAULT;
		}
	} else if (!strcmp(kd->key, "storage.dir")) {
		/* --- The directory of the scratch files, default output.dir -- */

		tomlFmtString(s->text, sizeof(s->text), (in->storageDir[0] != '\0') ? in->storageDir : ".");
		s->marker = (rh->options->storageDirInFile) ? M_SET : M_DEFAULT;
	} else if (!strcmp(kd->key, "output.dir")) {
		/* --- The directory of the outputs, default "." (the working
			   directory, which a keyword-file run always has) -- ------- */

		tomlFmtString(s->text, sizeof(s->text), (in->outputDir[0] != '\0') ? in->outputDir : ".");
		s->marker = (rh->options->outputDirInFile) ? M_SET : M_DEFAULT;
	} else if (!strcmp(kd->key, "output.result_file") || !strcmp(kd->key, "output.state_file") ||
			   !strcmp(kd->key, "output.diagnostics_file") || !strcmp(kd->key, "output.rays_file")) {
		/* --- The HDF5 files of a TOML run (Q-99), "none" for no file; no
			   such file in a keyword-file run -- ----------------------- */

		int         i    = !strcmp(kd->key, "output.result_file") ? 0 : !strcmp(kd->key, "output.state_file")     ? 1
																	: !strcmp(kd->key, "output.diagnostics_file") ? 2
																												  : 3;
		const char *name = (i == 0) ? in->resultFile : (i == 1) ? in->stateFile
												   : (i == 2)   ? in->diagnosticsFile
																: in->raysFile;

		if (!rh->options->toml) s->present = FALSE;
		tomlFmtString(s->text, sizeof(s->text), (name[0] != '\0') ? name : "none");
		s->marker = (rh->options->h5NameInFile[i]) ? M_SET : M_DEFAULT;
	} else if (!strcmp(kd->key, "output.metals") || !strcmp(kd->key, "output.background")) {
		/* --- A keyword-file run writes the analysis files metals.out and
			   brs.out (derived: what the converter writes); a TOML run on
			   request, default false -- ------------------------------- */

		bool_t on    = !strcmp(kd->key, "output.metals") ? in->outputMetals : in->outputBRS;
		bool_t named = !strcmp(kd->key, "output.metals") ? rh->options->outputMetalsInFile : rh->options->outputBRSInFile;

		if (!rh->options->toml) on = TRUE;
		tomlFmtBool(s->text, sizeof(s->text), on);
		s->marker = (rh->options->toml) ? ((named) ? M_SET : M_DEFAULT) : M_DERIVED;
	} else if (!strcmp(kd->key, "output.j")) {
		/* --- A keyword-file run always writes its J file (J_FILE is required) -- */

		tomlFmtBool(s->text, sizeof(s->text), in->JFile[0] != '\0');
		s->marker = (rh->options->toml) ? ((rh->options->jInFile) ? M_SET : M_DEFAULT) : M_DERIVED;
	} else if (!strcmp(kd->key, "output.jgas")) {
		/* --- Keyword file: Jgas.dat for the hybrid PRD approximation; TOML: on request -- */

		if (rh->options->toml) {
			tomlFmtBool(s->text, sizeof(s->text), in->JgasFile[0] != '\0');
			s->marker = (rh->options->jgasInFile) ? M_SET : M_DEFAULT;
		} else {
			tomlFmtBool(s->text, sizeof(s->text), in->PRD_angle_dep == PRD_ANGLE_APPROX);
			s->marker = M_DERIVED;
		}
	} else if (!strcmp(kd->key, "output.opacity")) {
		tomlFmtBool(s->text, sizeof(s->text), strcmp(in->opac_output, "none") != 0);
		s->marker = tomlMarkerOf(rh, "OPACITY_OUTPUT");
	} else if (!strcmp(kd->key, "output.stats")) {
		/* --- stats.toml: a keyword file run always writes it; TOML on request -- */

		tomlFmtBool(s->text, sizeof(s->text), rh->options->outputStats || !rh->options->toml);
		s->marker = (rh->options->toml) ? ((rh->options->statsInFile) ? M_SET : M_DEFAULT) : M_DERIVED;
	} else if (!strcmp(kd->key, "output.radrate")) {
		tomlFmtBool(s->text, sizeof(s->text), strcmp(in->radrateFile, "none") != 0);
		s->marker = tomlMarkerOf(rh, "RADRATE_OUTPUT");
	} else if (!strcmp(kd->key, "output.collrate")) {
		tomlFmtBool(s->text, sizeof(s->text), strcmp(in->collrateFile, "none") != 0);
		s->marker = tomlMarkerOf(rh, "COLLRATE_OUTPUT");
	} else if (!strcmp(kd->key, "output.damping")) {
		tomlFmtBool(s->text, sizeof(s->text), strcmp(in->dampingFile, "none") != 0);
		s->marker = tomlMarkerOf(rh, "DAMPING_OUTPUT");
	} else if (!strcmp(kd->key, "background.kurucz.line_lists")) {
		/* --- Any length: printed straight from the list by tomlPrintList -- */

		s->isList = TRUE;
		s->marker = (rh->options->kurucz.count > 0 || tomlMarkerOf(rh, "KURUCZ_DATA") == M_SET) ? M_SET : M_DEFAULT;
	} else {
		s->present = FALSE;
	}
}
/* ------- end ---------------------------- describe ---------------- */
/* ------- begin -------------------------- printConfig.c ----------- */

rh_status printConfig(RHState *rh, FILE *out)
{
	RHState  *dflt                   = rhStateCreate(rh->model->topology, NULL, NULL);
	char      current[MAX_LINE_SIZE] = "";
	int       k, method = tomlMethodMask(rh);
	unsigned  geom = tomlGeomMask(rh);
	rh_status status;

	/* --- The defaults of this geometry, to tell them from derived
		   values -- ------------------------------------------------- */

	optionsInit(dflt);
	dataLegacyDefaults(dflt);

	for (k = 0; k < tomlNkeys; k++) {
		const KeyDef   *kd = &tomlKeys[k];
		char            table[MAX_LINE_SIZE];
		const TableDef *td;
		Shown           s;

		if (kd->geom && !(kd->geom & geom)) continue;
		tomlTableOfKey(kd->key, table, sizeof(table));
		if ((td = tomlTable(table)) != NULL && td->methods && !(td->methods & method)) continue;

		memset(&s, 0, sizeof(s));
		if (!strncmp(kd->key, "ray.", 4) && rh->commandline.mode != RUN_MODE_RAY) continue;

		/* --- The keys of the file store: not with the memory store -- */

		if (rh->options->input.background_store == BG_STORE_MEMORY &&
			(!strcmp(kd->key, "storage.background.file") || !strcmp(kd->key, "storage.background.reuse") ||
			 !strcmp(kd->key, "ray.background_file")))
			continue;
		if (rh->commandline.columns && !strcmp(kd->key, "polarization.field_file")) continue; /* the field is the cube's */
		if (!strncmp(kd->key, "data.", 5))
			dataDescribe(rh, kd, &s);
		else if (kd->legacy != NULL)
			tomlDescribeSimple(rh, dflt, kd, &s);
		else
			describeSpecial(rh, kd, &s);
		if (!s.present) continue;

		/* --- ERROR_LIMIT not set: no error limit -- ------------------- */

		if (!strcmp(kd->key, "solver.error_limit") && !optionsFind(rh, "ERROR_LIMIT")->set) continue;

		if (strcmp(current, table)) {
			if (current[0] || k > 0) fprintf(out, "\n");
			fprintf(out, "[%s]\n", table);
			snprintf(current, sizeof(current), "%s", table);
		}
		{
			const char *name = kd->key + strlen(table) + 1;

			if (s.isList) {
				tomlPrintList(out, name, &rh->options->kurucz, s.marker);
				continue;
			}
			if (s.isWaves) {
				const RayOptions *ray = &rh->options->ray;
				int               i;

				fprintf(out, "%s%s = [", (s.marker == M_SET) ? "" : "# ", name);
				for (i = 0; i < ray->Nspect; i++) fprintf(out, "%s%d", (i) ? ", " : "", ray->wave_index[i]);
				fprintf(out, "]%s\n", (s.marker == M_SET) ? "" : "  # default");
				continue;
			}
			switch (s.marker) {
			case M_SET: fprintf(out, "%s = %s\n", name, s.text); break;
			case M_DEFAULT: fprintf(out, "# %s = %s  # default\n", name, s.text); break;
			default: fprintf(out, "# %s = %s  # derived\n", name, s.text); break;
			}
		}
	}
	tomlPrintRays(out, &rh->options->outputRays, rh->model->topology);
	fprintf(out, "\n[species]\n");
	status = legacyRadrateFiles(rh); /* a keyword file's restart reads radrate.<ID>.out of every active atom */
	if (status == RH_OK) {
		tomlPrintSpecies(out, "atoms", &rh->options->atoms, NULL);
		tomlPrintSpecies(out, "molecules", &rh->options->molecules, NULL);
	}
	rhStateDestroy(dflt);
	fflush(out);
	return status;
}
/* ------- end ---------------------------- printConfig.c ----------- */