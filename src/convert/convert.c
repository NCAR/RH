/* ------- file: -------------------------- convert.c ----------------

	   --convert (Q-72 c, library rh_io): the TOML configuration
	   equivalent to a keyword file. The program reads the keyword
	   file as a legacy run does (the setters, legacyFinish, the
	   list files, readInputKeywords) and writes the document to standard
	   output (readInputKeywords calls convertConfig with its keyword
	   table, legacykeywords.h), so a value is
	   converted as the legacy run would have used it. The rules are
	   those of docs/CONFIG.md section 4, with the interim rules of
	   Q-72 b (the notes docs/changes/Q-72-2.md, Q-72-3.md):

	   -- only the keywords that were set are written, each under its
		  key (tomlKeys, the table order of CONFIG.md section 3) with
		  the value of its target field; the optional files that are
		  "none" are absent keys;
	   -- keys of a geometry or a solver method that the run does not
		  have, legacy settings that were accepted and ignored, and
		  keywords without a key are left out and named in comments
		  before [species];
	   -- ATOMS_FILE, MOLECULES_FILE and KURUCZ_DATA are the lists
		  that readSpeciesLists read; STARTING_J = OLD_J becomes
		  restart.state_file and restart.j = true with every active
		  atom starting from its old populations, as the core enforces
		  it (Q-100);
	   -- in ray mode (Q-73 c) ray.input is read with the input and
		  written as [ray], with run.mode = "ray", restart.state_file (the
		  mode makes STARTING_J = OLD_J) and the atoms that start from
		  their populations; the 1-D ASCII table of XDR_ENDIAN = FALSE
		  is ray.ascii_table;
	   -- [data] (Q-74 a): data.dir, and the tables whose path is not
		  data.dir/<standard name> as their own keys, so that the
		  document names the files the legacy run reads, the defaults
		  of the legacy front end included (datapaths.c);
	   -- storage.background.store = "file" is written for a 1-D
		  conversion (the legacy front end has the file store only,
		  Q-75), and storage.prd_weights.store = "file" and
		  storage.imu.store = "file" too (Q-76: a converted run writes the
		  PRD_*.dat and Imu.dat files of the legacy run). A 2-D or 3-D
		  conversion with BACKGROUND_FILE = background.dat and no
		  OLD_BACKGROUND writes "memory" for the three, with a note, and
		  no storage.background.file (Q-160); another BACKGROUND_FILE or
		  OLD_BACKGROUND = TRUE keeps "file", with a note. --store=memory
		  or --store=file chooses for all three, in any geometry;
		  the keys of the later steps of the library track (Q-76
		  to Q-78) are not written: the interim behaviour of the reader is
		  the legacy behaviour (readtoml.c); each of those steps
		  extends this file.

	   The document is made in memory and checked with the TOML reader
	   itself (readConfigTomlText, on a state of its own, its warnings
	   discarded): a legacy configuration that the reader would not
	   accept cannot be expressed, and the conversion fails with the
	   reader's message instead of writing a document that does not
	   run. Nothing is written to the stream in that case.

	   --------------------------                      ----------RH-- */

#define _POSIX_C_SOURCE 200809L

#include <stdarg.h>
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
#include "legacydata.h"
#include "legacykeywords.h"

typedef struct {
	RHState              *rh;
	const LegacyKeywords *lk;    /* the keyword table of the file */
	FILE                 *doc;   /* the document so far */
	FILE                 *notes; /* the comments on what is not written */
	char                 *docBuf, *notesBuf;
	size_t                docSize, notesSize;
	char                  current[MAX_LINE_SIZE]; /* the table last written */
	int                   Ntables;
	unsigned              geom;
	int                   method;
	bool_t                memory; /* the three stores are written as "memory" (Q-160) */
	rh_status             status;
} Conv;

/* --- Function prototypes --                          -------------- */

static void note(Conv *C, const char *fmt, ...) __attribute__((format(printf, 2, 3)));

/* ------- begin -------------------------- helpers ----------------- */

/* Text for a comment: control characters (a keyword value or a file name
   can have them) as \xNN, so that the comment stays on its line and the
   document stays TOML -- ---------------------------------------------- */

static void escaped(FILE *f, const char *s)
{
	for (; *s; s++) {
		unsigned char c = (unsigned char) *s;

		if (c < 0x20 || c == 0x7f)
			fprintf(f, "\\x%02x", c);
		else
			fputc(c, f);
	}
}

static void note(Conv *C, const char *fmt, ...)
{
	va_list ap;
	char    buf[4 * MAX_LINE_SIZE];

	va_start(ap, fmt);
	vsnprintf(buf, sizeof(buf), fmt, ap);
	va_end(ap);
	fprintf(C->notes, "# ");
	escaped(C->notes, buf);
	fprintf(C->notes, "\n");
}

/* The table header, once, with a blank line before all but the first */
static void openTable(Conv *C, const char *table)
{
	if (strcmp(C->current, table)) {
		if (C->Ntables++) fprintf(C->doc, "\n");
		fprintf(C->doc, "[%s]\n", table);
		snprintf(C->current, sizeof(C->current), "%s", table);
	}
}

static void emit(Conv *C, const char *table, const char *name, const char *text)
{
	openTable(C, table);
	fprintf(C->doc, "%s = %s\n", name, text);
}

static const Keyword *kw(const Conv *C, const char *legacy)
{
	return legacyFind(C->lk, legacy);
}

/* (KeyDef.legacy names a keyword of the table, or is NULL; one that is not in the table counts as not set) */
static bool_t isSet(const Conv *C, const char *legacy)
{
	const Keyword *k = (legacy != NULL) ? kw(C, legacy) : NULL;

	return k != NULL && k->set;
}

static const char *solverKeyword(const RHState *rh)
{
	switch (rh->options->input.solver) {
	case SOLVER_NG: return "NG";
	case SOLVER_FIXED_POINT: return "FIXED_POINT";
	case SOLVER_NEWTON_KRYLOV: return "NEWTON_KRYLOV";
	default: return "ANDERSON";
	}
}

static const char *geomKeyword(const RHState *rh)
{
	return (rh->model->topology == TWO_D_PLANE)     ? "plane_2d"
		   : (rh->model->topology == THREE_D_PLANE) ? "plane_3d"
													: "plane_1d";
}

/* Q-160: the stores of the conversion. A 2-D or 3-D run that names the default background.dat and does not reuse it
   gets "memory" for the three (the memory store is the TOML default and gives the same results); any other 2-D or 3-D
   run keeps "file", with a note; so does 1-D (the legacy file set). --store=memory|file overrides this for all three
   and every geometry; --store=memory with OLD_BACKGROUND = TRUE, or with BACKGROUND_RAY_FILE in ray mode (both need
   the file) is an error */

static void chooseStores(Conv *C)
{
	const RHState *rh      = C->rh;
	int            choice  = rh->commandline.convertStore;
	bool_t         twoD3D  = (rh->model->topology == TWO_D_PLANE || rh->model->topology == THREE_D_PLANE);
	const char    *name    = isSet(C, "BACKGROUND_FILE") ? kw(C, "BACKGROUND_FILE")->value : "background.dat";
	bool_t         reuse   = rh->options->input.old_background;
	bool_t         rayFile = (rh->commandline.mode == RUN_MODE_RAY && isSet(C, "BACKGROUND_RAY_FILE"));
	bool_t         dflt    = (!strcmp(name, "background.dat") || !strcmp(name, "./background.dat"));

	C->memory = FALSE;
	if (choice == 1 && (reuse || rayFile)) {
		C->status = Fail(C->rh, RH_E_INPUT, "convertConfig",
						 "--store=memory conflicts with %s: it needs the file store of the background (remove one of them)",
						 reuse ? "OLD_BACKGROUND = TRUE (the reuse of background.dat)"
							   : "BACKGROUND_RAY_FILE (the background file of the ray run)");
		return;
	}
	if (choice == 1) {
		C->memory = TRUE;
	} else if (choice == 0 && twoD3D) {
		if (!reuse && !rayFile && dflt)
			C->memory = TRUE;
		else
			note(C, "%s: the stores of the background, the PRD weights and the angle-dependent intensities are written as"
					" \"file\" (the TOML default is the memory store; --store=memory selects it for this conversion)",
				 reuse ? "OLD_BACKGROUND = TRUE" : rayFile ? "BACKGROUND_RAY_FILE"
														   : "BACKGROUND_FILE is not background.dat");
	}
	if (C->memory)
		note(C, "the converted %s run keeps the background, the PRD weights and the angle-dependent intensities in memory"
				" (the TOML default); the legacy run wrote background.dat, PRD_*.dat and Imu.dat. store = \"file\" under"
				" [storage.background], [storage.prd_weights] and [storage.imu] brings the file store back",
			 geomKeyword(rh));
}

static bool_t hasField(const Conv *C)
{
	return strcmp(C->rh->options->input.Stokes_input, "none") != 0;
}
/* ------- end ---------------------------- helpers ----------------- */

/* ------- begin -------------------------- specialKey -------------- */

/* The keys that have no keyword of their own or a different shape:
   what each writes, and says about what it leaves out */

static void convertAngles(Conv *C, const KeyDef *kd, const char *table, const char *name)
{
	const RHState  *rh     = C->rh;
	const AngleSet *as     = &rh->options->input.angleSet;
	bool_t          oneD   = (rh->model->topology == ONE_D_PLANE);
	bool_t          oneRay = (as->set == SET_VERTICAL || as->set == SET_EDDINGTON);
	char            text[MAX_LINE_SIZE];

	if (!strcmp(kd->key, "angles.set")) {
		if (oneD) {
			if (oneRay || as->set == SET_GAUSS_LOBATTO) {
				tomlFmtString(text, sizeof(text), tomlAngleName(as));
				emit(C, table, name, text);
			} else if (isSet(C, "ANGLE_SET") && as->set != NO_SET) {
				note(C, "ANGLE_SET = %s: not written (plane_1d ignores it: Gauss-Legendre with NRAYS rays)",
					 kw(C, "ANGLE_SET")->value);
			}
		} else if (as->set == NO_SET) {
			C->status = Fail(C->rh, RH_E_INPUT, "convertConfig",
							 "ANGLE_SET is not set: %s needs an angle set (angles.set), the legacy front end"
							 " fails later, when the rays are made",
							 geomKeyword(rh));
		} else {
			tomlFmtString(text, sizeof(text), tomlAngleName(as));
			emit(C, table, name, text);
		}
	} else if (!strcmp(kd->key, "angles.n_rays")) {
		if (oneD && !oneRay) {
			tomlFmtInt(text, sizeof(text), rh->options->input.Nrays);
			emit(C, table, name, text);
		} else if (isSet(C, "NRAYS")) {
			if (oneD)
				note(C, "NRAYS = %s: not written (angles.set = \"%s\" has one ray)", kw(C, "NRAYS")->value,
					 tomlAngleName(as));
			else
				note(C, "NRAYS = %s: not written (%s derives the rays from angles.set)",
					 kw(C, "NRAYS")->value, geomKeyword(rh));
		}
	} else if (!oneD && as->set == SET_GL) { /* n_inclination, n_azimuth */
		tomlFmtInt(text, sizeof(text), !strcmp(kd->key, "angles.n_inclination") ? as->Ninclination : as->Nazimuth);
		emit(C, table, name, text);
	}
}

static void convertRate(Conv *C, const char *table, const char *name, const char *legacy,
						const char *conventional, const char *files)
{
	const Keyword *k = kw(C, legacy);

	if (k == NULL || !k->set || !strcmp(k->value, "none")) return;
	emit(C, table, name, "true");
	if (strcmp(k->value, conventional))
		note(C, "%s = %s: the name is not kept (the files are %s, one per active atom)", legacy, k->value,
			 files);
}

/* The three stores (Q-75, Q-76): the legacy front end has the file store only, so a 1-D conversion writes "file" for
   each (before the file of the background, and so that the converted run writes the legacy files); a 2-D or 3-D
   conversion writes "memory" and one note for all three (Q-160) */

static void convertStore(Conv *C, const KeyDef *kd, const char *table, const char *name)
{
	(void) kd;
	emit(C, table, name, C->memory ? "\"memory\"" : "\"file\"");
}

static void convertSpecial(Conv *C, const KeyDef *kd, const char *table, const char *name)
{
	const RHState *rh = C->rh;
	char           text[MAX_LINE_SIZE];

	if (!strcmp(kd->key, "run.geometry")) {
		tomlFmtString(text, sizeof(text), geomKeyword(rh));
		emit(C, table, name, text);
	} else if (!strcmp(kd->key, "run.stop_file")) {
		/* a keyword file run polls STOP_RH; a TOML file asks for it */
		emit(C, table, name, "\"STOP_RH\"");
	} else if (!strcmp(kd->key, "run.mode")) {
		/* the default is not written */
		if (rh->commandline.mode == RUN_MODE_GCHECK) emit(C, table, name, "\"gcheck\"");
		if (rh->commandline.mode == RUN_MODE_RAY) emit(C, table, name, "\"ray\"");
	} else if (!strncmp(kd->key, "ray.", 4)) {
		const RayOptions *ray = &rh->options->ray;

		/* --- ray.input, in ray mode; the third cosine is not written -- */

		if (rh->commandline.mode != RUN_MODE_RAY || (kd->geom && !(kd->geom & C->geom))) return;
		if (!strcmp(kd->key, "ray.wavelengths")) {
			int i;

			openTable(C, table);
			fprintf(C->doc, "%s = [", name);
			for (i = 0; i < ray->Nspect; i++) fprintf(C->doc, "%s%d", (i) ? ", " : "", ray->wave_index[i]);
			fprintf(C->doc, "]\n");
		} else if (!strcmp(kd->key, "ray.ascii_table")) {
			if (ray->ascii_table) emit(C, table, name, "true");
		} else {
			tomlFmtFloat(text, sizeof(text),
						 (!strcmp(kd->key, "ray.muz")) ? ray->muz : (!strcmp(kd->key, "ray.mux")) ? ray->mux
																								  : ray->muy);
			emit(C, table, name, text);
		}
	} else if (!strncmp(kd->key, "angles.", 7)) {
		convertAngles(C, kd, table, name);
	} else if (!strcmp(kd->key, "chemistry.non_ice_file")) {
		/* --- NON_ICE reads the molecules.out of the working directory:
			   the TOML run names it (B-105) -- ------------------------ */

		const TableDef *td = tomlTable(table);

		if (!rh->options->input.NonICE || !isSet(C, "NON_ICE")) return;
		if (td && td->methods && !(td->methods & C->method)) return;
		if (strcmp(rh->options->input.nonIceFile, "state.h5") != 0)
			note(C, "NON_ICE: %s is the molecules.out of an XDR run; the TOML run reads the concentrations from the "
					"/molecules of a state file, state.h5 here (Q-100)",
				 rh->options->input.nonIceFile);
		emit(C, table, name, "\"state.h5\"");
	} else if (!strcmp(kd->key, "storage.background.store") || !strcmp(kd->key, "storage.prd_weights.store") ||
			   !strcmp(kd->key, "storage.imu.store")) {
		convertStore(C, kd, table, name);
	} else if (!strcmp(kd->key, "polarization.field_format")) {
		if (!isSet(C, "XDR_ENDIAN")) return;
		if (hasField(C)) {
			tomlFmtString(text, sizeof(text), rh->options->input.xdr_endian ? "xdr" : "native");
			emit(C, table, name, text);
		} else {
			note(C, "XDR_ENDIAN = %s: not written (no magnetic field file is read)", kw(C, "XDR_ENDIAN")->value);
		}
	} else if (!strcmp(kd->key, "restart.state_file")) {
		/* --- A TOML run restarts from the state.h5 of the earlier run (Q-100): the file of a TOML run of the
			   same configuration stands for the XDR files a keyword run restarts from -- --------------- */

		bool_t any = (rh->options->input.startJ == OLD_J);
		int    n;

		for (n = 0; n < rh->options->atoms.count; n++) any = any || rh->options->atoms.entry[n].initial == OLD_POPULATIONS;
		for (n = 0; n < rh->options->molecules.count; n++) any = any || rh->options->molecules.entry[n].initial == OLD_POPULATIONS;
		if (!any) return;
		if (rh->commandline.toState) {
			/* --- rh-convert --to-state (Q-107): the file the conversion writes from the files of the keyword run -- */

			tomlFmtString(text, sizeof(text), rh->commandline.toStateFile);
			emit(C, table, name, text);
			note(C, "restart.state_file = %s is the state file that rh --convert --to-state writes from the XDR files the keyword run"
					" restarts from (the J file %s and J20.out, the populations and radiative rates files of the atoms and molecules)",
				 text, rh->options->input.JFile);
			return;
		}
		emit(C, table, name, "\"state.h5\"");
		note(C, "restart.state_file = \"state.h5\" stands for the XDR files the keyword run restarts from (the J file %s and J20.out, the"
				" populations and radiative rates files of the atoms and molecules): a TOML run reads them from the state.h5 written by a"
				" TOML run of the earlier configuration; the XDR files cannot be read",
			 rh->options->input.JFile);
	} else if (!strcmp(kd->key, "restart.j")) {
		if (rh->options->input.startJ == OLD_J) emit(C, table, name, "true");
	} else if (!strcmp(kd->key, "restart.imu_file")) {
		/* --- The angle-dependent intensities of the earlier run: the
			   legacy program always reads Imu.dat for them -- --------- */

		if (rh->options->input.startJ == OLD_J && rh->options->input.PRD_angle_dep == PRD_ANGLE_DEP) {
			tomlFmtString(text, sizeof(text), IMU_FILENAME);
			emit(C, table, name, text);
		}
	} else if (!strcmp(kd->key, "restart.jgas")) {
		/* --- Not written: a legacy run restarts Jgas from a Jgas.dat that
			   happens to be in the working directory (B-104), a TOML run
			   only from a file it names. Said, when it would matter -- */

		FILE *fp = (rh->options->input.PRD_angle_dep == PRD_ANGLE_APPROX) ? fopen("Jgas.dat", "r") : NULL;

		if (fp != NULL && rh->commandline.toState) {
			/* --- --to-state reads Jgas.dat into the state file: the restart takes it from there -- */

			fclose(fp);
			emit(C, table, name, "true");
		} else if (fp != NULL) {
			fclose(fp);
			note(C, "Jgas.dat is in the working directory: a keyword-file run restarts Jgas from it with"
					" PRD_ANGLE_DEP = PRD_ANGLE_APPROX; this configuration does not (restart.jgas, not written)");
			Warning(C->rh, "convertConfig", "Jgas.dat is in the working directory: a keyword-file run reads it for\n"
											" PRD_ANGLE_DEP = PRD_ANGLE_APPROX, the converted configuration does not;\n"
											" set restart.state_file and restart.jgas = true to restart from the state.h5 of the earlier run");
		}
	} else if (!strcmp(kd->key, "output.metals") || !strcmp(kd->key, "output.background")) {
		/* --- A keyword-file run writes metals.out and brs.out in every
			   run (brs.out: the file store's index, which is the copy
			   asked for here when there is no directory), so the converted
			   run asks for them (Q-78 c) -- -------------------------- */

		emit(C, table, name, "true");
	} else if (!strcmp(kd->key, "output.jgas")) {
		/* --- Jgas.dat is written for the hybrid PRD approximation (the
			   writer's other conditions, active PRD lines and J, are
			   the same in both runs) -- ------------------------------- */

		if (rh->options->input.PRD_angle_dep == PRD_ANGLE_APPROX) emit(C, table, name, "true");
	} else if (!strcmp(kd->key, "output.j")) {
		/* --- The keyword file run always writes J.dat, under J_FILE; a
			   TOML run has the one name -- ---------------------------- */

		if (kw(C, "J_FILE")->value[0] == '\0') return;
		emit(C, table, name, "true");
		if (strcmp(kw(C, "J_FILE")->value, "J.dat") != 0)
			note(C, "J_FILE = %s: the name is not kept (output.j writes the J of state.h5)", kw(C, "J_FILE")->value);
	} else if (!strcmp(kd->key, "output.opacity")) {
		const Keyword *k = kw(C, "OPACITY_OUTPUT");

		if (!k->set || !strcmp(k->value, "none")) return;
		emit(C, table, name, "true");
		if (strcmp(k->value, "opacity.out") != 0)
			note(C, "OPACITY_OUTPUT = %s: the name is not kept (output.opacity writes the opacity of diagnostics.h5)", k->value);
	} else if (!strncmp(kd->key, "output.", 7) && strstr(kd->key, "_file") != NULL) {
		/* --- The HDF5 files are not in a keyword-file run: the defaults
			   of the converted run apply. The XDR files have fixed names
			   in a TOML run: said when a keyword file renamed them -- --- */

		if (!strcmp(kd->key, "output.result_file")) {
			static const char *const legacy[3][2] = {
				{"ATMOS_OUTPUT", "atmos.out"}, {"GEOMETRY_OUTPUT", "geometry.out"}, {"SPECTRUM_OUTPUT", "spectrum.out"}};
			int n;

			for (n = 0; n < 3; n++) {
				const Keyword *k = kw(C, legacy[n][0]);

				if (k->set && strcmp(k->value, legacy[n][1]) != 0)
					note(C, "%s = %s: the name is not kept (a TOML run writes %s)", legacy[n][0], k->value,
						 legacy[n][1]);
			}
		}
	} else if (!strcmp(kd->key, "output.dir") || !strcmp(kd->key, "storage.dir")) {
		/* --- A keyword-file run writes in the working directory -- --- */
	} else if (!strcmp(kd->key, "output.stats")) {
		/* --- and always writes stats.toml (Q-79) -- ------------------- */

		emit(C, table, name, "true");
	} else if (!strcmp(kd->key, "output.radrate")) {
		convertRate(C, table, name, "RADRATE_OUTPUT", "radrate.out", "radrate.<ID>.out");
	} else if (!strcmp(kd->key, "output.collrate")) {
		convertRate(C, table, name, "COLLRATE_OUTPUT", "collrate.out", "collrate.<ID>.out");
	} else if (!strcmp(kd->key, "output.damping")) {
		convertRate(C, table, name, "DAMPING_OUTPUT", "damping.out", "damping.<ID>.out");
	} else if (!strcmp(kd->key, "background.kurucz.line_lists")) {
		if (rh->options->kurucz.named && rh->options->kurucz.count > 0) {
			openTable(C, table);
			tomlPrintList(C->doc, name, &rh->options->kurucz, M_SET);
		}
	}
}
/* ------- end ---------------------------- specialKey -------------- */

/* ------- begin -------------------------- convertData ------------- */

/* [data] (CONFIG.md 4): the paths of the tables as the legacy run reads
   them, which includes the defaults (HMINUS_BF_DATA, GAUNT_FF_DATA and
   the hard-coded Barklem tables are in ../../Atoms): data.dir, and the
   table whose path is not data.dir/<standard name> as its own key
   (legacydata.c, dataPlanConvert) -- ------------------------------- */

static void convertData(Conv *C, const KeyDef *kd, const char *table, const char *name)
{
	DataPlan plan;
	char     text[MAX_LINE_SIZE];
	int      n;

	dataPlanConvert(C->rh, &plan);
	if (!strcmp(kd->key, "data.dir")) {
		tomlFmtString(text, sizeof(text), plan.dir);
		emit(C, table, name, text);
		return;
	}
	for (n = 0; n < DATA_NPATHS; n++)
		if (!strcmp(dataPaths[n].key, kd->key) && plan.own[n]) {
			tomlFmtString(text, sizeof(text), dataPathValue(C->rh, &dataPaths[n]));
			emit(C, table, name, text);
		}
}
/* ------- end ---------------------------- convertData ------------- */

/* ------- begin -------------------------- convertKeys ------------- */

/* A keyword that was set and has a key, in the tables of CONFIG.md
   section 3: written when the key applies to the run, else named in a
   comment (the legacy front end accepted and ignored it) */

static void convertSimple(Conv *C, const KeyDef *kd, const char *table, const char *name, bool_t applies)
{
	const Keyword *k = kw(C, kd->legacy);
	Shown          s;

	if (k == NULL || !k->set) return;
	if (!applies) {
		if (kd->geom && !(kd->geom & C->geom))
			note(C, "%s = %s: not written (%s is not used in %s)", kd->legacy, k->value, kd->key,
				 geomKeyword(C->rh));
		else
			note(C, "%s = %s: not written ([%s] is not used with SOLVER = %s)", kd->legacy, k->value, table,
				 solverKeyword(C->rh));
		return;
	}
	if (!strcmp(kd->legacy, "N_THREADS") && atoi(k->value) < 1) {
		note(C, "N_THREADS = %s: not written (one thread is the default)", k->value);
		return;
	}
	if (!strcmp(kd->legacy, "B_STRENGTH_CHAR") && !hasField(C)) {
		note(C, "B_STRENGTH_CHAR = %s: not written (no magnetic field file is read; the legacy front end"
				" ignores it)",
			 k->value);
		return;
	}
	if ((!strcmp(kd->key, "storage.background.file") || !strcmp(kd->key, "storage.background.reuse")) && C->memory)
		return; /* (the memory store has no file and nothing to reuse; the note of the store says so) */
	memset(&s, 0, sizeof(s));
	tomlDescribeSimple(C->rh, kd, &s);
	if (s.present) emit(C, table, name, s.text);
}

static void convertKeys(Conv *C)
{
	int k;

	chooseStores(C);
	for (k = 0; k < tomlNkeys && C->status == RH_OK; k++) {
		const KeyDef   *kd = &tomlKeys[k];
		char            table[MAX_LINE_SIZE];
		const TableDef *td;
		bool_t          applies;

		tomlTableOfKey(kd->key, table, sizeof(table));

		/* --- [ray] is for ray mode: BACKGROUND_RAY_FILE of another mode is named --- */

		if (!strcmp(table, "ray") && C->rh->commandline.mode != RUN_MODE_RAY) {
			if (kd->legacy != NULL && isSet(C, kd->legacy))
				note(C, "%s = %s: not written (%s is for ray mode only)", kd->legacy, kw(C, kd->legacy)->value, kd->key);
			continue;
		}
		td      = tomlTable(table);
		applies = !(kd->geom && !(kd->geom & C->geom)) && !(td && td->methods && !(td->methods & C->method));

		if (!strncmp(kd->key, "data.", 5))
			convertData(C, kd, table, kd->key + strlen(table) + 1);
		else if (kd->legacy == NULL)
			convertSpecial(C, kd, table, kd->key + strlen(table) + 1);
		else
			convertSimple(C, kd, table, kd->key + strlen(table) + 1, applies);
	}
}
/* ------- end ---------------------------- convertKeys ------------- */

/* ------- begin -------------------------- convertSpecies ---------- */

/* The list of atoms or molecules, as the core would use it: with
   STARTING_J = OLD_J every active atom starts from its populations
   file; a populations file that is not read is dropped, with a comment
   above the entry. A line that names no initial solution fails, as the
   core does when it builds the model -- ---------------------------- */

static rh_status convertSpecies(Conv *C, bool_t isAtom, const char *name, const char *listFile)
{
	const SpeciesList *in = isAtom ? &C->rh->options->atoms : &C->rh->options->molecules;
	SpeciesList        out;
	char             **comment = NULL;
	rh_status          status  = RH_OK;
	int                n;

	out.count = in->count;
	out.entry = NULL;
	if (in->count > 0) {
		out.entry = (SpeciesEntry *) callocOrAbort((size_t) in->count, sizeof(SpeciesEntry));
		comment   = (char **) callocOrAbort((size_t) in->count, sizeof(char *));
	}
	for (n = 0; n < in->count && status == RH_OK; n++) {
		SpeciesEntry *e = &out.entry[n];
		char          text[2 * MAX_LINE_SIZE];

		*e = in->entry[n];
		if (e->initial == UNKNOWN) {
			status = Fail(C->rh, RH_E_INPUT, "convertConfig",
						  "%s: entry %d (%s) names no initial solution in its third field (%s)", listFile, n + 1,
						  e->file, isAtom ? "LTE_POPULATIONS, ZERO_RADIATION or OLD_POPULATIONS" : "LTE_POPULATIONS or OLD_POPULATIONS");
			break;
		}
		text[0] = '\0';
		if (isAtom && e->active && C->rh->options->input.startJ == OLD_J) {
			if (e->populations_file == NULL) {
				status = Fail(C->rh, RH_E_INPUT, "convertConfig",
							  "%s: entry %d (%s) is ACTIVE and STARTING_J = OLD_J starts it from old populations,"
							  " but its line names no populations file (fourth field)",
							  listFile, n + 1, e->file);
				break;
			}
			if (e->initial != OLD_POPULATIONS)
				snprintf(text, sizeof(text), "STARTING_J = OLD_J: this active atom starts from %s",
						 e->populations_file);
			e->initial = OLD_POPULATIONS;
		}
		if (e->initial == OLD_POPULATIONS && e->populations_file != NULL && text[0] == '\0')
			snprintf(text, sizeof(text), "the populations of %s (and the rates of an active atom) come from restart.state_file", e->populations_file);
		if (e->initial != OLD_POPULATIONS && e->populations_file != NULL) {
			snprintf(text, sizeof(text), "%s also names %s (an output name; ignored)", listFile,
					 e->populations_file);
			e->populations_file = NULL;
		}
		if (text[0]) {
			char  *s = (char *) callocOrAbort(4 * strlen(text) + 1, 1);
			char  *q = s;
			size_t i;

			for (i = 0; text[i]; i++) {
				unsigned char c = (unsigned char) text[i];

				if (c < 0x20 || c == 0x7f)
					q += sprintf(q, "\\x%02x", c);
				else
					*q++ = (char) c;
			}
			comment[n] = s;
		}
	}
	if (status == RH_OK) {
		fprintf(C->doc, "%s", isAtom ? "[species]\n" : "");
		tomlPrintSpecies(C->doc, name, &out, (const char *const *) comment);
	}
	for (n = 0; n < in->count; n++) free(comment ? comment[n] : NULL);
	free(comment);
	free(out.entry);
	return status;
}
/* ------- end ---------------------------- convertSpecies ---------- */

/* ------- begin -------------------------- checkDocument ----------- */

/* The document, read by the TOML reader as a run would read it, into
   a state of its own; its warnings (a field file without a
   characteristic field strength: the legacy front end gave the same)
   are the ones the run gives, not the conversion's -- --------------- */

static rh_status checkDocument(RHState *rh, const char *text, size_t length)
{
	RHState  *probe;
	FILE     *null;
	rh_status status;

	RH_TRY(rhStateCreate(rh->model->topology, NULL, NULL, &probe));
	null                       = fopen("/dev/null", "w");
	probe->commandline.mode    = rh->commandline.mode;
	probe->commandline.logfile = null;
	status                     = readConfigTomlText(probe, "the converted document", text, length);
	if (status != RH_OK)
		status = Fail(rh, RH_E_INPUT, "convertConfig",
					  "the keyword file cannot be expressed as a TOML configuration; the TOML reader"
					  " rejects what it gives:\n%s",
					  probe->error.message ? probe->error.message : "(no message)");
	ClearError(probe);
	rhStateDestroy(probe);
	if (null) fclose(null);
	return status;
}
/* ------- end ---------------------------- checkDocument ----------- */

/* ------- begin -------------------------- convertConfig.c --------- */

static void header(Conv *C)
{
	const RHState *rh = C->rh;
	char           buf[6 * MAX_LINE_SIZE];
	int            n;

	n = snprintf(buf, sizeof(buf), "# RH configuration for %s, converted by rh-convert from %s,\n# %s, %s",
				 geomKeyword(rh), rh->commandline.inputFile, rh->options->input.atoms_input,
				 rh->options->input.molecules_input);
	if (rh->options->kurucz.named && n < (int) sizeof(buf))
		n += snprintf(buf + n, sizeof(buf) - (size_t) n, ", %s", rh->options->input.KuruczData);
	if (n < (int) sizeof(buf)) n += snprintf(buf + n, sizeof(buf) - (size_t) n, ".\n");
	if (rh->options->kurucz.named && rh->options->kurucz.count < 1 && n < (int) sizeof(buf))
		snprintf(buf + n, sizeof(buf) - (size_t) n, "# %s names no line lists.\n", rh->options->input.KuruczData);
	{
		/* --- The newline between the two lines is the only one kept -- */
		const char *s;

		for (s = buf; *s; s++) {
			unsigned char c = (unsigned char) *s;

			if (c == '\n' || (c >= 0x20 && c != 0x7f))
				fputc(c, C->doc);
			else
				fprintf(C->doc, "\\x%02x", c);
		}
	}
	fprintf(C->doc, "\n");
}

rh_status convertConfig(RHState *rh, const LegacyKeywords *lk, FILE *out)
{
	Conv      C;
	rh_status status;

	memset(&C, 0, sizeof(C));
	C.rh     = rh;
	C.lk     = lk;
	C.geom   = tomlGeomMask(rh);
	C.method = tomlMethodMask(rh);
	C.status = RH_OK;
	C.doc    = open_memstream(&C.docBuf, &C.docSize);
	C.notes  = open_memstream(&C.notesBuf, &C.notesSize);
	if (C.doc == NULL || C.notes == NULL) {
		if (C.doc) fclose(C.doc);
		if (C.notes) fclose(C.notes);
		free(C.docBuf);
		free(C.notesBuf);
		return Fail(rh, RH_E_NOMEM, "convertConfig", "Unable to make the document in memory");
	}

	header(&C);
	convertKeys(&C);

	/* --- Keywords that have no key, and are only named -- ------------ */

	if (C.status == RH_OK) {
		static const struct {
			const char *keyword, *why;
		} dropped[] = {{"COOLING_OUTPUT", "the file was never written"},
					   {"LIMIT_MEMORY", "J and the profiles stay in memory"},
					   {"PRINT_CPU", "run statistics go to stats.toml"}};
		size_t n;

		for (n = 0; n < sizeof(dropped) / sizeof(dropped[0]); n++) {
			const Keyword *k = legacyFind(lk, dropped[n].keyword);

			if (k != NULL && k->set && strcmp(k->value, "none")) note(&C, "%s = %s: dropped (%s)", k->keyword, k->value, dropped[n].why);
		}
		if (rh->options->input.limit_memory && isSet(&C, "LIMIT_MEMORY"))
			Warning(rh, "convertConfig",
					"LIMIT_MEMORY = %s is dropped: a TOML run keeps J in memory, which changes the memory"
					" footprint (notably in 3-D)",
					kw(&C, "LIMIT_MEMORY")->value);
		fclose(C.notes);
		C.notes = NULL;
		if (C.notesSize > 0) fprintf(C.doc, "\n%s", C.notesBuf);
		fprintf(C.doc, "\n");
		C.status = convertSpecies(&C, TRUE, "atoms", rh->options->input.atoms_input);
		if (C.status == RH_OK) C.status = convertSpecies(&C, FALSE, "molecules", rh->options->input.molecules_input);
	}
	if (C.notes) fclose(C.notes);
	fclose(C.doc);
	status = C.status;

	/* --- What the reader would say to it -- --------------------------- */

	if (status == RH_OK) status = checkDocument(rh, C.docBuf, C.docSize);
	if (status == RH_OK) {
		/* --- A full disk or an exceeded quota must not leave a
			   truncated document and status 0 -- ------------------ */

		if (fwrite(C.docBuf, 1, C.docSize, out) != C.docSize || fflush(out) != 0 || ferror(out))
			status = Fail(rh, RH_E_DATA, "convertConfig", "Cannot write the converted configuration to"
														  " standard output (disk full?)");
	}
	free(C.docBuf);
	free(C.notesBuf);
	return status;
}
/* ------- end ---------------------------- convertConfig.c --------- */
