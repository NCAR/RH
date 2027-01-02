/* ------- file: -------------------------- listkeys.c --------------

	   --list-keys (Q-136, library rh_io_read): every key of the TOML
	   configuration as JSON on one stream, for the generated
	   configuration reference of the user manual (docs/user/keys.json
	   is this output; a test compares the two). One entry per entry of
	   tomlKeys[], in its order:

		   key, type (bool, int, float, string, enum, string_list,
		   int_list), values (an enumeration), default, default_note
		   (when the default depends on another key), required,
		   geometries, methods ("all", or the solver methods whose table
		   the key is in), legacy (the keyword, or null),
		   applies_when (when the key belongs to a geometry or mode that
		   the geometry list does not say)

	   default is what the program uses when the key is absent: one value
	   when it is the same in every geometry the key exists in, else an
	   object {"1d": ..., "2d": ..., "3d": ...}; null when there is none
	   (a required key, an optional file that is "not there", a value
	   computed at run time). The defaults of the simple keys are the
	   values of their targets after optionsInit (for each topology),
	   turned into the TOML value with the same enumeration tables as
	   --show-config (tomlkeys.c) and the same formatters (tomlwrite.c).
	   The other keys are written in the table below, where the reader
	   (readtoml.c) has them; a key in neither place is an error, so that
	   a new key cannot be forgotten. The output has nothing that varies
	   between builds.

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

/* --- The defaults, the allowed values and the conditions that the targets do not
	   have. dflt: the JSON text of the default in every geometry, NULL: from the
	   target (optionsInit); dflt23: the text for 2-D and 3-D where it differs
	   from dflt; values: the JSON array of the allowed strings of a string key
	   that is an enumeration (values23 for 2-D and 3-D) -- ----------------- */

typedef struct {
	const char *key;
	const char *dflt, *dflt23;
	const char *dnote;
	const char *applies;
	const char *values, *values23;
	bool_t      required;
} KeyInfo;

#define COLUMNS "run.geometry = \"columns\""
#define RAYMODE "run.mode = \"ray\""

static const KeyInfo info[] = {
	{"run.geometry", "null", NULL, "from --geometry or this key", NULL, "[\"plane_1d\", \"plane_2d\", \"plane_3d\", \"columns\"]", NULL, TRUE},
	{"run.mode", "\"run\"", NULL, NULL, NULL, "[\"run\", \"ray\", \"gcheck\"]", NULL, FALSE},
	{"run.threads", "1", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"run.stop_file", "null", NULL, "absent: no polling", NULL, NULL, NULL, FALSE},
	{"columns.snapshot", "0", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"columns.x_start", "0", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"columns.x_end", "null", NULL, "absent: all", COLUMNS, NULL, NULL, FALSE},
	{"columns.x_step", "1", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"columns.y_start", "0", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"columns.y_end", "null", NULL, "absent: all", COLUMNS, NULL, NULL, FALSE},
	{"columns.y_step", "1", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"columns.gravity", "4.44", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"columns.vturb_multiplier", "1.0", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"columns.warm_start", "false", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"columns.precision", "\"single\"", NULL, NULL, COLUMNS, "[\"single\", \"double\"]", NULL, FALSE},
	{"columns.write_populations", "false", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"columns.max_failures", "0", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"columns.rerun", "false", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"ray.mux", "null", NULL, "required in ray mode", RAYMODE, NULL, NULL, FALSE},
	{"ray.muy", "null", NULL, "required in ray mode", RAYMODE, NULL, NULL, FALSE},
	{"ray.muz", "null", NULL, "required in ray mode", RAYMODE, NULL, NULL, FALSE},
	{"ray.wavelengths", "[]", NULL, "empty: every wavelength", RAYMODE, NULL, NULL, FALSE},
	{"ray.background_file", NULL, NULL, NULL, RAYMODE, NULL, NULL, FALSE},
	{"ray.ascii_table", "false", NULL, NULL, RAYMODE, NULL, NULL, FALSE},
	{"atmosphere.file", "null", NULL, "required", NULL, NULL, NULL, TRUE},
	{"atmosphere.depth_cut.t_max", "null", NULL, "absent: no cut", NULL, NULL, NULL, FALSE},
	{"atmosphere.depth_refine.enabled", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"atmosphere.depth_refine.points", "0", NULL, "0: as many as the atmosphere has after a cut", NULL, NULL, NULL, FALSE},
	{"atmosphere.depth_refine.tau_max", "100.0", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"atmosphere.depth_refine.t_weight", "1.0", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"abundances.file", "null", NULL, "required", NULL, NULL, NULL, TRUE},
	{"angles.set", "\"gauss_legendre\"", "null", "required in 2-D and 3-D", NULL,
	 "[\"gauss_legendre\", \"vertical\", \"gauss_lobatto\", \"eddington\"]",
	 "[\"a2\", \"a4\", \"a6\", \"a8\", \"b4\", \"b6\", \"b8\", \"vertical\", \"gl\"]", FALSE},
	{"angles.n_rays", "null", NULL, "required with angles.set = \"gauss_legendre\" or \"gauss_lobatto\"", NULL, NULL, NULL, FALSE},
	{"angles.n_inclination", "null", NULL, "required with angles.set = \"gl\"", NULL, NULL, NULL, FALSE},
	{"angles.n_azimuth", "null", NULL, "required with angles.set = \"gl\"", NULL, NULL, NULL, FALSE},
	{"lines.vmicro_kms", "null", NULL, "required", NULL, NULL, NULL, TRUE},
	{"chemistry.non_ice_file", "null", NULL, "required with chemistry.non_ice = true", "chemistry.non_ice = true", NULL, NULL, FALSE},
	{"background.kurucz.line_lists", "[]", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"background.scattering.iter_limit", "null", NULL,
	 "derived: 0.1 times the tighter of solver.iter_limit and solver.error_limit, at most solver.newton.noise with solver.method = \"newton_krylov\"",
	 NULL, NULL, NULL, FALSE},
	{"data.dir", "null", NULL, "the installed data directory (share/rh)", NULL, NULL, NULL, FALSE},
	{"data.kurucz_pf", "null", NULL, "data.dir/pf_Kurucz.input", NULL, NULL, NULL, FALSE},
	{"data.hminus_bf", "null", NULL, "data.dir/Hminus_bf.ecsv", NULL, NULL, NULL, FALSE},
	{"data.gaunt_ff", "null", NULL, "data.dir/gauntff.dat", NULL, NULL, NULL, FALSE},
	{"data.barklem_sp", "null", NULL, "data.dir/Barklem_spdata.dat", NULL, NULL, NULL, FALSE},
	{"data.barklem_pd", "null", NULL, "data.dir/Barklem_pddata.dat", NULL, NULL, NULL, FALSE},
	{"data.barklem_df", "null", NULL, "data.dir/Barklem_dfdata.dat", NULL, NULL, NULL, FALSE},
	{"formal_solution.source", "\"bezier3\"", "\"bezier2_path\"", "derived from the geometry when not set", NULL, NULL, NULL, FALSE},
	{"polarization.field_format", "\"xdr\"", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"prd.damping", NULL, NULL, "1.0 with solver.method = \"ng\" when not set", NULL, NULL, NULL, FALSE},
	{"solver.n_max_iter", "null", NULL, "required", NULL, NULL, NULL, TRUE},
	{"solver.iter_limit", "null", NULL,
	 "at least one of solver.iter_limit and solver.error_limit is required; with only solver.error_limit set, iter_limit takes its value", NULL,
	 NULL, NULL, FALSE},
	{"solver.error_limit", "null", NULL, "absent: no error limit (see solver.iter_limit)", NULL, NULL, NULL, FALSE},
	{"solver.i_sum", "-1", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"storage.dir", "\".\"", NULL, "the value of output.dir", NULL, NULL, NULL, FALSE},
	{"storage.background.store", "\"memory\"", NULL, NULL, NULL, "[\"memory\", \"file\"]", NULL, FALSE},
	{"storage.background.file", "\"background.dat\"", NULL, NULL, "storage.background.store = \"file\"", NULL, NULL, FALSE},
	{"storage.background.reuse", NULL, NULL, NULL, "storage.background.store = \"file\"", NULL, NULL, FALSE},
	{"storage.background.double_precision", NULL, NULL,
	 "true with chemistry.solve_ne = \"iteration\" and a solver other than \"ng\"", NULL, NULL, NULL, FALSE},
	{"storage.prd_weights.store", "\"memory\"", NULL, NULL, NULL, "[\"memory\", \"file\"]", NULL, FALSE},
	{"storage.imu.store", "\"memory\"", NULL, NULL, NULL, "[\"memory\", \"file\"]", NULL, FALSE},
	{"restart.state_file", "null", NULL, "absent: no restart", NULL, NULL, NULL, FALSE},
	{"restart.j", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"restart.jgas", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"restart.imu_file", "null", NULL, "absent: no restart of the intensities", NULL, NULL, NULL, FALSE},
	{"checkpoint.file", "\"checkpoint.h5\"", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"checkpoint.every_iterations", "0", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"checkpoint.level", "\"exact\"", NULL, NULL, NULL, "[\"exact\", \"compact\"]", NULL, FALSE},
	{"checkpoint.level_on_stop", "\"exact\"", NULL, "the value of checkpoint.level", NULL, "[\"exact\", \"compact\"]", NULL, FALSE},
	{"output.dir", "\".\"", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.result_file", "\"result.h5\"", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.state_file", "\"state.h5\"", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.diagnostics_file", "\"diagnostics.h5\"", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.rays_file", "\"rays.h5\"", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.columns_file", "\"columns.h5\"", NULL, NULL, COLUMNS, NULL, NULL, FALSE},
	{"output.j", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.jgas", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.opacity", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.radrate", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.collrate", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.damping", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.metals", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.background", "false", NULL, NULL, NULL, NULL, NULL, FALSE},
	{"output.stats", "false", NULL, NULL, NULL, NULL, NULL, FALSE}};

static const int Ninfo = (int) (sizeof(info) / sizeof(info[0]));

static const KeyInfo *infoOf(const char *key)
{
	int n;

	for (n = 0; n < Ninfo; n++)
		if (!strcmp(info[n].key, key)) return &info[n];
	return NULL;
}

/* ------- begin -------------------------- jsonString -------------- */

/* The JSON text of a string (quoted, escaped) in out, size bytes */

static void jsonString(char *out, size_t size, const char *s)
{
	size_t n = 0;

	out[n++] = '"';
	for (; *s && n + 8 < size; s++) {
		unsigned char c = (unsigned char) *s;

		switch (c) {
		case '"': n += (size_t) snprintf(out + n, size - n, "\\\""); break;
		case '\\': n += (size_t) snprintf(out + n, size - n, "\\\\"); break;
		case '\n': n += (size_t) snprintf(out + n, size - n, "\\n"); break;
		case '\t': n += (size_t) snprintf(out + n, size - n, "\\t"); break;
		case '\r': n += (size_t) snprintf(out + n, size - n, "\\r"); break;
		default:
			if (c < 0x20)
				n += (size_t) snprintf(out + n, size - n, "\\u%04x", c);
			else
				out[n++] = (char) c;
		}
	}
	out[n++] = '"';
	out[n]   = '\0';
}
/* ------- end ---------------------------- jsonString -------------- */

/* ------- begin -------------------------- typedDefault ------------ */

/* The default of a simple key: the value of its target in st (optionsInit of its topology) as the TOML
   value, as JSON text; null for the optional file that is "not there" (F-24, Q-162: from the field, not
   from the keyword table) */

static void typedDefault(const RHState *st, const KeyDef *kd, char *out, size_t size)
{
	const void *t = tomlKeyTargetConst(st->options, kd);

	switch (kd->type) {
	case K_BOOL: {
		bool_t v;

		memcpy(&v, t, sizeof(v));
		tomlFmtBool(out, size, v);
		break;
	}
	case K_INT: {
		int v;

		memcpy(&v, t, sizeof(v));
		tomlFmtInt(out, size, v);
		break;
	}
	case K_FLOAT: {
		double v;

		memcpy(&v, t, sizeof(v));
		tomlFmtFloat(out, size, v);
		break;
	}
	case K_STRING: {
		const char *v = (const char *) t;

		if (((kd->flags & KF_ABSENT_NONE) && !strcmp(v, "none")) || ((kd->flags & KF_ABSENT_EMPTY) && v[0] == '\0'))
			snprintf(out, size, "null");
		else
			jsonString(out, size, v);
		break;
	}
	case K_ENUM: {
		int            code;
		const EnumVal *e;

		memcpy(&code, t, sizeof(code));
		e = tomlEnumByCode(kd, code);
		jsonString(out, size, e ? e->toml : "unknown");
		break;
	}
	default: snprintf(out, size, "null"); break;
	}
}
/* ------- end ---------------------------- typedDefault ------------ */

/* ------- begin -------------------------- typeName ---------------- */

static const char *typeName(const KeyDef *kd, const KeyInfo *ki)
{
	if (kd->type == K_STRING && ki != NULL && ki->values != NULL) return "enum";
	switch (kd->type) {
	case K_BOOL: return "bool";
	case K_INT: return "int";
	case K_FLOAT: return "float";
	case K_STRING: return "string";
	case K_ENUM: return "enum";
	case K_STRLIST: return "string_list";
	default: return "int_list";
	}
}
/* ------- end ---------------------------- typeName ---------------- */

/* ------- begin -------------------------- perGeometry ------------- */

/* One value or the object of the geometries the key exists in: text[g] for g = 0, 1, 2 (1-D, 2-D, 3-D) */

static void perGeometry(FILE *out, unsigned geom, char (*text)[512])
{
	static const char *const name[3] = {"1d", "2d", "3d"};
	int                      g, first = -1;
	bool_t                   same = TRUE;

	for (g = 0; g < 3; g++) {
		if (geom && !(geom & (1u << g))) continue;
		if (first < 0)
			first = g;
		else if (strcmp(text[first], text[g]) != 0)
			same = FALSE;
	}
	if (same) {
		fprintf(out, "%s", text[first]);
		return;
	}
	fprintf(out, "{");
	for (g = 0; g < 3; g++) {
		if (geom && !(geom & (1u << g))) continue;
		fprintf(out, "%s\"%s\": %s", (g == first) ? "" : ", ", name[g], text[g]);
	}
	fprintf(out, "}");
}
/* ------- end ---------------------------- perGeometry ------------- */

/* ------- begin -------------------------- tomlListKeys ------------ */

rh_status tomlListKeys(FILE *out)
{
	static const enum Topology topology[3] = {ONE_D_PLANE, TWO_D_PLANE, THREE_D_PLANE};
	static const char *const   gname[3]    = {"1d", "2d", "3d"};
	static const char *const   mname[4]    = {"anderson", "ng", "fixed_point", "newton_krylov"};
	RHState                   *st[3]       = {NULL, NULL, NULL};
	rh_status                  status      = RH_OK;
	int                        k, g, m;

	for (g = 0; g < 3; g++) {
		if ((status = rhStateCreate(topology[g], NULL, NULL, &st[g])) != RH_OK) break;
		optionsInit(st[g]);
	}
	fprintf(out, "{\n  \"format\": 1,\n  \"keys\": [\n");
	for (k = 0; status == RH_OK && k < tomlNkeys; k++) {
		const KeyDef   *kd = &tomlKeys[k];
		const KeyInfo  *ki = infoOf(kd->key);
		char            dflt[3][512], text[512];
		char            table[MAX_LINE_SIZE];
		const TableDef *td;
		int             methods;

		if (ki == NULL && kd->size == 0) {
			fprintf(stderr, "rh: --list-keys: no default for %s (src/io/listkeys.c)\n", kd->key);
			status = RH_E_INTERNAL;
			break;
		}
		for (g = 0; g < 3; g++) {
			if (ki != NULL && ki->dflt != NULL)
				snprintf(dflt[g], sizeof(dflt[g]), "%s", (g > 0 && ki->dflt23 != NULL) ? ki->dflt23 : ki->dflt);
			else
				typedDefault(st[g], kd, dflt[g], sizeof(dflt[g]));
		}
		fprintf(out, "%s    {\n      \"key\": ", (k > 0) ? ",\n" : "");
		jsonString(text, sizeof(text), kd->key);
		fprintf(out, "%s,\n      \"type\": \"%s\"", text, typeName(kd, ki));
		if (kd->type == K_ENUM || (kd->type == K_STRING && ki != NULL && ki->values != NULL)) {
			fprintf(out, ",\n      \"values\": ");
			if (kd->type == K_ENUM) {
				const EnumVal *e;

				fprintf(out, "[");
				for (e = kd->enums; e->toml != NULL; e++) {
					jsonString(text, sizeof(text), e->toml);
					fprintf(out, "%s%s", (e == kd->enums) ? "" : ", ", text);
				}
				fprintf(out, "]");
			} else {
				char vals[3][512];

				for (g = 0; g < 3; g++) snprintf(vals[g], sizeof(vals[g]), "%s", (g > 0 && ki->values23 != NULL) ? ki->values23 : ki->values);
				perGeometry(out, kd->geom, vals);
			}
		}
		fprintf(out, ",\n      \"default\": ");
		perGeometry(out, kd->geom, dflt);
		if (ki != NULL && ki->dnote != NULL) {
			jsonString(text, sizeof(text), ki->dnote);
			fprintf(out, ",\n      \"default_note\": %s", text);
		}
		fprintf(out, ",\n      \"required\": %s", (ki != NULL && ki->required) ? "true" : "false");
		fprintf(out, ",\n      \"geometries\": [");
		for (g = 0, m = 0; g < 3; g++) {
			if (kd->geom && !(kd->geom & (1u << g))) continue;
			fprintf(out, "%s\"%s\"", (m++) ? ", " : "", gname[g]);
		}
		fprintf(out, "],\n      \"methods\": ");
		tomlTableOfKey(kd->key, table, sizeof(table));
		td      = tomlTable(table);
		methods = (td != NULL) ? td->methods : 0;
		if (methods == 0) {
			fprintf(out, "\"all\"");
		} else {
			fprintf(out, "[");
			for (m = 0, g = 0; m < 4; m++) {
				if (!(methods & (1 << m))) continue;
				fprintf(out, "%s\"%s\"", (g++) ? ", " : "", mname[m]);
			}
			fprintf(out, "]");
		}
		fprintf(out, ",\n      \"legacy\": ");
		if (kd->legacy != NULL) {
			jsonString(text, sizeof(text), kd->legacy);
			fprintf(out, "%s", text);
		} else
			fprintf(out, "null");
		if (ki != NULL && ki->applies != NULL) {
			jsonString(text, sizeof(text), ki->applies);
			fprintf(out, ",\n      \"applies_when\": %s", text);
		}
		fprintf(out, "\n    }");
	}
	fprintf(out, "\n  ]\n}\n");
	for (g = 0; g < 3; g++)
		if (st[g] != NULL) rhStateDestroy(st[g]);
	return status;
}
/* ------- end ---------------------------- tomlListKeys ------------ */
