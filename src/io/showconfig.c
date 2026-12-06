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

enum marker { M_SET,
			  M_DEFAULT,
			  M_DERIVED };

typedef struct {
	bool_t      present; /* a value to print (not absent, applies) */
	bool_t      isList;  /* the Kurucz line lists: printed from the options, no text */
	char        text[MAX_LINE_SIZE];
	enum marker marker;
} Shown;

/* ------- begin -------------------------- formatters -------------- */

static void fmtBool(char *out, size_t size, bool_t v)
{
	snprintf(out, size, "%s", v ? "true" : "false");
}

static void fmtInt(char *out, size_t size, int v)
{
	snprintf(out, size, "%d", v);
}

/* The shortest representation of v that reads back as v, with a "." or
   an exponent so that it is a TOML float */
static void fmtFloat(char *out, size_t size, double v)
{
	int p;

	for (p = 15; p <= 17; p++) {
		snprintf(out, size, "%.*g", p, v);
		if (strtod(out, NULL) == v) break;
	}
	if (!strpbrk(out, ".eEnN")) strncat(out, ".0", size - strlen(out) - 1);
}

static void fmtString(char *out, size_t size, const char *s)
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
			if (c < 0x20 || c == 0x7f)
				n += (size_t) snprintf(out + n, size - n, "\\u%04x", c);
			else
				out[n++] = (char) c;
		}
	}
	out[n++] = '"';
	out[n]   = '\0';
}
/* ------- end ---------------------------- formatters -------------- */

/* ------- begin -------------------------- describe ---------------- */

static const char *angleName(const AngleSet *a)
{
	switch (a->set) {
	case SET_VERTICAL: return "vertical";
	case SET_A2: return "a2";
	case SET_A4: return "a4";
	case SET_A6: return "a6";
	case SET_A8: return "a8";
	case SET_B4: return "b4";
	case SET_B6: return "b6";
	case SET_B8: return "b8";
	case SET_GAUSS_LOBATTO: return "gauss_lobatto";
	case SET_EDDINGTON: return "eddington";
	case SET_GL: return "gl";
	default: return "gauss_legendre";
	}
}

static enum marker markerOf(const RHState *rh, const char *legacy)
{
	int n;

	for (n = 0; n < rh->options.Nkeyword; n++)
		if (!strcmp(rh->options.keyword[n].keyword, legacy))
			return (!rh->options.keyword[n].set)  ? M_DEFAULT
				   : (rh->options.synthesised[n]) ? M_DERIVED
												  : M_SET;
	return M_DEFAULT;
}

/* The effective value of a key that maps one legacy keyword: from the
   field the keyword points to, and the same for its default string, to
   tell a default from a derived value -- ------------------------- */

static void describeSimple(const RHState *rh, const RHState *dflt, const KeyDef *kd, Shown *s)
{
	const Keyword *kw  = optionsFind(rh, kd->legacy);
	const Keyword *kd0 = optionsFind(dflt, kd->legacy);
	bool_t         same;

	s->present = TRUE;
	s->marker  = markerOf(rh, kd->legacy);

	switch (kd->type) {
	case K_BOOL: {
		bool_t v = *(const bool_t *) kw->pointer, v0 = (strstr(kd0->value, "TRUE") != NULL);

		fmtBool(s->text, sizeof(s->text), v);
		same = (v == v0) || (!strcmp(kd->legacy, "VACUUM_TO_AIR") && !v && !strcmp(kd0->value, "0"));
		break;
	}
	case K_INT: {
		int v = *(const int *) kw->pointer, v0 = atoi(kd0->value);

		if (!strcmp(kd->legacy, "N_THREADS") && v0 < 1) v0 = 1;
		fmtInt(s->text, sizeof(s->text), v);
		same = (v == v0);
		break;
	}
	case K_FLOAT: {
		double v  = (kd->flags & KF_KMS) ? atof(kw->value) : *(const double *) kw->pointer,
			   v0 = atof(kd0->value);

		fmtFloat(s->text, sizeof(s->text), v);
		same = (v == v0);
		break;
	}
	case K_STRING: {
		const char *v = (const char *) kw->pointer;

		if ((kd->flags & KF_ABSENT_NONE) && !strcmp(v, "none")) {
			s->present = FALSE;
			return;
		}
		fmtString(s->text, sizeof(s->text), v);
		same = !strcmp(v, kd0->value);
		break;
	}
	default: { /* K_ENUM */
		int            code = *(const int *) kw->pointer;
		const EnumVal *e    = tomlEnumByCode(kd, code);

		fmtString(s->text, sizeof(s->text), e ? e->toml : "unknown");
		same = (code == tomlEnumLegacyCode(kd, kd0->value));
		break;
	}
	}
	if (s->marker == M_DEFAULT && !same) s->marker = M_DERIVED;
	if (s->marker == M_DERIVED && same && kw->set) s->marker = M_SET;
}

/* The keys that have no keyword of their own, or a different shape */

static void describeSpecial(const RHState *rh, const KeyDef *kd, Shown *s)
{
	const InputData *in   = &rh->model.input;
	const AngleSet  *as   = &rh->model.rays.angleSet;
	bool_t           oneD = (rh->model.topology == ONE_D_PLANE);

	s->present = TRUE;
	s->marker  = M_DEFAULT;

	if (!strcmp(kd->key, "run.geometry")) {
		fmtString(s->text, sizeof(s->text),
				  (rh->model.topology == TWO_D_PLANE)     ? "plane_2d"
				  : (rh->model.topology == THREE_D_PLANE) ? "plane_3d"
														  : "plane_1d");
		s->marker = M_DERIVED; /* the program's geometry */
	} else if (!strcmp(kd->key, "angles.set")) {
		fmtString(s->text, sizeof(s->text), angleName(as));
		s->marker = markerOf(rh, "ANGLE_SET");
	} else if (!strcmp(kd->key, "angles.n_rays")) {
		if (!oneD || as->set == SET_VERTICAL || as->set == SET_EDDINGTON) s->present = FALSE;
		fmtInt(s->text, sizeof(s->text), rh->model.rays.Nrays);
		s->marker = markerOf(rh, "NRAYS");
	} else if (!strcmp(kd->key, "angles.n_inclination")) {
		if (as->set != SET_GL) s->present = FALSE;
		fmtInt(s->text, sizeof(s->text), as->Ninclination);
		s->marker = markerOf(rh, "ANGLE_SET");
	} else if (!strcmp(kd->key, "angles.n_azimuth")) {
		if (as->set != SET_GL) s->present = FALSE;
		fmtInt(s->text, sizeof(s->text), as->Nazimuth);
		s->marker = markerOf(rh, "ANGLE_SET");
	} else if (!strcmp(kd->key, "polarization.field_format")) {
		fmtString(s->text, sizeof(s->text), in->xdr_endian ? "xdr" : "native");
		s->marker = markerOf(rh, "XDR_ENDIAN");
		if (s->marker == M_DEFAULT && !in->xdr_endian) s->marker = M_DERIVED;
	} else if (!strcmp(kd->key, "restart.j_file")) {
		if (in->startJ != OLD_J) s->present = FALSE;
		fmtString(s->text, sizeof(s->text), in->JFile);
		s->marker = markerOf(rh, "STARTING_J");
	} else if (!strcmp(kd->key, "output.radrate")) {
		fmtBool(s->text, sizeof(s->text), strcmp(in->radrateFile, "none") != 0);
		s->marker = markerOf(rh, "RADRATE_OUTPUT");
	} else if (!strcmp(kd->key, "output.collrate")) {
		fmtBool(s->text, sizeof(s->text), strcmp(in->collrateFile, "none") != 0);
		s->marker = markerOf(rh, "COLLRATE_OUTPUT");
	} else if (!strcmp(kd->key, "output.damping")) {
		fmtBool(s->text, sizeof(s->text), strcmp(in->dampingFile, "none") != 0);
		s->marker = markerOf(rh, "DAMPING_OUTPUT");
	} else if (!strcmp(kd->key, "background.kurucz.line_lists")) {
		/* --- Any length: printed straight from the list by printList -- */

		s->isList = TRUE;
		s->marker = (rh->options.kurucz.count > 0 || markerOf(rh, "KURUCZ_DATA") == M_SET) ? M_SET : M_DEFAULT;
	} else {
		s->present = FALSE;
	}
}
/* ------- end ---------------------------- describe ---------------- */

/* ------- begin -------------------------- applies ----------------- */

static int methodMask(const RHState *rh)
{
	switch (rh->model.input.solver) {
	case SOLVER_NG: return MET_NG;
	case SOLVER_FIXED_POINT: return MET_FIXED;
	case SOLVER_NEWTON_KRYLOV: return MET_NEWTON;
	default: return MET_ANDERSON;
	}
}

static unsigned geomMask(const RHState *rh)
{
	switch (rh->model.topology) {
	case TWO_D_PLANE: return G2;
	case THREE_D_PLANE: return G3;
	default: return G1;
	}
}

static void tableOfKey(const char *key, char *table, size_t size)
{
	const char *dot = strrchr(key, '.');
	size_t      n   = dot ? (size_t) (dot - key) : 0;

	if (n >= size) n = size - 1;
	memcpy(table, key, n);
	table[n] = '\0';
}
/* ------- end ---------------------------- applies ----------------- */

/* ------- begin -------------------------- printSpecies ------------ */

static void printSpecies(FILE *out, const char *name, const SpeciesList *list)
{
	int    n, onLine = 0;
	size_t width = 0;

	if (list->count < 1) {
		fprintf(out, "%s = []\n", name);
		return;
	}
	fprintf(out, "%s = [\n", name);
	for (n = 0; n < list->count; n++) {
		const SpeciesEntry *e = &list->entry[n];
		char                q[MAX_LINE_SIZE], text[3 * MAX_LINE_SIZE];
		bool_t              plain = (!e->active && e->initial == LTE_POPULATIONS && e->populations_file == NULL);

		fmtString(q, sizeof(q), e->file);
		snprintf(text, sizeof(text), "{ file = %s", q);
		if (e->active) strcat(text, ", active = true");
		if (e->initial != LTE_POPULATIONS)
			strcat(text, (e->initial == ZERO_RADIATION)    ? ", initial = \"zero_radiation\""
						 : (e->initial == OLD_POPULATIONS) ? ", initial = \"old_populations\""
														   : ", initial = \"unknown\"");
		if (e->populations_file) {
			fmtString(q, sizeof(q), e->populations_file);
			strcat(text, ", populations_file = ");
			strcat(text, q);
		}
		strcat(text, " }");

		/* --- Entries with only a file are packed several to a line --- */

		if (onLine > 0 && (!plain || width + strlen(text) + 2 > 100)) {
			fprintf(out, "\n");
			onLine = 0;
		}
		if (onLine == 0) {
			fprintf(out, "  ");
			width = 2;
		} else {
			fprintf(out, " ");
			width++;
		}
		fprintf(out, "%s,", text);
		width += strlen(text) + 1;
		onLine++;
		if (!plain) {
			fprintf(out, "\n");
			onLine = 0;
		}
	}
	if (onLine > 0) fprintf(out, "\n");
	fprintf(out, "]\n");
}
/* ------- end ---------------------------- printSpecies ------------ */

/* ------- begin -------------------------- printList --------------- */

/* name = [ "a", "b" ] one name to a line, each line commented for a
   default; the names are written to the stream, of any number and length */

static void printList(FILE *out, const char *name, const KuruczList *kl, enum marker marker)
{
	const char *c = (marker == M_SET) ? "" : "# ";
	const char *m = (marker == M_DEFAULT) ? "  # default" : (marker == M_DERIVED) ? "  # derived"
																				  : "";
	int         i;

	if (kl->count < 1) {
		fprintf(out, "%s%s = []%s\n", c, name, m);
		return;
	}
	fprintf(out, "%s%s = [%s\n", c, name, m);
	for (i = 0; i < kl->count; i++) {
		const char *p;

		fprintf(out, "%s  \"", c);
		for (p = kl->file[i]; *p; p++) {
			unsigned char ch = (unsigned char) *p;

			if (ch == '"' || ch == '\\')
				fprintf(out, "\\%c", ch);
			else if (ch < 0x20 || ch == 0x7f)
				fprintf(out, "\\u%04x", ch);
			else
				fputc(ch, out);
		}
		fprintf(out, "\",\n");
	}
	fprintf(out, "%s]\n", c);
}
/* ------- end ---------------------------- printList --------------- */

/* ------- begin -------------------------- printConfig.c ----------- */

rh_status printConfig(RHState *rh, FILE *out)
{
	RHState *dflt                   = (RHState *) callocOrAbort(1, sizeof(RHState));
	char     current[MAX_LINE_SIZE] = "";
	int      k, method = methodMask(rh);
	unsigned geom = geomMask(rh);

	/* --- The defaults of this geometry, to tell them from derived
		   values -- ------------------------------------------------- */

	dflt->model.topology = rh->model.topology;
	optionsInit(dflt);

	for (k = 0; k < tomlNkeys; k++) {
		const KeyDef   *kd = &tomlKeys[k];
		char            table[MAX_LINE_SIZE];
		const TableDef *td;
		Shown           s;

		if (kd->geom && !(kd->geom & geom)) continue;
		tableOfKey(kd->key, table, sizeof(table));
		if ((td = tomlTable(table)) != NULL && td->methods && !(td->methods & method)) continue;

		memset(&s, 0, sizeof(s));
		if (kd->legacy != NULL)
			describeSimple(rh, dflt, kd, &s);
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
				printList(out, name, &rh->options.kurucz, s.marker);
				continue;
			}
			switch (s.marker) {
			case M_SET: fprintf(out, "%s = %s\n", name, s.text); break;
			case M_DEFAULT: fprintf(out, "# %s = %s  # default\n", name, s.text); break;
			default: fprintf(out, "# %s = %s  # derived\n", name, s.text); break;
			}
		}
	}
	fprintf(out, "\n[species]\n");
	printSpecies(out, "atoms", &rh->options.atoms);
	printSpecies(out, "molecules", &rh->options.molecules);

	optionsFree(dflt);
	free(dflt);
	fflush(out);
	return RH_OK;
}
/* ------- end ---------------------------- printConfig.c ----------- */
