/* ------- file: -------------------------- tomlwrite.c --------------

	   Writing TOML (Q-72 b2, c; library rh_io): what --show-config
	   (showconfig.c) and --convert (convert.c) share. The formatters
	   of values (numbers in the shortest form that reads back,
	   strings escaped), the effective value of a key that maps one
	   legacy keyword (from the field the keyword points to, after
	   optionsFinish) with its marker, the masks of the geometry and
	   the solver method, and the two arrays of [species] and the
	   Kurucz line lists as they are laid out in a document.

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

/* ------- begin -------------------------- formatters -------------- */

void tomlFmtBool(char *out, size_t size, bool_t v)
{
	snprintf(out, size, "%s", v ? "true" : "false");
}

void tomlFmtInt(char *out, size_t size, int v)
{
	snprintf(out, size, "%d", v);
}

/* The shortest representation of v that reads back as v, with a "." or
   an exponent so that it is a TOML float */
void tomlFmtFloat(char *out, size_t size, double v)
{
	int p;

	for (p = 15; p <= 17; p++) {
		snprintf(out, size, "%.*g", p, v);
		if (strtod(out, NULL) == v) break;
	}
	if (!strpbrk(out, ".eEnN")) strncat(out, ".0", size - strlen(out) - 1);
}

void tomlFmtString(char *out, size_t size, const char *s)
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

const char *tomlAngleName(const AngleSet *a)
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

enum marker tomlMarkerOf(const RHState *rh, const char *legacy)
{
	int n;

	for (n = 0; n < rh->options->Nkeyword; n++)
		if (!strcmp(rh->options->keyword[n].keyword, legacy))
			return (!rh->options->keyword[n].set)  ? M_DEFAULT
				   : (rh->options->synthesised[n]) ? M_DERIVED
												   : M_SET;
	return M_DEFAULT;
}

/* The effective value of a key that maps one legacy keyword: from the
   field the keyword points to, and the same for its default string, to
   tell a default from a derived value -- ------------------------- */

void tomlDescribeSimple(const RHState *rh, const RHState *dflt, const KeyDef *kd, Shown *s)
{
	const Keyword *kw  = optionsFind(rh, kd->legacy);
	const Keyword *kd0 = optionsFind(dflt, kd->legacy);
	bool_t         same;

	s->present = TRUE;
	s->marker  = tomlMarkerOf(rh, kd->legacy);

	switch (kd->type) {
	case K_BOOL: {
		bool_t v = *(const bool_t *) keywordTargetConst(rh->options, kw), v0 = (strstr(kd0->value, "TRUE") != NULL);

		tomlFmtBool(s->text, sizeof(s->text), v);
		same = (v == v0) || (!strcmp(kd->legacy, "VACUUM_TO_AIR") && !v && !strcmp(kd0->value, "0"));
		break;
	}
	case K_INT: {
		int v = *(const int *) keywordTargetConst(rh->options, kw), v0 = atoi(kd0->value);

		if (!strcmp(kd->legacy, "N_THREADS") && v0 < 1) v0 = 1;
		tomlFmtInt(s->text, sizeof(s->text), v);
		same = (v == v0);
		break;
	}
	case K_FLOAT: {
		double v  = (kd->flags & KF_KMS) ? atof(kw->value) : *(const double *) keywordTargetConst(rh->options, kw),
			   v0 = atof(kd0->value);

		tomlFmtFloat(s->text, sizeof(s->text), v);
		same = (v == v0);
		break;
	}
	case K_STRING: {
		const char *v = (const char *) keywordTargetConst(rh->options, kw);

		if (((kd->flags & KF_ABSENT_NONE) && !strcmp(v, "none")) || ((kd->flags & KF_ABSENT_EMPTY) && v[0] == '\0')) {
			s->present = FALSE;
			return;
		}
		tomlFmtString(s->text, sizeof(s->text), v);
		same = !strcmp(v, kd0->value);
		break;
	}
	default: { /* K_ENUM */
		int            code = *(const int *) keywordTargetConst(rh->options, kw);
		const EnumVal *e    = tomlEnumByCode(kd, code);

		tomlFmtString(s->text, sizeof(s->text), e ? e->toml : "unknown");
		same = (code == tomlEnumLegacyCode(kd, kd0->value));
		break;
	}
	}
	if (s->marker == M_DEFAULT && !same) s->marker = M_DERIVED;
	if (s->marker == M_DERIVED && same && kw->set) s->marker = M_SET;
}

/* ------- end ---------------------------- describe ---------------- */

/* ------- begin -------------------------- applies ----------------- */

int tomlMethodMask(const RHState *rh)
{
	switch (rh->options->input.solver) {
	case SOLVER_NG: return MET_NG;
	case SOLVER_FIXED_POINT: return MET_FIXED;
	case SOLVER_NEWTON_KRYLOV: return MET_NEWTON;
	default: return MET_ANDERSON;
	}
}

unsigned tomlGeomMask(const RHState *rh)
{
	switch (rh->model->topology) {
	case TWO_D_PLANE: return G2;
	case THREE_D_PLANE: return G3;
	default: return G1;
	}
}

void tomlTableOfKey(const char *key, char *table, size_t size)
{
	const char *dot = strrchr(key, '.');
	size_t      n   = dot ? (size_t) (dot - key) : 0;

	if (n >= size) n = size - 1;
	memcpy(table, key, n);
	table[n] = '\0';
}
/* ------- end ---------------------------- applies ----------------- */

/* ------- begin -------------------------- tomlPrintRays ----------- */

/* [[output.rays]] (Q-80 b): one table per ray, the direction as the
   geometry has it, then what the entry says -- --------------------- */

void tomlPrintRays(FILE *out, const RayList *list, enum Topology topology)
{
	int  n, i;
	char text[MAX_LINE_SIZE];

	for (n = 0; n < list->count; n++) {
		const RayOptions *r = &list->entry[n];

		fprintf(out, "\n[[output.rays]]\n");
		if (topology != ONE_D_PLANE) {
			tomlFmtFloat(text, sizeof(text), r->mux);
			fprintf(out, "mux = %s\n", text);
		}
		if (topology == THREE_D_PLANE) {
			tomlFmtFloat(text, sizeof(text), r->muy);
			fprintf(out, "muy = %s\n", text);
		}
		if (topology != THREE_D_PLANE) {
			tomlFmtFloat(text, sizeof(text), r->muz);
			fprintf(out, "muz = %s\n", text);
		}
		if (r->wavelengthsInFile) {
			fprintf(out, "wavelengths = [");
			for (i = 0; i < r->Nspect; i++) fprintf(out, "%s%d", (i) ? ", " : "", r->wave_index[i]);
			fprintf(out, "]\n");
		}
		if (r->asciiInFile) fprintf(out, "ascii_table = %s\n", (r->ascii_table) ? "true" : "false");
		if (r->name[0] != '\0') {
			tomlFmtString(text, sizeof(text), r->name);
			fprintf(out, "name = %s\n", text);
		}
	}
}
/* ------- end ---------------------------- tomlPrintRays ----------- */

/* ------- begin -------------------------- tomlPrintSpecies ------------ */

void tomlPrintSpecies(FILE *out, const char *name, const SpeciesList *list,
					  const char *const *comment)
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

		tomlFmtString(q, sizeof(q), e->file);
		snprintf(text, sizeof(text), "{ file = %s", q);
		if (e->active) strcat(text, ", active = true");
		if (e->initial != LTE_POPULATIONS)
			strcat(text, (e->initial == ZERO_RADIATION)    ? ", initial = \"zero_radiation\""
						 : (e->initial == OLD_POPULATIONS) ? ", initial = \"old_populations\""
														   : ", initial = \"unknown\"");
		if (e->populations_file) {
			tomlFmtString(q, sizeof(q), e->populations_file);
			strcat(text, ", populations_file = ");
			strcat(text, q);
		}
		if (e->radrate_file) {
			tomlFmtString(q, sizeof(q), e->radrate_file);
			strcat(text, ", radrate_file = ");
			strcat(text, q);
		}
		strcat(text, " }");

		/* --- An entry with a comment is on a line of its own, the
			   comment above it -- ----------------------------------- */

		if (comment != NULL && comment[n] != NULL) {
			plain = FALSE;
			if (onLine > 0) fprintf(out, "\n");
			onLine = 0;
			fprintf(out, "  # %s\n", comment[n]);
		}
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
/* ------- end ---------------------------- tomlPrintSpecies ------------ */

/* ------- begin -------------------------- tomlPrintList --------------- */

/* name = [ "a", "b" ] one name to a line, each line commented for a
   default; the names are written to the stream, of any number and length */

void tomlPrintList(FILE *out, const char *name, const KuruczList *kl, enum marker marker)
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
/* ------- end ---------------------------- tomlPrintList --------------- */
