/* ------- file: -------------------------- optionsdump.c ----------

	   --dump-options (F-24, Q-161, library rh_io_read): every value of
	   the options object (Options) after the input is read, one
	   "name = value" line each, in a fixed order, doubles as %.17g. It
	   is for tests, not for people: two readers (the keyword path and
	   the TOML path, or two builds of the code) have made the same
	   options when their dumps are equal, byte for byte
	   (tests/compare_options.py, tests/unit/test_roundtrip.c).

	   The fields are listed in tables (name, kind, offset, size) of
	   the structures, not in one function of print statements, and
	   each table has a size check: a field added to InputData and the
	   other structures changes sizeof, which the _Static_asserts below
	   catch, so that the table cannot be forgotten (and
	   optionsDumpUncovered, used by tests/unit/test_options_dump.c,
	   counts the bytes that no table entry covers: padding only).
	   Fields that are left out on purpose are listed with the kind
	   D_SKIP and the reason.

	   Not dumped: the reference count, the pointers of the lists
	   (their contents are), raysH5Open (set by a run), the value
	   strings of the keyword table (the derived defaults rewrite them;
	   two paths write one number differently, "0.7" and "0.69999...")

	   --------------------------                      ----------RH-- */

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <stddef.h>

#include "rh.h"
#include "inputs.h"
#include "xdr.h" /* (the includes check takes the field name xdr_endian for a call of the XDR library) */

/* ------- begin -------------------------- optionsdump.c ------------ */

typedef enum { D_INT,    /* int, bool_t, an enumeration (4 bytes), or an array of them */
			   D_DOUBLE, /* double, or an array */
			   D_STR,    /* char[MAX_VALUE_LENGTH], or an array of them */
			   D_SKIP    /* not dumped here: counted as covered */
} DumpKind;

typedef struct {
	const char *name;
	DumpKind    kind;
	size_t      offset, bytes;
} DumpField;

#define MEMBER_SIZE(S, f) sizeof(((S *) 0)->f)
#define FI(S, f)          {#f, D_INT, offsetof(S, f), MEMBER_SIZE(S, f)}
#define FD(S, f)          {#f, D_DOUBLE, offsetof(S, f), MEMBER_SIZE(S, f)}
#define FS(S, f)          {#f, D_STR, offsetof(S, f), MEMBER_SIZE(S, f)}
#define SKIP(S, f)        {#f, D_SKIP, offsetof(S, f), MEMBER_SIZE(S, f)}

/* --- The sizes of the structures that the tables list: a field added to one of them makes
	   its assertion fail; add the field to the table of the structure (FI, FD, FS, or SKIP
	   with the reason) and set the number. LP64 (Linux, macOS); a platform with another
	   layout has its own numbers -- ------------------------------------------------- */

_Static_assert(sizeof(int) == 4 && sizeof(double) == 8 && sizeof(bool_t) == 4,
			   "optionsdump.c: the kinds D_INT and D_DOUBLE assume 4-byte int, bool_t and enum, 8-byte double");
_Static_assert(sizeof(enum solution) == sizeof(int) && sizeof(enum Topology) == sizeof(int),
			   "optionsdump.c: an enumeration is dumped as an int");
_Static_assert(sizeof(InputData) == 6976, "InputData changed: add the new field to inputTable in optionsdump.c");
_Static_assert(sizeof(DataOptions) == 176, "DataOptions changed: add the new field to dataTable in optionsdump.c");
_Static_assert(sizeof(ColumnsOptions) == 128, "ColumnsOptions changed: add the new field to columnsTable in optionsdump.c");
_Static_assert(sizeof(CheckpointOptions) == 192, "CheckpointOptions changed: add the new field to checkpointTable in optionsdump.c");
_Static_assert(sizeof(RayOptions) == 128, "RayOptions changed: add the new field to rayTable in optionsdump.c");
_Static_assert(sizeof(GivenValues) == 8, "GivenValues changed: add the new field to givenTable in optionsdump.c");
_Static_assert(sizeof(SpeciesEntry) == 32, "SpeciesEntry changed: dumpSpecies in optionsdump.c prints its fields");
_Static_assert(sizeof(KuruczList) == 24, "KuruczList changed: dumpKurucz in optionsdump.c prints its fields");
_Static_assert(sizeof(Options) == 29064, "Options changed: add the new field to optionsTable in optionsdump.c");

static const DumpField inputTable[] = {
	FS(InputData, atmos_input), FS(InputData, abund_input), FS(InputData, wavetable_input),
	FS(InputData, atoms_input), FS(InputData, molecules_input), FS(InputData, Stokes_input),
	FS(InputData, KuruczData), FS(InputData, pfData), FS(InputData, fudgeData),
	FS(InputData, atmos_output), FS(InputData, spectrum_output), FS(InputData, geometry_output),
	FS(InputData, opac_output), FS(InputData, JFile), FS(InputData, JRestartFile),
	FS(InputData, ImuRestartFile), FS(InputData, JgasRestartFile), FS(InputData, stateRestartFile),
	FS(InputData, background_File), FS(InputData, background_ray_File), FS(InputData, H_atom),
	FS(InputData, H2_molecule), FS(InputData, radrateFile), FS(InputData, collrateFile),
	FS(InputData, dampingFile), FS(InputData, coolingFile), FS(InputData, Itop),
	FS(InputData, HminusBfData), FS(InputData, GauntFfData), FS(InputData, BarklemData),
	FS(InputData, nonIceFile), FS(InputData, outputDir), FS(InputData, storageDir),
	FS(InputData, JgasFile), FI(InputData, outputMetals), FI(InputData, outputMolecules),
	FI(InputData, outputBRS), FS(InputData, resultFile), FS(InputData, stateFile),
	FS(InputData, diagnosticsFile), FS(InputData, raysFile), FS(InputData, columnsFile),
	FI(InputData, magneto_optical), FI(InputData, XRD), FI(InputData, backgr_pol),
	FI(InputData, limit_memory), FI(InputData, allow_passive_bb), FI(InputData, NonICE),
	FI(InputData, rlkscatter), FI(InputData, xdr_endian), FI(InputData, old_background),
	FI(InputData, accelerate_mols), FI(InputData, background_double), FI(InputData, RLK_explicit),
	FI(InputData, prdh_limit_mem), FI(InputData, background_store), FI(InputData, prd_store),
	FI(InputData, imu_store), FI(InputData, startJ), FI(InputData, StokesMode),
	FI(InputData, S_interpolation), FI(InputData, S_interpolation_longchar),
	FI(InputData, S_interpolation_stokes), FI(InputData, PRD_angle_dep),
	FI(InputData, interpolate_2D), FI(InputData, interpolate_3D), FI(InputData, solve_ne),
	FI(InputData, solver), FI(InputData, solver_default), FI(InputData, Anderson_extrapolate_default),
	FI(InputData, Anderson_variables), FI(InputData, Anderson_coefficients),
	FI(InputData, Anderson_extrapolate), FI(InputData, Anderson_depth), FI(InputData, Anderson_delay),
	FI(InputData, Anderson_safeguard_window), FD(InputData, Anderson_cond_max),
	FD(InputData, Anderson_safeguard), FI(InputData, Newton_variables), FI(InputData, Newton_krylov_max),
	FD(InputData, Newton_noise), FD(InputData, Newton_eta_max), FI(InputData, isum),
	FI(InputData, Ngdelay), FI(InputData, Ngorder), FI(InputData, Ngperiod), FI(InputData, NmaxIter),
	FI(InputData, PRD_NmaxIter), FI(InputData, PRD_Ngdelay), FI(InputData, PRD_Ngorder),
	FI(InputData, PRD_Ngperiod), FI(InputData, NmaxScatter), FI(InputData, CR_Nstep),
	FD(InputData, iterLimit), FD(InputData, PRDiterLimit), FD(InputData, PRD_damping),
	FD(InputData, PRD_rebuild_factor), FD(InputData, PRD_angle_switch), FD(InputData, metallicity),
	FD(InputData, CR_factor), FI(InputData, bg_NmaxIter), FI(InputData, bg_depth),
	FD(InputData, bg_iterLimit), FI(InputData, bg_operator), FI(InputData, bg_NmaxIter_set),
	FD(InputData, bg_linearAlbedo), FD(InputData, bg_linearTau), FD(InputData, errorLimit),
	FI(InputData, iterLimit_set), FI(InputData, Nrays), FI(InputData, angleSet.set),
	FI(InputData, angleSet.Ninclination), FI(InputData, angleSet.Nazimuth), FI(InputData, H_LTE),
	FI(InputData, hydrostatic), FD(InputData, B_char), FD(InputData, vmicro_char),
	FD(InputData, vmacro_tresh), FD(InputData, lambda_ref), FI(InputData, vacuum_to_air),
	FI(InputData, Nthreads)};

static const DumpField dataTable[] = {
	FS(DataOptions, dir), FI(DataOptions, dirInFile), FI(DataOptions, barklemInFile)};

static const DumpField columnsTable[] = {
	FI(ColumnsOptions, snapshot), FI(ColumnsOptions, xStart), FI(ColumnsOptions, xEnd),
	FI(ColumnsOptions, xStep), FI(ColumnsOptions, yStart), FI(ColumnsOptions, yEnd),
	FI(ColumnsOptions, yStep), FD(ColumnsOptions, gravity), FD(ColumnsOptions, vturbMultiplier),
	FI(ColumnsOptions, warmStart), FI(ColumnsOptions, singlePrecision),
	FI(ColumnsOptions, writePopulations), FI(ColumnsOptions, rerun), FI(ColumnsOptions, maxFailures),
	FI(ColumnsOptions, set), FI(ColumnsOptions, columnsFileInFile)};

static const DumpField checkpointTable[] = {
	FI(CheckpointOptions, present), FI(CheckpointOptions, fileInFile), FI(CheckpointOptions, everyInFile),
	FI(CheckpointOptions, levelInFile), FI(CheckpointOptions, levelOnStopInFile),
	FS(CheckpointOptions, file), FI(CheckpointOptions, everyIterations), FI(CheckpointOptions, level),
	FI(CheckpointOptions, levelOnStop)};

static const DumpField rayTable[] = {
	FI(RayOptions, read), FD(RayOptions, mux), FD(RayOptions, muy), FD(RayOptions, muz),
	FI(RayOptions, Nspect), SKIP(RayOptions, wave_index) /* dumped by dumpRay as a list */,
	FI(RayOptions, ascii_table), FI(RayOptions, asciiInFile), FI(RayOptions, wavelengthsInFile),
	FS(RayOptions, name)};

static const DumpField givenTable[] = {FI(GivenValues, Nrays), FI(GivenValues, background_double)};

static const DumpField optionsTable[] = {
	SKIP(Options, refs) /* a count of references, not a value */,
	SKIP(Options, keyword) /* the set flags are dumped by dumpKeywords, the value strings are not (see above) */,
	SKIP(Options, Nkeyword) /* the length of the table */,
	SKIP(Options, input) /* inputTable */,
	SKIP(Options, atoms) /* dumpSpecies */,
	SKIP(Options, molecules) /* dumpSpecies */,
	SKIP(Options, kurucz) /* dumpKurucz */,
	FI(Options, toml),
	SKIP(Options, synthesised) /* dumpKeywords */,
	FI(Options, finished),
	SKIP(Options, data) /* dataTable */,
	FI(Options, runGeometryInFile), FI(Options, runModeInFile), FI(Options, backgroundStoreInFile),
	FI(Options, prdStoreInFile), FI(Options, imuStoreInFile), FI(Options, storageDirInFile),
	FI(Options, outputDirInFile), FI(Options, outputMetalsInFile), FI(Options, outputBRSInFile),
	FI(Options, jgasInFile), FI(Options, jInFile),
	SKIP(Options, raysH5Open) /* set by a run, not an input */,
	FI(Options, h5NameInFile), FI(Options, outputStats), FI(Options, statsInFile),
	FI(Options, printCPU), FS(Options, stopFile),
	SKIP(Options, ray) /* rayTable */,
	SKIP(Options, outputRays) /* rayTable, per entry */,
	SKIP(Options, columns) /* columnsTable */,
	SKIP(Options, checkpoint) /* checkpointTable */,
	SKIP(Options, given) /* givenTable */};

#define N_FIELDS(t) ((int) (sizeof(t) / sizeof((t)[0])))

/* --- One value: a string in quotes with the escapes of C -- ------- */

static void putString(FILE *out, const char *s)
{
	fputc('"', out);
	for (; *s != '\0'; s++) {
		unsigned char c = (unsigned char) *s;

		if (c == '"' || c == '\\')
			fprintf(out, "\\%c", c);
		else if (c == '\n')
			fputs("\\n", out);
		else if (c == '\t')
			fputs("\\t", out);
		else if (c == '\r')
			fputs("\\r", out);
		else if (c < 0x20 || c >= 0x7f)
			fprintf(out, "\\x%02x", c);
		else
			fputc(c, out);
	}
	fputc('"', out);
}

static void putText(FILE *out, const char *s)
{
	if (s == NULL)
		fputs("(null)", out);
	else
		putString(out, s);
}

/* --- The fields of one structure, prefix.name = value; an array gets [i] -- --- */

static void dumpTable(FILE *out, const char *prefix, const void *base, const DumpField *table, int n)
{
	int f;

	for (f = 0; f < n; f++) {
		const char *p = (const char *) base + table[f].offset;
		size_t      i, count;

		switch (table[f].kind) {
		case D_SKIP:
			break;
		case D_INT:
		case D_DOUBLE:
			count = table[f].bytes / ((table[f].kind == D_INT) ? sizeof(int) : sizeof(double));
			for (i = 0; i < count; i++) {
				fprintf(out, "%s%s", prefix, table[f].name);
				if (count > 1) fprintf(out, "[%zu]", i);
				if (table[f].kind == D_INT) {
					int v;

					memcpy(&v, p + i * sizeof(int), sizeof(v));
					fprintf(out, " = %d\n", v);
				} else {
					double v;

					memcpy(&v, p + i * sizeof(double), sizeof(v));
					fprintf(out, " = %.17g\n", v);
				}
			}
			break;
		case D_STR:
			count = table[f].bytes / MAX_VALUE_LENGTH;
			for (i = 0; i < count; i++) {
				fprintf(out, "%s%s", prefix, table[f].name);
				if (count > 1) fprintf(out, "[%zu]", i);
				fputs(" = ", out);
				putString(out, p + i * MAX_VALUE_LENGTH);
				fputc('\n', out);
			}
			break;
		}
	}
}

static void dumpRay(FILE *out, const char *prefix, const RayOptions *ray)
{
	int n;

	dumpTable(out, prefix, ray, rayTable, N_FIELDS(rayTable));
	fprintf(out, "%swave_index = [", prefix);
	for (n = 0; n < ray->Nspect && ray->wave_index != NULL; n++)
		fprintf(out, "%s%d", (n > 0) ? "," : "", ray->wave_index[n]);
	fputs("]\n", out);
}

static void dumpSpecies(FILE *out, const char *name, const SpeciesList *list)
{
	int n;

	fprintf(out, "%s.count = %d\n", name, list->count);
	for (n = 0; n < list->count && list->entry != NULL; n++) {
		const SpeciesEntry *e = &list->entry[n];

		fprintf(out, "%s[%d].file = ", name, n);
		putText(out, e->file);
		fprintf(out, "\n%s[%d].active = %d\n%s[%d].initial = %d\n%s[%d].populations_file = ", name, n, e->active,
				name, n, (int) e->initial, name, n);
		putText(out, e->populations_file);
		fprintf(out, "\n%s[%d].radrate_file = ", name, n);
		putText(out, e->radrate_file);
		fputc('\n', out);
	}
}

static void dumpKurucz(FILE *out, const KuruczList *k)
{
	int n;

	fprintf(out, "kurucz.named = %d\nkurucz.count = %d\n", k->named, k->count);
	for (n = 0; n < k->count; n++) {
		fprintf(out, "kurucz.file[%d] = ", n);
		putText(out, (k->file != NULL) ? k->file[n] : NULL);
		fprintf(out, "\nkurucz.line[%d] = ", n);
		putText(out, (k->line != NULL) ? k->line[n] : NULL);
		fputc('\n', out);
	}
}

/* --- The keyword table's flags: set (given in the file) and synthesised (set by the TOML
	   reader for the legacy code, shown as derived). Names are the keywords -- ----- */

static void dumpKeywords(FILE *out, const Options *o)
{
	int n;

	for (n = 0; n < o->Nkeyword; n++)
		fprintf(out, "keyword.%s.set = %d\nkeyword.%s.synthesised = %d\n", o->keyword[n].keyword, o->keyword[n].set,
				o->keyword[n].keyword, o->synthesised[n]);
}

void optionsDump(const Options *o, FILE *out)
{
	int n;

	dumpTable(out, "input.", &o->input, inputTable, N_FIELDS(inputTable));
	dumpTable(out, "given.", &o->given, givenTable, N_FIELDS(givenTable));
	dumpSpecies(out, "atoms", &o->atoms);
	dumpSpecies(out, "molecules", &o->molecules);
	dumpKurucz(out, &o->kurucz);
	dumpTable(out, "data.", &o->data, dataTable, N_FIELDS(dataTable));
	dumpTable(out, "columns.", &o->columns, columnsTable, N_FIELDS(columnsTable));
	dumpTable(out, "checkpoint.", &o->checkpoint, checkpointTable, N_FIELDS(checkpointTable));
	dumpRay(out, "ray.", &o->ray);
	fprintf(out, "outputRays.count = %d\n", o->outputRays.count);
	for (n = 0; n < o->outputRays.count && o->outputRays.entry != NULL; n++) {
		char prefix[48];

		snprintf(prefix, sizeof(prefix), "outputRays[%d].", n);
		dumpRay(out, prefix, &o->outputRays.entry[n]);
	}
	dumpTable(out, "", o, optionsTable, N_FIELDS(optionsTable));
	dumpKeywords(out, o);
}

/* --- Bytes of a structure that no entry of its table covers (padding, if the table is
	   complete). which: "Options", "InputData", ... -- ------------------------------- */

static size_t uncovered(const DumpField *table, int n, size_t size)
{
	unsigned char mask[sizeof(Options)];
	size_t        i, count = 0;
	int           f;

	memset(mask, 0, size);
	for (f = 0; f < n; f++)
		for (i = 0; i < table[f].bytes; i++) mask[table[f].offset + i]++;
	for (i = 0; i < size; i++)
		if (mask[i] != 1) count++; /* a byte listed twice is as wrong as one not listed */
	return count;
}

long optionsDumpUncovered(const char *which)
{
#define TABLE(name, S, t) \
	if (!strcmp(which, name)) return (long) uncovered(t, N_FIELDS(t), sizeof(S))

	TABLE("Options", Options, optionsTable);
	TABLE("InputData", InputData, inputTable);
	TABLE("DataOptions", DataOptions, dataTable);
	TABLE("ColumnsOptions", ColumnsOptions, columnsTable);
	TABLE("CheckpointOptions", CheckpointOptions, checkpointTable);
	TABLE("RayOptions", RayOptions, rayTable);
	TABLE("GivenValues", GivenValues, givenTable);
#undef TABLE
	return -1;
}
/* ------- end ---------------------------- optionsdump.c ------------ */
