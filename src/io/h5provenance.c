/* ------- file: -------------------------- h5provenance.c -------------

	   /provenance of the HDF5 files (rh_io, Q-99): what the run was
	   made from and by what. Group attributes only:

		 /provenance            config_toml (the configuration as
								--show-config prints it), config_sha256,
								atmosphere_sha256 (the atmosphere as
								read), grid_sha256 (the wavelengths)
		 /provenance/input      one attribute per file the run read,
								<role> = SHA-256 of its bytes (or "unhashed:"
								and the hash of path and size above 256 MiB,
								or "unreadable"), <role>_path
		 /provenance/build      rh_version, compiler, flags, build type,
								the HDF5 of the header and of the library
		 /provenance/platform   C library, CPU model, operating system
		 /provenance/run        threads, the environment variables the
								code reads; exact: whether the run is bit for
								bit the one that was not stopped
		 /provenance/segments   (Q-113) one row per process that worked on
								the solution; every file has it: a run that
								was never stopped has one row

	   No time and no host name: the same run on the same machine writes
	   the same bytes. The hashes are those of the keys of the scratch
	   files (scratchfile.c).

	   --------------------------                      ----------RH-- */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <sys/utsname.h>

#ifdef __GLIBC__
#include <gnu/libc-version.h>
#endif
#ifdef __APPLE__
#include <sys/sysctl.h>
#endif

#include <hdf5.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "error.h"
#include "inputs.h"
#include "modelfiles.h"
#include "state.h"
#include "tables.h"
#include "rh_version.h"
#include "scratchfile.h"
#include "sha256.h"
#include "h5out.h"
#include "h5writers.h"
#include "alloc.h"

static void segmentsAttrs(RHState *rh, H5Out *out);

/* ------- begin -------------------------- Prov ------------------- */

/* --- What the files record is computed once per run (the hashes of the
	   input files, the text of the configuration) and kept as a list of
	   attributes, written to each file in the same order: kept with the
	   solver (rh->solver->analysis.provenance), freed with it -- ----- */

typedef struct {
	char *group, *name, *text; /* text NULL: an integer */
	int   value;
} ProvItem;

typedef struct Prov {
	ProvItem  *item;
	int        N, Nalloc;
	H5Segment *seg; /* the segments of a checkpointed run (Q-113), none otherwise */
	int        Nseg, Nsegalloc;
} Prov;

static ProvItem *provAdd(Prov *P, const char *group, const char *name)
{
	ProvItem *it;

	if (P->N == P->Nalloc) {
		P->Nalloc = P->Nalloc ? 2 * P->Nalloc : 64;
		P->item   = (ProvItem *) reallocOrAbort(P->item, (size_t) P->Nalloc * sizeof(ProvItem));
	}
	it        = &P->item[P->N++];
	it->group = strdup(group);
	it->name  = (name != NULL) ? strdup(name) : NULL; /* NULL: the group only */
	it->text  = NULL;
	it->value = 0;
	return it;
}

static void provGroup(Prov *P, const char *group)
{
	provAdd(P, group, NULL);
}

static void provStr(Prov *P, const char *group, const char *name, const char *text)
{
	provAdd(P, group, name)->text = strdup(text);
}

static void provInt(Prov *P, const char *group, const char *name, int value)
{
	provAdd(P, group, name)->value = value;
}

static void provFree(void *p)
{
	Prov *P = (Prov *) p;
	int   n;

	for (n = 0; n < P->N; n++) {
		free(P->item[n].group);
		free(P->item[n].name);
		free(P->item[n].text);
	}
	free(P->item);
	free(P->seg);
	free(P);
}
/* ------- end ---------------------------- Prov ------------------- */

/* ------- begin -------------------------- hex -------------------- */

static void hex(const uint8_t *d, char text[2 * SCRATCH_HASH + 1])
{
	static const char digit[] = "0123456789abcdef";
	int               k;

	for (k = 0; k < SCRATCH_HASH; k++) {
		text[2 * k]     = digit[d[k] >> 4];
		text[2 * k + 1] = digit[d[k] & 15];
	}
	text[2 * SCRATCH_HASH] = '\0';
}
/* ------- end ---------------------------- hex -------------------- */

/* ------- begin -------------------------- inputs ----------------- */

static void inputFile(Prov *P, ScratchHashCache *cache, const char *role, const char *path)
{
	uint8_t d[SCRATCH_HASH];
	char    text[2 * SCRATCH_HASH + 16], name[128];
	char    tag;

	if (path == NULL || path[0] == '\0') return;
	if (strcmp(path, "none") == 0) { /* the sentinel of an input the run does not use */
		provStr(P, "provenance/input", role, "not used");
		return;
	}
	tag = scratchInputDigest(cache, path, d);
	if (tag == 'n') return;
	if (tag == 'a') {
		snprintf(text, sizeof text, "unreadable");
	} else {
		hex(d, text + (tag == 'u' ? 9 : 0));
		if (tag == 'u') memcpy(text, "unhashed:", 9);
	}
	provStr(P, "provenance/input", role, text);
	snprintf(name, sizeof name, "%s_path", role);
	provStr(P, "provenance/input", name, path);
}

/* --- The files that a run of TOML starts from (restart.state_file, .jgas_file, .imu_file, Q-117): an input as the
	   others, and the identity of the run that made it, under /provenance/restart_source (h5RestartSource). A file that
	   cannot be read leaves no hash at all: the run that needed it has failed before this, and a restart from a
	   checkpoint (which supersedes the files and does not read them) goes on without it; a file that is there and has
	   changed is an input that differs, as for any other -- ------------------------------------------------------ */

static void restartFile(Prov *P, ScratchHashCache *cache, const char *role, const char *path)
{
	uint8_t d[SCRATCH_HASH];

	if (path == NULL || path[0] == '\0') return;
	if (scratchInputDigest(cache, path, d) == 'a') return;
	inputFile(P, cache, role, path);
}

static void inputFiles(RHState *rh, Prov *P)
{
	ScratchHashCache cache;
	const InputData *in = &rh->options->input;
	const Options   *op = rh->options;
	const RHTables  *t  = rh->tables;
	char             role[64];
	int              n;

	memset(&cache, 0, sizeof cache);
	provGroup(P, "provenance/input");
	inputFile(P, &cache, "atmosphere", in->atmos_input);
	inputFile(P, &cache, "abundances", in->abund_input);
	inputFile(P, &cache, "wavelength_table", in->wavetable_input);
	inputFile(P, &cache, "opacity_fudge", in->fudgeData);
	for (n = 0; n < op->kurucz.count; n++) {
		snprintf(role, sizeof role, "kurucz_%d", n);
		inputFile(P, &cache, role, op->kurucz.file[n]);
	}
	for (n = 0; n < op->atoms.count; n++) {
		snprintf(role, sizeof role, "atom_%d", n);
		inputFile(P, &cache, role, op->atoms.entry[n].file);
	}
	for (n = 0; n < op->molecules.count; n++) {
		snprintf(role, sizeof role, "molecule_%d", n);
		inputFile(P, &cache, role, op->molecules.entry[n].file);
	}
	if (t != NULL) {
		static const char *const barklem[3] = {"barklem_sp", "barklem_pd", "barklem_df"};

		for (n = 0; n < 3; n++) inputFile(P, &cache, barklem[n], t->barklem[n].file.path);
		inputFile(P, &cache, "hminus_bf", t->hminus_bf.file.path);
		inputFile(P, &cache, "gaunt_ff", t->gaunt_ff.file.path);
		inputFile(P, &cache, "partition_functions", t->pf.file.path);
	}
	if (rh->commandline.mode != RUN_MODE_TOSTATE) { /* (a converted file records its sources in /provenance/converted) */
		restartFile(P, &cache, "restart_state", in->stateRestartFile);
		restartFile(P, &cache, "restart_jgas", in->JgasRestartFile);
		/* (a file store that restarts from Imu.dat updates that file in place: it is not the file of the earlier run
			after the first iteration, so it is not an input to hash, as imuRestartFills has it) */
		if (!(in->imu_store == IMU_STORE_FILE && strcmp(in->ImuRestartFile, IMU_FILENAME) == 0 && rh->commandline.mode != RUN_MODE_RAY))
			restartFile(P, &cache, "restart_imu", in->ImuRestartFile);
	}
	scratchHashCacheFree(&cache);
}
/* ------- end ---------------------------- inputs ----------------- */

/* ------- begin -------------------------- h5RestartSource -------- */

/* --- The identity of the run that made a restart file (Q-117), copied from its /provenance into
	   /provenance/restart_source so that the outputs carry the chain of runs: config_sha256, git_describe, the table of
	   its segments (segments_count, segments_table) and exact. The state file is described by the attributes without a
	   prefix, the Jgas file and the Imu file (when they are not the state file) by those with the prefix jgas_ and imu_.
	   A file without /provenance (an older binary file such as Jgas.dat or Imu.dat, or not made by rh) has the path
	   and the hash only, and identity = "none". A checkpoint that carries the group to a restarted run (h5RestartSourceCarry)
	   keeps it when the file is gone -- ------------------------------------------------------ */

static const struct {
	const char *name;
	bool_t      isInt;
} sourceAttr[] = {{"config_sha256", FALSE}, {"git_describe", FALSE}, {"segments_count", TRUE}, {"segments_table", FALSE}, {"exact", TRUE}};

#define SOURCE_GROUP "provenance/restart_source"

static void restartSourceOf(RHState *rh, Prov *P, const char *prefix, const char *path, const char *hashed)
{
	char   name[64], *text;
	H5Out *in = NULL;
	int    value;

	if (path == NULL || path[0] == '\0' || hashed == NULL) return;
	provGroup(P, SOURCE_GROUP);
	snprintf(name, sizeof name, "%spath", prefix);
	provStr(P, SOURCE_GROUP, name, path);
	snprintf(name, sizeof name, "%ssha256", prefix);
	provStr(P, SOURCE_GROUP, name, hashed);
	snprintf(name, sizeof name, "%sidentity", prefix);
	if (h5outOpenRead(rh, "restart_source", path, &in) != RH_OK) { /* (not an HDF5 file) */
		ClearError(rh);
		provStr(P, SOURCE_GROUP, name, "none");
		return;
	}
	if ((text = h5outReadAttrString(in, "provenance", "config_sha256")) == NULL) {
		provStr(P, SOURCE_GROUP, name, "none");
		h5outCloseRead(in);
		return;
	}
	provStr(P, SOURCE_GROUP, name, "rh");
	snprintf(name, sizeof name, "%sconfig_sha256", prefix);
	provStr(P, SOURCE_GROUP, name, text);
	free(text);
	if ((text = h5outReadAttrString(in, "provenance/build", "git_describe")) != NULL) {
		snprintf(name, sizeof name, "%sgit_describe", prefix);
		provStr(P, SOURCE_GROUP, name, text);
		free(text);
	}
	if (h5outReadAttrI32(in, "provenance/segments", "count", &value)) {
		snprintf(name, sizeof name, "%ssegments_count", prefix);
		provInt(P, SOURCE_GROUP, name, value);
	}
	if ((text = h5outReadAttrString(in, "provenance/segments", "table")) != NULL) {
		snprintf(name, sizeof name, "%ssegments_table", prefix);
		provStr(P, SOURCE_GROUP, name, text);
		free(text);
	}
	if (h5outReadAttrI32(in, "provenance/run", "exact", &value)) {
		snprintf(name, sizeof name, "%sexact", prefix);
		provInt(P, SOURCE_GROUP, name, value);
	}
	h5outCloseRead(in);
}

static const char *inputHash(const Prov *P, const char *role)
{
	int n;

	for (n = 0; n < P->N; n++)
		if (P->item[n].name != NULL && P->item[n].text != NULL && !strcmp(P->item[n].group, "provenance/input") && !strcmp(P->item[n].name, role)) return P->item[n].text;
	return NULL;
}

static void restartSource(RHState *rh, Prov *P)
{
	const InputData *in = &rh->options->input;

	if (rh->commandline.mode == RUN_MODE_TOSTATE) return;
	restartSourceOf(rh, P, "", in->stateRestartFile, inputHash(P, "restart_state"));
	if (strcmp(in->JgasRestartFile, in->stateRestartFile) != 0) restartSourceOf(rh, P, "jgas_", in->JgasRestartFile, inputHash(P, "restart_jgas"));
	if (strcmp(in->ImuRestartFile, in->stateRestartFile) != 0) restartSourceOf(rh, P, "imu_", in->ImuRestartFile, inputHash(P, "restart_imu"));
}
/* ------- end ---------------------------- h5RestartSource -------- */

/* ------- begin -------------------------- config ----------------- */

/* the configuration as --show-config prints it, and its hash */

static void configText(RHState *rh, Prov *P)
{
	char      *text = NULL;
	size_t     size = 0;
	FILE      *fp   = open_memstream(&text, &size);
	SHA256_CTX c;
	uint8_t    d[SCRATCH_HASH];
	char       digest[2 * SCRATCH_HASH + 1];

	if (fp == NULL) {
		provStr(P, "provenance", "config_toml", "(unavailable)");
		return;
	}
	if (rh->options->convertedConfig != NULL) {
		/* a converted run (rh-convert --to-state): the document that rh-convert made from the keyword file */
		fputs(rh->options->convertedConfig, fp);
	} else if (printConfig(rh, fp) != RH_OK) {
		/* (nothing to say about it here: the run's own status is the one that matters) */
		ClearError(rh);
	}
	fclose(fp);
	if (text == NULL) text = strdup("");
	provStr(P, "provenance", "config_toml", text);
	sha256_init(&c);
	sha256_update(&c, (const BYTE *) text, size);
	sha256_final(&c, d);
	hex(d, digest);
	provStr(P, "provenance", "config_sha256", digest);
	free(text);
}
/* ------- end ---------------------------- config ----------------- */

/* ------- begin -------------------------- build, platform, run --- */

static void buildInfo(Prov *P)
{
	unsigned major, minor, release;
	char     text[64];

	provGroup(P, "provenance/build");
	provStr(P, "provenance/build", "rh_version", RH_VERSION_STR);
	provStr(P, "provenance/build", "git_describe", RH_GIT_DESCRIBE);
	provStr(P, "provenance/build", "compiler", RH_BUILD_COMPILER);
	provStr(P, "provenance/build", "build_type", RH_BUILD_TYPE);
	provStr(P, "provenance/build", "flags", RH_BUILD_FLAGS);
	provStr(P, "provenance/build", "hdf5_header", H5_VERS_STR);
	if (H5get_libversion(&major, &minor, &release) >= 0) {
		snprintf(text, sizeof text, "%u.%u.%u", major, minor, release);
		provStr(P, "provenance/build", "hdf5_library", text);
	}
}

static void cpuModel(char *text, size_t size)
{
	snprintf(text, size, "unknown");
#ifdef __APPLE__
	{
		size_t len = size;

		if (sysctlbyname("machdep.cpu.brand_string", text, &len, NULL, 0) != 0) snprintf(text, size, "unknown");
	}
#else
	{
		FILE *fp = fopen("/proc/cpuinfo", "r");
		char  line[512];

		if (fp != NULL) {
			while (fgets(line, sizeof line, fp) != NULL) {
				if (strncmp(line, "model name", 10) == 0) {
					char *colon = strchr(line, ':');

					if (colon != NULL) {
						char *p = colon + 1;

						while (*p == ' ' || *p == '\t') p++;
						p[strcspn(p, "\r\n")] = '\0';
						snprintf(text, size, "%s", p);
						break;
					}
				}
			}
			fclose(fp);
		}
	}
#endif
}

static void platformInfo(Prov *P)
{
	struct utsname u;
	char           cpu[256];

	provGroup(P, "provenance/platform");
#ifdef __GLIBC__
	provStr(P, "provenance/platform", "c_library", "glibc");
	provStr(P, "provenance/platform", "c_library_version", gnu_get_libc_version());
#else
	provStr(P, "provenance/platform", "c_library", "unknown");
#endif
	cpuModel(cpu, sizeof cpu);
	provStr(P, "provenance/platform", "cpu_model", cpu);
	if (uname(&u) == 0) { /* (not the node name: nothing about the machine but its kind) */
		provStr(P, "provenance/platform", "os_name", u.sysname);
		provStr(P, "provenance/platform", "os_release", u.release);
		provStr(P, "provenance/platform", "machine", u.machine);
	}
}

static void runInfo(RHState *rh, Prov *P)
{
	const char *env = getenv("RH_READONLY_CHECK");

	provGroup(P, "provenance/run");
	provInt(P, "provenance/run", "threads", rh->run.Nthreads);
	provStr(P, "provenance/run", "RH_READONLY_CHECK", (env != NULL) ? env : "(unset)");
}
/* ------- end ---------------------------- build, platform, run --- */

/* ------- begin -------------------------- h5GridSha256 ---------- */

/* the hash of the wavelength grid, in vacuum, as grid_sha256 of the files has it; a restart compares it (Q-100) */

void h5GridSha256(RHState *rh, uint8_t d[SCRATCH_HASH])
{
	rhGridSha256(rh, d); /* in the core since Q-112: a checkpoint carries it */
}

void h5HashHex(const uint8_t d[SCRATCH_HASH], char text[2 * SCRATCH_HASH + 1])
{
	hex(d, text);
}
/* ------- end ---------------------------- h5GridSha256 ---------- */

/* ------- begin -------------------------- h5WriteProvenance ------ */

static Prov *provenance(RHState *rh)
{
	Prov   *P = (Prov *) callocOrAbort(1, sizeof(Prov));
	uint8_t d[SCRATCH_HASH];
	char    digest[2 * SCRATCH_HASH + 1];

	provGroup(P, "provenance");
	configText(rh, P);

	/* --- The atmosphere as the run read it (before any update of n_e
		   or of the hydrostatic structure, so a run that starts from
		   its own output gets the same hash), and the wavelength grid
		   in vacuum, as the background file's key has it -- -------- */

	hex(rh->atmos->asread_sha256, digest);
	provStr(P, "provenance", "atmosphere_sha256", digest);
	h5GridSha256(rh, d);
	hex(d, digest);
	provStr(P, "provenance", "grid_sha256", digest);

	inputFiles(rh, P);
	restartSource(rh, P);
	buildInfo(P);
	platformInfo(P);
	runInfo(rh, P);
	return P;
}

void h5WriteProvenance(RHState *rh, H5Out *out)
{
	RHAnalysisWriter *a = &rh->solver->analysis;
	const Prov       *P;
	int               n;

	if (a->provenance == NULL) {
		a->provenance      = provenance(rh);
		a->provenance_free = provFree;
	}
	P = (const Prov *) a->provenance;
	for (n = 0; n < P->N; n++) {
		const ProvItem *it = &P->item[n];

		h5outGroup(out, it->group);
		if (it->name == NULL) continue;
		if (it->text != NULL)
			h5outAttrString(out, it->group, it->name, it->text);
		else
			h5outAttrI32(out, it->group, it->name, it->value);
	}
	segmentsAttrs(rh, out);
}
/* ------- end ---------------------------- h5WriteProvenance ------ */

/* ------- begin -------------------------- segments ---------------- */

/* --- The segments of a checkpointed run (Q-113): one row for each process that worked on the solution, in order,
	   carried from checkpoint to checkpoint. A row: the first and the last iteration it did, the threads, the build
	   (the version, the compiler and the build type: another build is refused on a restart, the row is for the
	   record), the CPU model and the C library, and how it started: "fresh", or "exact" (from a checkpoint of the
	   exact level; "compact" in a later layer; "converted" for the files of rh --convert; "rerun" for a re-run of
	   a columns file). Every file with a /provenance group has the table: a run that never checkpointed or restarted
	   has one row, "fresh", made when the first file is written, with its first and last iteration (both 0 when it
	   did no iterations: rays, columns, a run of a state file). The outputs and the checkpoints have the table as the text
	   attribute /provenance/segments@table (a header line, then one tab-separated line a row) and the count
	   @count; /provenance/run@exact says whether the continued run is bit for bit the one that was not stopped:
	   not when a segment has other threads, another CPU model or another C library than the one before it, or
	   started from a compact checkpoint -- --------------------------------------------------------- */

static Prov       *cachedProv(RHState *rh);
static const char *provText(RHState *rh, const char *group, const char *name);

static void clean(char *text)
{
	for (; *text != '\0'; text++)
		if (*text == '\t' || *text == '\n') *text = ' ';
}

static void currentSegment(RHState *rh, H5Segment *g, const char *start, int first)
{
	memset(g, 0, sizeof *g);
	g->first   = first;
	g->last    = (first > 0) ? first - 1 : 0; /* (a row begun at 0 does no iterations of its own: 0 and 0, docs/OUTPUT.md) */
	g->threads = rh->run.Nthreads;
	snprintf(g->build, sizeof g->build, "%s, %s, %s", (RH_GIT_DESCRIBE)[0] != '\0' ? RH_GIT_DESCRIBE : RH_VERSION_STR, RH_BUILD_COMPILER, RH_BUILD_TYPE);
	cpuModel(g->cpu, sizeof g->cpu);
#ifdef __GLIBC__
	snprintf(g->libc, sizeof g->libc, "glibc %s", gnu_get_libc_version());
#else
	snprintf(g->libc, sizeof g->libc, "unknown");
#endif
	snprintf(g->start, sizeof g->start, "%s", start);
	clean(g->build);
	clean(g->cpu);
	clean(g->libc);
}

static H5Segment *segAdd(Prov *P)
{
	if (P->Nseg == P->Nsegalloc) {
		P->Nsegalloc = P->Nsegalloc ? 2 * P->Nsegalloc : 8;
		P->seg       = (H5Segment *) reallocOrAbort(P->seg, (size_t) P->Nsegalloc * sizeof(H5Segment));
	}
	return &P->seg[P->Nseg++];
}

void h5SegmentsBegin(RHState *rh, const char *start, int first)
{
	Prov *P = cachedProv(rh);

	currentSegment(rh, segAdd(P), start, first);
}

void h5SegmentsEnd(RHState *rh, int last)
{
	Prov *P = cachedProv(rh);

	if (P->Nseg > 0) P->seg[P->Nseg - 1].last = last;
}

bool_t h5SegmentsExact(RHState *rh)
{
	const Prov *P = cachedProv(rh);
	int         n;

	for (n = 0; n < P->Nseg; n++) {
		if (!strcmp(P->seg[n].start, "compact") || !strcmp(P->seg[n].start, "converted")) return FALSE;
		if (n > 0 && (P->seg[n].threads != P->seg[n - 1].threads || strcmp(P->seg[n].cpu, P->seg[n - 1].cpu) != 0 || strcmp(P->seg[n].libc, P->seg[n - 1].libc) != 0))
			return FALSE;
	}
	return TRUE;
}

int h5SegmentsCount(RHState *rh)
{
	return cachedProv(rh)->Nseg;
}

#define SEG_HEADER "first_iteration\tlast_iteration\tthreads\tbuild\tcpu_model\tc_library\tstart\n"

static void segmentsAttrs(RHState *rh, H5Out *out)
{
	const Prov      *P = cachedProv(rh);
	H5Segment        only; /* a run without a table of its own: one segment, fresh */
	const H5Segment *seg  = P->seg;
	int              Nseg = P->Nseg, niter = rh->solver->outer.info.niter;
	bool_t           exact;
	size_t           size;
	char            *text, *p;
	int              n;

	if (Nseg == 0) {
		currentSegment(rh, &only, "fresh", (niter > 0) ? 1 : 0);
		only.last = niter;
		seg       = &only;
		Nseg      = 1;
		exact     = TRUE;
	} else {
		exact = h5SegmentsExact(rh);
	}
	size = sizeof SEG_HEADER + (size_t) Nseg * (3 * 16 + sizeof(H5Segment));
	text = (char *) mallocOrAbort(size);
	p    = text + snprintf(text, size, "%s", SEG_HEADER);
	for (n = 0; n < Nseg; n++) {
		const H5Segment *g = &seg[n];

		p += snprintf(p, size - (size_t) (p - text), "%d\t%d\t%d\t%s\t%s\t%s\t%s\n", g->first, g->last, g->threads, g->build, g->cpu, g->libc, g->start);
	}
	h5outGroup(out, "provenance/segments");
	h5outAttrI32(out, "provenance/segments", "count", Nseg);
	h5outAttrString(out, "provenance/segments", "table", text);
	h5outAttrBool(out, "provenance/run", "exact", exact);
	free(text);
}

/* the table of this run into a file that already has a /provenance (the columns file of a re-run) */
void h5SegmentsWrite(RHState *rh, H5Out *out)
{
	segmentsAttrs(rh, out);
}

/* the rows of the table of a checkpoint (h5outOpenRead): carried, the rows of this process follow; FALSE if the file has
   none or they are not readable */
bool_t h5SegmentsCarry(RHState *rh, H5Out *file)
{
	Prov *P    = cachedProv(rh);
	char *text = h5outReadAttrString(file, "provenance/segments", "table"), *copy, *line, *save = NULL;
	int   count;

	if (text == NULL || !h5outReadAttrI32(file, "provenance/segments", "count", &count) || count < 1) {
		free(text);
		return FALSE;
	}
	copy = strdup(text);
	free(text);
	for (line = strtok_r(copy, "\n", &save); line != NULL; line = strtok_r(NULL, "\n", &save)) {
		H5Segment g;
		char      build[sizeof g.build], cpu[sizeof g.cpu], libc[sizeof g.libc], start[sizeof g.start];

		if (!strncmp(line, "first_iteration", 15)) continue;
		memset(&g, 0, sizeof g);
		if (sscanf(line, "%d\t%d\t%d\t%159[^\t]\t%159[^\t]\t%47[^\t]\t%15s", &g.first, &g.last, &g.threads, build, cpu, libc, start) != 7) {
			free(copy);
			return FALSE;
		}
		snprintf(g.build, sizeof g.build, "%s", build);
		snprintf(g.cpu, sizeof g.cpu, "%s", cpu);
		snprintf(g.libc, sizeof g.libc, "%s", libc);
		snprintf(g.start, sizeof g.start, "%s", start);
		*segAdd(P) = g;
	}
	free(copy);
	return P->Nseg >= count;
}

/* the group /provenance/restart_source of a checkpoint (Q-117): what this run did not make itself, because the restart file
   is gone, is taken from the checkpoint; what it made (the file is there) is kept */
void h5RestartSourceCarry(RHState *rh, H5Out *file)
{
	static const char *const prefix[] = {"", "jgas_", "imu_"};
	Prov                    *P        = cachedProv(rh);
	int                      k, a;

	for (k = 0; k < 3; k++) {
		char name[64];

		snprintf(name, sizeof name, "%spath", prefix[k]);
		if (provText(rh, SOURCE_GROUP, name) != NULL) continue;
		for (a = -2; a < (int) (sizeof sourceAttr / sizeof *sourceAttr); a++) {
			const char *what  = (a == -2) ? "path" : (a == -1) ? "sha256"
															   : sourceAttr[a].name;
			bool_t      isInt = (a >= 0) && sourceAttr[a].isInt;

			snprintf(name, sizeof name, "%s%s", prefix[k], what);
			if (isInt) {
				int value;

				if (h5outReadAttrI32(file, SOURCE_GROUP, name, &value)) {
					provGroup(P, SOURCE_GROUP);
					provInt(P, SOURCE_GROUP, name, value);
				}
			} else {
				char *text = h5outReadAttrString(file, SOURCE_GROUP, name);

				if (text != NULL) {
					provGroup(P, SOURCE_GROUP);
					provStr(P, SOURCE_GROUP, name, text);
					free(text);
				}
			}
		}
		snprintf(name, sizeof name, "%sidentity", prefix[k]);
		{
			char *text = h5outReadAttrString(file, SOURCE_GROUP, name);

			if (text != NULL) {
				provStr(P, SOURCE_GROUP, name, text);
				free(text);
			}
		}
	}
}
/* ------- end ---------------------------- segments ---------------- */

/* ------- begin -------------------------- build and platform ------ */

/* --- Another build is not the one that wrote a checkpoint (the numbers would not continue); another platform is
	   told and the restart goes on (the bits then differ at rounding). The first attribute of the group that
	   differs from this run's, in detail -- --------------------------------------------------------- */

static bool_t groupDiffers(RHState *rh, H5Out *file, const char *group, const char *const *name, char *detail, size_t size)
{
	int n;

	(void) provText(rh, "provenance", "config_toml"); /* (makes the record) */
	for (n = 0; name[n] != NULL; n++) {
		const char *now = provText(rh, group, name[n]);
		char       *old = h5outReadAttrString(file, group, name[n]);

		if (((now == NULL) != (old == NULL)) || (now != NULL && strcmp(now, old) != 0)) {
			snprintf(detail, size, "%s differs: the checkpoint has %s, this run has %s", name[n], old ? old : "(absent)", now ? now : "(absent)");
			free(old);
			return TRUE;
		}
		free(old);
	}
	return FALSE;
}

bool_t h5ProvenanceBuildDiffers(RHState *rh, H5Out *file, char *detail, size_t size)
{
	static const char *const name[] = {"rh_version", "git_describe", "compiler", "build_type", "flags", NULL};

	return groupDiffers(rh, file, "provenance/build", name, detail, size);
}

bool_t h5ProvenancePlatformDiffers(RHState *rh, H5Out *file, char *detail, size_t size)
{
	static const char *const name[] = {"cpu_model", "c_library", "c_library_version", NULL};

	return groupDiffers(rh, file, "provenance/platform", name, detail, size);
}
/* ------- end ---------------------------- build and platform ------ */

/* ------- begin -------------------------- h5ProvenanceConverted -- */

/* --- A file made from the files of a keyword run (rh --convert --to-state, Q-107): the hashes above describe the
	   inputs as they are at conversion time, not those of the old run, so the file says it is not vouched for, lists the
	   files it was made from (name, size, SHA-256 as for the inputs) and the checks made against the inputs with their
	   outcomes, under /provenance/converted -- ---------------------------------------------------- */

static Prov *cachedProv(RHState *rh)
{
	RHAnalysisWriter *a = &rh->solver->analysis;

	if (a->provenance == NULL) {
		a->provenance      = provenance(rh);
		a->provenance_free = provFree;
	}
	return (Prov *) a->provenance;
}

void h5ProvenanceConvertedFile(RHState *rh, const char *role, const char *path)
{
	Prov       *P = cachedProv(rh);
	uint8_t     d[SCRATCH_HASH];
	char        text[2 * SCRATCH_HASH + 16], name[128];
	char        tag;
	struct stat st;

	provGroup(P, "provenance/converted");
	tag = scratchInputDigest(NULL, path, d);
	if (tag == 'a' || tag == 'n') {
		snprintf(text, sizeof text, "unreadable");
	} else {
		hex(d, text + (tag == 'u' ? 9 : 0));
		if (tag == 'u') memcpy(text, "unhashed:", 9);
	}
	provStr(P, "provenance/converted", role, text);
	snprintf(name, sizeof name, "%s_path", role);
	provStr(P, "provenance/converted", name, path);
	snprintf(name, sizeof name, "%s_size", role);
	if (stat(path, &st) == 0)
		snprintf(text, sizeof text, "%lld", (long long) st.st_size);
	else
		snprintf(text, sizeof text, "unknown");
	provStr(P, "provenance/converted", name, text);
}

void h5ProvenanceConvertedCheck(RHState *rh, const char *name, const char *outcome)
{
	Prov *P = cachedProv(rh);
	char  attr[128];

	provGroup(P, "provenance/converted");
	snprintf(attr, sizeof attr, "check_%s", name);
	provStr(P, "provenance/converted", attr, outcome);
}

void h5ProvenanceConverted(RHState *rh, bool_t forced)
{
	Prov *P = cachedProv(rh);

	if (P->Nseg == 0) h5SegmentsBegin(rh, "converted", 0); /* the numbers come from another program: not exact */
	provStr(P, "provenance", "converted_from", "keyword run");
	provInt(P, "provenance", "inputs_vouched", 0);
	provGroup(P, "provenance/converted");
	provInt(P, "provenance/converted", "forced", forced ? 1 : 0);
}
/* ------- end ---------------------------- h5ProvenanceConverted -- */

/* ------- begin -------------------------- h5ProvenanceDiffers ---- */

/* --- The provenance of a file opened by h5outAppend against this run's (the re-run of the columns, Q-89 part 4). The
	   configuration is compared key by key as --show-config prints it, without the keys that `ignore` lists (a key, or
	   a prefix that ends in a dot), and without the comments that say whether a value was set or is the default -- ---- */

typedef struct {
	char *key, *text;
} CfgItem;

static const char *provText(RHState *rh, const char *group, const char *name)
{
	RHAnalysisWriter *a = &rh->solver->analysis;
	const Prov       *P;
	int               n;

	if (a->provenance == NULL) {
		a->provenance      = provenance(rh);
		a->provenance_free = provFree;
	}
	P = (const Prov *) a->provenance;
	for (n = 0; n < P->N; n++)
		if (P->item[n].name != NULL && P->item[n].text != NULL && !strcmp(P->item[n].group, group) && !strcmp(P->item[n].name, name)) return P->item[n].text;
	return NULL;
}

static bool_t ignored(const char *key, const char *const *ignore)
{
	for (; *ignore != NULL; ignore++) {
		size_t n = strlen(*ignore);

		if ((*ignore)[n - 1] == '.' ? !strncmp(key, *ignore, n) : !strcmp(key, *ignore)) return TRUE;
	}
	return FALSE;
}

/* the items of a configuration text: "section.key" and the value for a key line, "section#k" and the line for any other
   (the lines of an array); the tag that says set, default or derived is dropped, a commented key (a default) is a key */

static int cfgItems(const char *text, const char *const *ignore, CfgItem **result)
{
	CfgItem *item = NULL;
	int      N = 0, Nalloc = 0, other = 0;
	char     section[256] = "", *copy = strdup(text), *save = NULL, *line;

	for (line = strtok_r(copy, "\n", &save); line != NULL; line = strtok_r(NULL, "\n", &save)) {
		char       *p = line, *eq, key[300], *tag;
		const char *k;
		size_t      n;
		bool_t      commented = FALSE;

		while (*p == ' ' || *p == '\t') p++;
		if (*p == '\0') continue;
		if (*p == '#') {
			commented = TRUE;
			p++;
			while (*p == ' ') p++;
		}
		if (*p == '[' && !commented) {
			snprintf(section, sizeof section, "%s", p + 1 + (p[1] == '['));
			section[strcspn(section, "]")] = '\0';
			other                          = 0;
			continue;
		}
		n = strspn(p, "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-.");
		if (n > 0 && !strncmp(p + n, " = ", 3)) {
			snprintf(key, sizeof key, "%s%s%.*s", section, section[0] ? "." : "", (int) n, p);
			eq = p + n + 3;
			if ((tag = strstr(eq, "  # ")) != NULL && strlen(tag + 4) < 16 && strchr(tag + 4, '"') == NULL) {
				while ((k = strstr(tag + 1, "  # ")) != NULL && strlen(k + 4) < 16) tag = (char *) k;
				*tag = '\0';
			}
			if (ignored(key, ignore)) continue;
		} else if (commented) {
			continue; /* (a comment) */
		} else {
			snprintf(key, sizeof key, "%s#%d", section, ++other);
			eq = p;
		}
		if (N == Nalloc) {
			Nalloc = Nalloc ? 2 * Nalloc : 256;
			item   = (CfgItem *) reallocOrAbort(item, (size_t) Nalloc * sizeof *item);
		}
		item[N].key  = strdup(key);
		item[N].text = strdup(eq);
		N++;
	}
	free(copy);
	*result = item;
	return N;
}

static void cfgFree(CfgItem *item, int N)
{
	for (int n = 0; n < N; n++) {
		free(item[n].key);
		free(item[n].text);
	}
	free(item);
}

static const CfgItem *cfgFind(const CfgItem *item, int N, const char *key)
{
	for (int n = 0; n < N; n++)
		if (!strcmp(item[n].key, key)) return &item[n];
	return NULL;
}

/* the first difference of the configuration of the file and of this run; TRUE when there is one */
static bool_t configDiffers(RHState *rh, H5Out *file, const char *const *ignore, char *detail, size_t size)
{
	char       *old = h5outReadAttrString(file, "provenance", "config_toml");
	CfgItem    *a = NULL, *b = NULL;
	int         Na, Nb, n;
	bool_t      differs = FALSE;
	const char *now     = provText(rh, "provenance", "config_toml");

	if (old == NULL || now == NULL) {
		snprintf(detail, size, "the file does not record its configuration (written by a version that did not)");
		free(old);
		return TRUE;
	}
	Na = cfgItems(old, ignore, &a);
	Nb = cfgItems(now, ignore, &b);
	for (n = 0; n < Na + Nb && !differs; n++) {
		const CfgItem *x = (n < Na) ? &a[n] : &b[n - Na], *y = (n < Na) ? cfgFind(b, Nb, x->key) : cfgFind(a, Na, x->key);

		if (n >= Na && y != NULL) continue; /* (found in the first pass) */
		if (y != NULL && !strcmp(x->text, y->text)) continue;
		differs = TRUE;
		snprintf(detail, size, "the configuration differs at %s: the file has %s, this run has %s%s", x->key, (n < Na) ? x->text : (y ? y->text : "(absent)"),
				 (n < Na) ? (y ? y->text : "(absent)") : x->text,
				 !strcmp(x->key, "background.scattering.iter_limit") ? " (derived from solver.iter_limit when not set: set it to the value of the first run to change solver.iter_limit)" : "");
	}
	cfgFree(a, Na);
	cfgFree(b, Nb);
	free(old);
	return differs;
}

/* one attribute of /provenance/input against this run's; TRUE when it differs */
static bool_t inputDiffers(RHState *rh, H5Out *file, const char *name, char *detail, size_t size)
{
	const char *now     = provText(rh, "provenance/input", name);
	char       *old     = h5outReadAttrString(file, "provenance/input", name);
	bool_t      differs = ((now == NULL) != (old == NULL)) || (now != NULL && strcmp(now, old) != 0);

	if (differs) {
		snprintf(detail, size, "the input %s differs: the file has %s, this run has %s", name, old ? old : "(absent)", now ? now : "(absent)");
	}
	free(old);
	return differs;
}

bool_t h5ProvenanceDiffers(RHState *rh, H5Out *file, const char *const *ignore, int stage, char *detail, size_t size)
{
	const Prov *P;
	int         n;
	char        digest[2 * SCRATCH_HASH + 1];
	uint8_t     d[SCRATCH_HASH];
	char       *old;

	(void) provText(rh, "provenance", "config_toml"); /* (makes it) */
	P = (const Prov *) rh->solver->analysis.provenance;
	if (stage == H5PROV_ATMOSPHERE)
		return inputDiffers(rh, file, "atmosphere", detail, size) || inputDiffers(rh, file, "atmosphere_path", detail, size);
	for (n = 0; n < P->N; n++) {
		const ProvItem *it = &P->item[n];

		if (it->name != NULL && it->text != NULL && !strcmp(it->group, "provenance/input") && inputDiffers(rh, file, it->name, detail, size)) return TRUE;
	}
	h5GridSha256(rh, d);
	hex(d, digest);
	old = h5outReadAttrString(file, "provenance", "grid_sha256");
	if (old == NULL || strcmp(old, digest) != 0) {
		snprintf(detail, size, "the wavelength grid differs (grid_sha256: the file has %.12s, this run has %.12s)", old ? old : "(absent)", digest);
		free(old);
		return TRUE;
	}
	free(old);
	return configDiffers(rh, file, ignore, detail, size);
}
/* ------- end ---------------------------- h5ProvenanceDiffers ---- */
