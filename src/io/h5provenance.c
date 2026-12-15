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
								code reads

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
	ProvItem *item;
	int       N, Nalloc;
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
	scratchHashCacheFree(&cache);
}
/* ------- end ---------------------------- inputs ----------------- */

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
	if (printConfig(rh, fp) != RH_OK) {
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
	provStr(P, "provenance/build", "rh_version", RH_VERSION);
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
	SHA256_CTX c;
	int        Nspect = rh->model->spectrum.Nspect;

	sha256_init(&c);
	sha256_update(&c, (const BYTE *) &Nspect, sizeof Nspect);
	if (Nspect > 0) sha256_update(&c, (const BYTE *) rh->model->spectrum.lambda, (size_t) Nspect * sizeof(double));
	sha256_final(&c, d);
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
}
/* ------- end ---------------------------- h5WriteProvenance ------ */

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
