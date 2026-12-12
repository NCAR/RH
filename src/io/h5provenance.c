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

static void inputFile(H5Out *out, ScratchHashCache *cache, const char *role, const char *path)
{
	uint8_t d[SCRATCH_HASH];
	char    text[2 * SCRATCH_HASH + 16], name[128];
	char    tag;

	if (path == NULL || path[0] == '\0') return;
	tag = scratchInputDigest(cache, path, d);
	if (tag == 'n') return;
	if (tag == 'a') {
		snprintf(text, sizeof text, "unreadable");
	} else {
		hex(d, text + (tag == 'u' ? 9 : 0));
		if (tag == 'u') memcpy(text, "unhashed:", 9);
	}
	h5outAttrString(out, "provenance/input", role, text);
	snprintf(name, sizeof name, "%s_path", role);
	h5outAttrString(out, "provenance/input", name, path);
}

static void inputFiles(RHState *rh, H5Out *out)
{
	ScratchHashCache cache;
	const InputData *in = &rh->options->input;
	const Options   *op = rh->options;
	const RHTables  *t  = rh->tables;
	char             role[64];
	int              n;

	memset(&cache, 0, sizeof cache);
	h5outGroup(out, "provenance/input");
	inputFile(out, &cache, "atmosphere", in->atmos_input);
	inputFile(out, &cache, "abundances", in->abund_input);
	inputFile(out, &cache, "wavelength_table", in->wavetable_input);
	inputFile(out, &cache, "opacity_fudge", in->fudgeData);
	for (n = 0; n < op->kurucz.count; n++) {
		snprintf(role, sizeof role, "kurucz_%d", n);
		inputFile(out, &cache, role, op->kurucz.file[n]);
	}
	for (n = 0; n < op->atoms.count; n++) {
		snprintf(role, sizeof role, "atom_%d", n);
		inputFile(out, &cache, role, op->atoms.entry[n].file);
	}
	for (n = 0; n < op->molecules.count; n++) {
		snprintf(role, sizeof role, "molecule_%d", n);
		inputFile(out, &cache, role, op->molecules.entry[n].file);
	}
	if (t != NULL) {
		static const char *const barklem[3] = {"barklem_sp", "barklem_pd", "barklem_df"};

		for (n = 0; n < 3; n++) inputFile(out, &cache, barklem[n], t->barklem[n].file.path);
		inputFile(out, &cache, "hminus_bf", t->hminus_bf.file.path);
		inputFile(out, &cache, "gaunt_ff", t->gaunt_ff.file.path);
		inputFile(out, &cache, "partition_functions", t->pf.file.path);
	}
	scratchHashCacheFree(&cache);
}
/* ------- end ---------------------------- inputs ----------------- */

/* ------- begin -------------------------- config ----------------- */

/* the configuration as --show-config prints it, and its hash */

static void configText(RHState *rh, H5Out *out)
{
	char      *text = NULL;
	size_t     size = 0;
	FILE      *fp   = open_memstream(&text, &size);
	SHA256_CTX c;
	uint8_t    d[SCRATCH_HASH];
	char       digest[2 * SCRATCH_HASH + 1];

	if (fp == NULL) {
		h5outAttrString(out, "provenance", "config_toml", "(unavailable)");
		return;
	}
	if (printConfig(rh, fp) != RH_OK) {
		/* (nothing to say about it here: the run's own status is the one that matters) */
		ClearError(rh);
	}
	fclose(fp);
	if (text == NULL) text = strdup("");
	h5outAttrString(out, "provenance", "config_toml", text);
	sha256_init(&c);
	sha256_update(&c, (const BYTE *) text, size);
	sha256_final(&c, d);
	hex(d, digest);
	h5outAttrString(out, "provenance", "config_sha256", digest);
	free(text);
}
/* ------- end ---------------------------- config ----------------- */

/* ------- begin -------------------------- build, platform, run --- */

static void buildInfo(H5Out *out)
{
	unsigned major, minor, release;
	char     text[64];

	h5outGroup(out, "provenance/build");
	h5outAttrString(out, "provenance/build", "rh_version", RH_VERSION);
	h5outAttrString(out, "provenance/build", "git_describe", RH_GIT_DESCRIBE);
	h5outAttrString(out, "provenance/build", "compiler", RH_BUILD_COMPILER);
	h5outAttrString(out, "provenance/build", "build_type", RH_BUILD_TYPE);
	h5outAttrString(out, "provenance/build", "flags", RH_BUILD_FLAGS);
	h5outAttrString(out, "provenance/build", "hdf5_header", H5_VERS_STR);
	if (H5get_libversion(&major, &minor, &release) >= 0) {
		snprintf(text, sizeof text, "%u.%u.%u", major, minor, release);
		h5outAttrString(out, "provenance/build", "hdf5_library", text);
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

static void platformInfo(H5Out *out)
{
	struct utsname u;
	char           cpu[256];

	h5outGroup(out, "provenance/platform");
#ifdef __GLIBC__
	h5outAttrString(out, "provenance/platform", "c_library", "glibc");
	h5outAttrString(out, "provenance/platform", "c_library_version", gnu_get_libc_version());
#else
	h5outAttrString(out, "provenance/platform", "c_library", "unknown");
#endif
	cpuModel(cpu, sizeof cpu);
	h5outAttrString(out, "provenance/platform", "cpu_model", cpu);
	if (uname(&u) == 0) { /* (not the node name: nothing about the machine but its kind) */
		h5outAttrString(out, "provenance/platform", "os_name", u.sysname);
		h5outAttrString(out, "provenance/platform", "os_release", u.release);
		h5outAttrString(out, "provenance/platform", "machine", u.machine);
	}
}

static void runInfo(RHState *rh, H5Out *out)
{
	const char *env = getenv("RH_READONLY_CHECK");

	h5outGroup(out, "provenance/run");
	h5outAttrI32(out, "provenance/run", "threads", rh->run.Nthreads);
	h5outAttrString(out, "provenance/run", "RH_READONLY_CHECK", (env != NULL) ? env : "(unset)");
}
/* ------- end ---------------------------- build, platform, run --- */

/* ------- begin -------------------------- h5WriteProvenance ------ */

void h5WriteProvenance(RHState *rh, H5Out *out)
{
	SHA256_CTX c;
	uint8_t    d[SCRATCH_HASH];
	char       digest[2 * SCRATCH_HASH + 1];
	int        Nspect = rh->model->spectrum.Nspect;

	h5outGroup(out, "provenance");
	configText(rh, out);

	/* --- The atmosphere as the run read it (before any update of n_e
		   or of the hydrostatic structure, so a run that starts from
		   its own output gets the same hash), and the wavelength grid
		   in vacuum, as the background file's key has it -- -------- */

	hex(rh->atmos->asread_sha256, digest);
	h5outAttrString(out, "provenance", "atmosphere_sha256", digest);
	sha256_init(&c);
	sha256_update(&c, (const BYTE *) &Nspect, sizeof Nspect);
	if (Nspect > 0) sha256_update(&c, (const BYTE *) rh->model->spectrum.lambda, (size_t) Nspect * sizeof(double));
	sha256_final(&c, d);
	hex(d, digest);
	h5outAttrString(out, "provenance", "grid_sha256", digest);

	inputFiles(rh, out);
	buildInfo(out);
	platformInfo(out);
	runInfo(rh, out);
}
/* ------- end ---------------------------- h5WriteProvenance ------ */
