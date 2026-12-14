/* ------- file: -------------------------- scratchfile.c ------------

	   The header of the scratch files of a TOML run, and the
	   provenance of the background (scratchfile.h, Q-98).

	   --------------------------                      ----------RH-- */

#include <errno.h>
#include <limits.h>
#include <fcntl.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "sha256.h"
#include "rh.h"
#include "alloc.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "geometryops.h"
#include "scratchfile.h"

#define SCRATCH_HASH_LIMIT (256LL * 1024 * 1024)

/* ------- begin -------------------------- scratchHeader.c --------- */

size_t scratchHeaderSize(int Nspect)
{
	size_t n = SCRATCH_FIXED + (size_t) Nspect;

	return (n + SCRATCH_ALIGN - 1) / SCRATCH_ALIGN * SCRATCH_ALIGN;
}

void scratchHeaderInit(ScratchHeader *h, int kind, int valuesize, int Nspect)
{
	memset(h, 0, sizeof(*h));
	h->version    = SCRATCH_VERSION;
	h->kind       = (uint32_t) kind;
	h->bom        = SCRATCH_BOM;
	h->valuesize  = (uint32_t) valuesize;
	h->Nspect     = (uint32_t) Nspect;
	h->headersize = (uint32_t) scratchHeaderSize(Nspect);
	if (Nspect > 0) h->fl = (uint8_t *) callocOrAbort((size_t) Nspect, 1);
}

void scratchHeaderFree(ScratchHeader *h)
{
	free(h->fl);
	h->fl = NULL;
}

static void put32(uint8_t *b, size_t off, uint32_t v)
{
	memcpy(b + off, &v, 4);
}

static void put64(uint8_t *b, size_t off, uint64_t v)
{
	memcpy(b + off, &v, 8);
}

static uint32_t get32(const uint8_t *b, size_t off)
{
	uint32_t v;

	memcpy(&v, b + off, 4);
	return v;
}

static uint64_t get64(const uint8_t *b, size_t off)
{
	uint64_t v;

	memcpy(&v, b + off, 8);
	return v;
}

rh_status scratchHeaderWrite(RHState *rh, const char *who, int fd, const char *path, const ScratchHeader *h)
{
	uint8_t *b    = (uint8_t *) callocOrAbort(1, h->headersize);
	size_t   done = 0;

	memcpy(b, SCRATCH_MAGIC, sizeof(SCRATCH_MAGIC)); /* with its NUL */
	put32(b, 16, h->version);
	put32(b, 20, h->kind);
	put32(b, 24, h->bom);
	put32(b, 28, h->valuesize);
	put32(b, 32, (uint32_t) h->etaexp);
	put32(b, 36, h->headersize);
	put64(b, 40, h->recsize);
	put64(b, 48, h->reccount);
	put32(b, 56, (uint32_t) h->Nrays);
	put32(b, 60, (uint32_t) h->moving);
	put32(b, 64, (uint32_t) h->Stokes);
	put32(b, 68, (uint32_t) h->magneto_optical);
	put32(b, 72, h->Nspect);
	put32(b, 76, h->Nspace);
	memcpy(b + 80, h->atmosphere, SCRATCH_HASH);
	memcpy(b + 112, h->grid, SCRATCH_HASH);
	memcpy(b + 144, h->model, SCRATCH_HASH);
	memcpy(b + 176, h->options, SCRATCH_HASH);
	memcpy(b + 208, h->key, SCRATCH_HASH);
	if (h->Nspect > 0 && h->fl != NULL) memcpy(b + SCRATCH_FIXED, h->fl, h->Nspect);

	while (done < h->headersize) {
		ssize_t n = pwrite(fd, b + done, h->headersize - done, (off_t) done);

		if (n < 0 && errno == EINTR) continue;
		if (n <= 0) {
			free(b);
			return Fail(rh, RH_E_DATA, who, "Unable to write the header of %s (%s)", path, RH_STRERROR(errno));
		}
		done += (size_t) n;
	}
	free(b);
	return RH_OK;
}

bool_t scratchHeaderSetCount(int fd, uint64_t count)
{
	ssize_t n;

	do {
		n = pwrite(fd, &count, sizeof count, 48);
	} while (n < 0 && errno == EINTR);
	return n == (ssize_t) sizeof count;
}

rh_status scratchHeaderRead(RHState *rh, const char *who, int fd, const char *path, ScratchHeader *h)
{
	uint8_t     fixed[SCRATCH_FIXED];
	ssize_t     n;
	struct stat st;
	size_t      want;

	memset(h, 0, sizeof(*h));
	do {
		n = pread(fd, fixed, sizeof(fixed), 0);
	} while (n < 0 && errno == EINTR);
	if (n != (ssize_t) sizeof(fixed) || memcmp(fixed, SCRATCH_MAGIC, sizeof(SCRATCH_MAGIC)) != 0)
		return Fail(rh, RH_E_DATA, who,
					"%s is not a scratch file of this version of RH (it has no header \"%s\"): it is a file of a run"
					" with a keyword file, or of an older version. Do not reuse it",
					path, SCRATCH_MAGIC);
	h->version = get32(fixed, 16);
	h->kind    = get32(fixed, 20);
	h->bom     = get32(fixed, 24);
	if (h->bom != SCRATCH_BOM)
		return Fail(rh, RH_E_DATA, who,
					"%s was written on a machine of another byte order (byte-order mark 0x%08x, this one 0x%08x)", path,
					h->bom, SCRATCH_BOM);
	if (h->version != SCRATCH_VERSION)
		return Fail(rh, RH_E_DATA, who, "%s has header version %u, this version of RH reads version %d", path, h->version,
					SCRATCH_VERSION);
	h->valuesize       = get32(fixed, 28);
	h->etaexp          = (int32_t) get32(fixed, 32);
	h->headersize      = get32(fixed, 36);
	h->recsize         = get64(fixed, 40);
	h->reccount        = get64(fixed, 48);
	h->Nrays           = (int32_t) get32(fixed, 56);
	h->moving          = (int32_t) get32(fixed, 60);
	h->Stokes          = (int32_t) get32(fixed, 64);
	h->magneto_optical = (int32_t) get32(fixed, 68);
	h->Nspect          = get32(fixed, 72);
	h->Nspace          = get32(fixed, 76);
	memcpy(h->atmosphere, fixed + 80, SCRATCH_HASH);
	memcpy(h->grid, fixed + 112, SCRATCH_HASH);
	memcpy(h->model, fixed + 144, SCRATCH_HASH);
	memcpy(h->options, fixed + 176, SCRATCH_HASH);
	memcpy(h->key, fixed + 208, SCRATCH_HASH);

	if (h->Nspect > (uint32_t) (1 << 28))
		return Fail(rh, RH_E_DATA, who, "The header of %s is damaged: %u wavelengths", path, h->Nspect);
	want = scratchHeaderSize((int) h->Nspect);
	if (h->headersize != want || fstat(fd, &st) != 0 || (size_t) st.st_size < want)
		return Fail(rh, RH_E_DATA, who, "The header of %s is damaged: header size %u for %u wavelengths, file of %lld bytes",
					path, h->headersize, h->Nspect, (fstat(fd, &st) == 0) ? (long long) st.st_size : -1LL);
	if (h->Nspect > 0) {
		h->fl = (uint8_t *) mallocOrAbort(h->Nspect);
		do {
			n = pread(fd, h->fl, h->Nspect, SCRATCH_FIXED);
		} while (n < 0 && errno == EINTR);
		if (n != (ssize_t) h->Nspect) {
			scratchHeaderFree(h);
			return Fail(rh, RH_E_DATA, who, "Unable to read the flags of the wavelengths from the header of %s", path);
		}
	}
	return RH_OK;
}
/* ------- end ---------------------------- scratchHeader.c --------- */

/* ------- begin -------------------------- scratchHash.c ----------- */

bool_t scratchHashFile(const char *path, uint8_t out[SCRATCH_HASH], bool_t *unhashed)
{
	SHA256_CTX  c;
	struct stat st;
	FILE       *fp;
	uint8_t     buf[65536];
	size_t      n;

	*unhashed = FALSE;
	sha256_init(&c);
	if ((fp = fopen(path, "rb")) == NULL) return FALSE;
	if (fstat(fileno(fp), &st) != 0) {
		fclose(fp);
		return FALSE;
	}
	if ((long long) st.st_size > SCRATCH_HASH_LIMIT) {
		long long size = (long long) st.st_size;

		sha256_update(&c, (const BYTE *) path, strlen(path));
		sha256_update(&c, (const BYTE *) &size, sizeof(size));
		*unhashed = TRUE;
	} else {
		while ((n = fread(buf, 1, sizeof buf, fp)) > 0) sha256_update(&c, buf, n);
	}
	fclose(fp);
	sha256_final(&c, out);
	return TRUE;
}

/* --- sha256_update of the vendored file counts its length in a 32-bit
	   WORD and does not end for 4 GiB or more: feed it at most 1 GiB at
	   a time -- --------------------------------------------------- */

static void feed(SHA256_CTX *c, const void *data, size_t n)
{
	const BYTE *p = (const BYTE *) data;

	while (n > 0) {
		size_t chunk = (n < ((size_t) 1 << 30)) ? n : ((size_t) 1 << 30);

		sha256_update(c, p, chunk);
		p += chunk;
		n -= chunk;
	}
}

void scratchHashCacheFree(ScratchHashCache *cache)
{
	int n;

	for (n = 0; n < cache->N; n++) free(cache->path[n]);
	free(cache->path);
	free(cache->digest);
	free(cache->tag);
	memset(cache, 0, sizeof(*cache));
}

/* --- The hash of a named input file, once per cache: 'f' its bytes,
	   'u' its path and size (above the limit), 'a' cannot be opened;
	   'n' no name (not cached) -- --------------------------------- */

static char fileDigest(ScratchHashCache *cache, const char *path, uint8_t d[SCRATCH_HASH])
{
	bool_t unhashed;
	char   tag;
	int    n;

	if (path == NULL || path[0] == '\0') return 'n';
	if (cache != NULL)
		for (n = 0; n < cache->N; n++)
			if (strcmp(cache->path[n], path) == 0) {
				memcpy(d, cache->digest[n], SCRATCH_HASH);
				return cache->tag[n];
			}
	if (!scratchHashFile(path, d, &unhashed))
		tag = 'a';
	else
		tag = unhashed ? 'u' : 'f';
	if (cache != NULL) {
		if (cache->N == cache->Nalloc) {
			cache->Nalloc = cache->Nalloc ? 2 * cache->Nalloc : 16;
			cache->path   = (char **) reallocOrAbort(cache->path, (size_t) cache->Nalloc * sizeof(char *));
			cache->digest = (uint8_t(*)[32]) reallocOrAbort(cache->digest, (size_t) cache->Nalloc * 32);
			cache->tag    = (char *) reallocOrAbort(cache->tag, (size_t) cache->Nalloc);
		}
		cache->path[cache->N] = (char *) mallocOrAbort(strlen(path) + 1);
		strcpy(cache->path[cache->N], path);
		memcpy(cache->digest[cache->N], d, SCRATCH_HASH);
		cache->tag[cache->N++] = tag;
	}
	return tag;
}

char scratchInputDigest(ScratchHashCache *cache, const char *path, uint8_t d[SCRATCH_HASH])
{
	return fileDigest(cache, path, d);
}

static void hashNamedFile(SHA256_CTX *c, ScratchHashCache *cache, ScratchHeader *h, const char *path)
{
	uint8_t d[SCRATCH_HASH];
	char    tag = fileDigest(cache, path, d);

	/* --- A file that is not named or cannot be opened leaves a tag,
		   not a hash: the background fails where it needs the file. The
		   first one that is named and cannot be read is kept for the
		   message of a reuse -- ------------------------------------ */

	if (tag == 'a' && h->unreadable[0] == '\0') snprintf(h->unreadable, sizeof h->unreadable, "%s", path);
	sha256_update(c, (const BYTE *) &tag, 1);
	if (tag == 'f' || tag == 'u') sha256_update(c, d, SCRATCH_HASH);
}
/* ------- end ---------------------------- scratchHash.c ----------- */

/* ------- begin -------------------------- scratchProvenance.c ---- */

static void hashDoubles(SHA256_CTX *c, const double *v, size_t n)
{
	if (v != NULL) feed(c, v, n * sizeof(double));
}

static void hashText(SHA256_CTX *c, const char *name, double value)
{
	char text[96];
	int  n = snprintf(text, sizeof text, "%s=%.17g\n", name, value);

	sha256_update(c, (const BYTE *) text, (size_t) n);
}

/* --- What the key stands for. The atmosphere as read, the field, the
	   directions of the rays when polarized and the velocities along
	   them when moving; the wavelength grid; the bytes of every file the
	   background reads (abundances, fudge, Kurucz lists, atoms, molecules
	   and their line lists, the NON_ICE file, the tables) and whether
	   each atom and molecule is active or passive (the species selection
	   of a TOML run is not in the files); the options that change the
	   records. NOT in the key: the hydrogen populations when H_LTE is
	   off (they change with the solution, and the background of a run
	   that iterates them is recomputed; a reuse takes the file as it is),
	   the grid coordinates (not read by the background), the weights of
	   the rays, the value size and the layout ints (compared on their
	   own) -- ----------------------------------------------------- */

rh_status scratchBackgroundProvenance(RHState *rh, const char *who, ScratchHeader *h, ScratchHashCache *cache)
{
	SHA256_CTX        c;
	const RHAtmos    *a  = rh->atmos;
	const Options    *op = rh->options;
	const ModelFiles *mf = &rh->model->files;
	int               k, mu, n;

	(void) who;
	h->unreadable[0]   = '\0';
	h->Nrays           = rh->model->rays.Nrays;
	h->moving          = rh->atmos->moving ? 1 : 0;
	h->Stokes          = rh->atmos->Stokes ? 1 : 0;
	h->magneto_optical = op->input.magneto_optical ? 1 : 0;
	h->Nspace          = (uint32_t) a->Nspace;

	/* --- The atmosphere: as read (the core hashed it when it was read),
		   then what the solves do not change and the background reads
		   but that is not in the first hash: the field, and the Doppler
		   shifts of the velocity along every ray -- --------------- */

	sha256_init(&c);
	sha256_update(&c, a->asread_sha256, sizeof a->asread_sha256);
	if (a->Stokes) {
		hashDoubles(&c, a->B, a->Nspace);
		hashDoubles(&c, a->gamma_B, a->Nspace);
		hashDoubles(&c, a->chi_B, a->Nspace);
	}
	if (a->Stokes) { /* the Zeeman terms depend on the direction of the ray */
		const Rays *r = &rh->model->rays;

		sha256_update(&c, (const BYTE *) &r->Nrays, sizeof r->Nrays);
		hashDoubles(&c, r->mux, (size_t) r->Nrays);
		hashDoubles(&c, r->muy, (size_t) r->Nrays);
		hashDoubles(&c, r->muz, (size_t) r->Nrays);
	}
	if (a->moving && rh->ops != NULL && rh->ops->vproject != NULL) {
		for (mu = 0; mu < rh->model->rays.Nrays; mu++)
			for (k = 0; k < a->Nspace; k++) {
				double v = rh->ops->vproject(rh, k, mu);

				sha256_update(&c, (const BYTE *) &v, sizeof v);
			}
	}
	sha256_final(&c, h->atmosphere);

	/* --- The wavelength grid, as doubles -- --------------------------- */

	sha256_init(&c);
	{
		int Nspect = rh->model->spectrum.Nspect;

		sha256_update(&c, (const BYTE *) &Nspect, sizeof Nspect);
		hashDoubles(&c, rh->model->spectrum.lambda, (size_t) Nspect);
	}
	sha256_final(&c, h->grid);

	/* --- The files the background reads, by their bytes: the atom and
		   molecule files and their line lists (hydrogen, the passive
		   atoms for the opacities, the active ones for the levels they
		   share), the abundances, the fudge table, the Kurucz line
		   lists, the tables (H- bound-free, Gaunt factors, partition
		   functions, the Barklem tables) and the NON_ICE file -- ---- */

	sha256_init(&c);
	hashNamedFile(&c, cache, h, mf->abund.file.path);
	hashNamedFile(&c, cache, h, mf->fudge.file.path);
	for (n = 0; n < mf->kurucz.Nfile; n++) hashNamedFile(&c, cache, h, mf->kurucz.file[n].path);
	/* (the lists of the options: what the files parsed is freed when the species are built) */
	for (n = 0; n < op->atoms.count; n++) {
		char act = op->atoms.entry[n].active ? 'A' : 'P';

		sha256_update(&c, (const BYTE *) &act, 1);
		hashNamedFile(&c, cache, h, op->atoms.entry[n].file);
	}
	for (n = 0; n < op->molecules.count; n++) {
		char act = op->molecules.entry[n].active ? 'A' : 'P';

		sha256_update(&c, (const BYTE *) &act, 1);
		hashNamedFile(&c, cache, h, op->molecules.entry[n].file);
	}
	sha256_update(&c, mf->species.lists_sha256, sizeof mf->species.lists_sha256);
	if (op->input.NonICE && mf->species.nonIceFile.bytes != NULL)
		feed(&c, mf->species.nonIceFile.bytes, mf->species.nonIceFile.size);
	if (rh->tables != NULL) {
		for (n = 0; n < 3; n++) hashNamedFile(&c, cache, h, rh->tables->barklem[n].file.path);
		hashNamedFile(&c, cache, h, rh->tables->hminus_bf.file.path);
		hashNamedFile(&c, cache, h, rh->tables->gaunt_ff.file.path);
		hashNamedFile(&c, cache, h, rh->tables->pf.file.path);
	}
	sha256_final(&c, h->model);

	/* --- The options that change the records. Not the value size
		   (BACKGROUND_DOUBLE: a file of the other size is read as it
		   is) nor the layout ints, which are compared on their own -- */

	sha256_init(&c);
	hashText(&c, "allow_passive_bb", op->input.allow_passive_bb);
	hashText(&c, "rlkscatter", op->input.rlkscatter);
	hashText(&c, "backgr_pol", op->input.backgr_pol);
	hashText(&c, "NonICE", op->input.NonICE);
	hashText(&c, "solve_ne", op->input.solve_ne);
	hashText(&c, "RLK_explicit", op->input.RLK_explicit);
	hashText(&c, "metallicity", op->input.metallicity);
	hashText(&c, "vmicro_char", rh->model->vmicro_char);
	hashText(&c, "H_LTE", a->H_LTE);
	hashText(&c, "hydrostatic", rh->model->hydrostatic);
	hashText(&c, "accelerate_mols", op->input.accelerate_mols);
	sha256_final(&c, h->options);

	sha256_init(&c);
	sha256_update(&c, h->atmosphere, SCRATCH_HASH);
	sha256_update(&c, h->grid, SCRATCH_HASH);
	sha256_update(&c, h->model, SCRATCH_HASH);
	sha256_update(&c, h->options, SCRATCH_HASH);
	sha256_final(&c, h->key);
	return RH_OK;
}
/* ------- end ---------------------------- scratchProvenance.c ---- */

/* ------- begin -------------------------- scratchBackgroundCheck.c - */

static void addDiff(char *diff, size_t size, const char *what)
{
	size_t len = strlen(diff);

	snprintf(diff + len, size - len, "%s%s", len ? "; " : "", what);
}

rh_status scratchBackgroundCheck(RHState *rh, const char *who, const char *path, const ScratchHeader *f, const ScratchHeader *r,
								 bool_t for_ray)
{
	char   diff[1024], one[256];
	bool_t angle;

	if (f->kind != SCRATCH_BACKGROUND)
		return Fail(rh, RH_E_DATA, who, "%s is a scratch file of kind %u, not a background file. Do not reuse it", path,
					f->kind);
	if (f->reccount == 0)
		return Fail(rh, RH_E_DATA, who,
					"%s has a record count of 0 in its header: the run that wrote it did not finish it (it stopped or"
					" crashed). Do not reuse it; redo the run that wrote it without reuse",
					path);
	if (f->valuesize != 4 && f->valuesize != 8)
		return Fail(rh, RH_E_DATA, who, "%s has %u bytes per value in its header (4 or 8 are known)", path, f->valuesize);
	if (f->recsize != (uint64_t) f->Nspace * f->valuesize)
		return Fail(rh, RH_E_DATA, who,
					"The header of %s is damaged: records of %llu bytes for %u points of %u bytes", path,
					(unsigned long long) f->recsize, f->Nspace, f->valuesize);

	diff[0] = '\0';
	if (f->Nspace != r->Nspace) {
		snprintf(one, sizeof one, "points per record: the file has %u, this run %u", f->Nspace, r->Nspace);
		addDiff(diff, sizeof diff, one);
	}
	if (f->Nspect != r->Nspect) {
		snprintf(one, sizeof one, "wavelengths: the file has %u, this run %u", f->Nspect, r->Nspect);
		addDiff(diff, sizeof diff, one);
	}
	angle = (f->moving || f->Stokes) && (r->moving || r->Stokes);
	if (f->moving != r->moving) {
		snprintf(one, sizeof one, "moving: the file has %d, this run %d", f->moving, r->moving);
		addDiff(diff, sizeof diff, one);
	}
	if (f->Stokes != r->Stokes) {
		snprintf(one, sizeof one, "Stokes (polarized atmosphere): the file has %d, this run %d", f->Stokes, r->Stokes);
		addDiff(diff, sizeof diff, one);
	}
	if (angle && f->Nrays != r->Nrays) {
		snprintf(one, sizeof one, "Nrays: the file has %d, this run %d", f->Nrays, r->Nrays);
		addDiff(diff, sizeof diff, one);
	}
	if ((f->Stokes || r->Stokes) && f->magneto_optical != r->magneto_optical) {
		snprintf(one, sizeof one, "magneto_optical: the file has %d, this run %d", f->magneto_optical, r->magneto_optical);
		addDiff(diff, sizeof diff, one);
	}
	if (memcmp(f->grid, r->grid, SCRATCH_HASH) != 0) addDiff(diff, sizeof diff, "the wavelength grid");
	if (memcmp(f->atmosphere, r->atmosphere, SCRATCH_HASH) != 0) addDiff(diff, sizeof diff, "the atmosphere");
	if (memcmp(f->model, r->model, SCRATCH_HASH) != 0 && r->unreadable[0] != '\0')
		return Fail(rh, RH_E_DATA, who,
					"cannot read %s, which went into the key of the background file %s: the file is missing or unreadable"
					" here, so the background file cannot be checked against it. Do not reuse it (or restore the file)",
					r->unreadable, path);
	if (memcmp(f->model, r->model, SCRATCH_HASH) != 0)
		addDiff(diff, sizeof diff, "the atom, molecule, abundance, Kurucz or table files");
	if (memcmp(f->options, r->options, SCRATCH_HASH) != 0) addDiff(diff, sizeof diff, "options that change the background");
	if (diff[0] != '\0')
		return Fail(rh, RH_E_DATA, who,
					"%s does not fit this run: it was made by a run that differs in %s. Do not reuse it%s", path, diff,
					for_ray ? " (ray mode reads the background file of the main run: run the main run again)" : "");
	return RH_OK;
}
/* ------- end ---------------------------- scratchBackgroundCheck.c - */
