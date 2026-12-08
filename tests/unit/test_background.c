/* ------- file: -------------------------- test_background.c ------

	   The background opacity file (readj.c: writeBackground,
	   readBackground; brs_xdr.c: writeBRS, readBRS), single precision
	   since M-1/M-7:

	   -- a round trip of unpolarized and polarized (magneto-optical)
		  blocks through the float file: every opacity comes back as its
		  float rounding, every emissivity (stored times 2^BACKGR_ETA_EXP)
		  as the float rounding of the scaled value, also far below the
		  smallest float (1e-60); the file holds 4 bytes per value;
	   -- a file in the old format (double, unscaled) reads back exactly;
	   -- an emissivity beyond the range of the file returns
		  RH_E_NUMERIC (and frees the conversion buffer);
	   -- brs.out round trip: the format ints are written and read back;
		  a brs.out without them (older versions) means double, scale 1;
		  an unknown format returns RH_E_DATA.
	   --                                              -------------- */

#include <fcntl.h>
#include <float.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include "rh.h"
#include "atom.h"
#include "atmos.h"
#include "spectrum.h"
#include "background.h"
#include "inputs.h"
#include "error.h"
#include "check.h"
#include "state.h"

#define NSPACE 7
#define NSPECT 3

/* --- Value i of a record: log-uniform between lo and hi, sign
	   alternating if signed --                         -------------- */

static double value(int i, int rec, double lo, double hi, bool_t sgn)
{
	double f = fmod(0.618033988749895 * (i + 13 * rec + 1), 1.0);
	double v = lo * pow(hi / lo, f);

	return (sgn && (i + rec) % 2) ? -v : v;
}

static double chi[NSPECT][4 * NSPACE], eta[NSPECT][4 * NSPACE],
	sca[NSPECT][NSPACE], chip[NSPECT][3 * NSPACE];

static void setup(void)
{
	int nspect, k, rec = 0;

	rh->atmos.Nspace     = NSPACE;
	rh->model.rays.Nrays = 1;
	rh->atmos.moving = rh->atmos.Stokes = FALSE;
	strcpy(rh->atmos.ID, "test_background");
	rh->model.spectrum.Nspect       = NSPECT;
	rh->model.input.magneto_optical = TRUE;
	rh->model.input.StokesMode      = FULL_STOKES;

	rh->solver.background.backgrflags                = calloc(NSPECT, sizeof(flags));
	rh->solver.background.backgrrecno                = calloc(NSPECT, sizeof(int));
	rh->model.spectrum.as                            = calloc(NSPECT, sizeof(ActiveSet));
	rh->solver.opacity.buf                           = calloc(NSPECT, sizeof(ActiveBuffers));
	rh->solver.background.backgrflags[1].ispolarized = TRUE;
	for (nspect = 0; nspect < NSPECT; nspect++) {
		rh->solver.background.backgrrecno[nspect] = rec;
		rec += backgroundRecords(rh, nspect);
		rh->solver.opacity.buf[nspect].chi_c  = calloc(4 * NSPACE, sizeof(double));
		rh->solver.opacity.buf[nspect].eta_c  = calloc(4 * NSPACE, sizeof(double));
		rh->solver.opacity.buf[nspect].sca_c  = calloc(NSPACE, sizeof(double));
		rh->solver.opacity.buf[nspect].chip_c = calloc(3 * NSPACE, sizeof(double));
		for (k = 0; k < 4 * NSPACE; k++) {
			chi[nspect][k] = value(k, nspect, 1.0e-20, 1.0e5, k >= NSPACE);
			eta[nspect][k] = value(k, nspect + 7, 1.0e-60, 1.0e2, k >= NSPACE);
		}
		for (k = 0; k < NSPACE; k++) sca[nspect][k] = value(k, nspect + 3, 1.0e-25, 1.0, FALSE);
		for (k = 0; k < 3 * NSPACE; k++) chip[nspect][k] = value(k, nspect + 5, 1.0e-20, 1.0e3, TRUE);
	}
}

static int open_file(const char *name)
{
	return open(name, O_RDWR | O_CREAT | O_TRUNC, 0644);
}

/* --- The file store over a new file of the given format, replacing
	   the one before -- ---------------------------------------- */

static void use_file(const char *name, int bytes, int etaexp)
{
	RHStore *store;

	storeDestroy(&rh->solver.background.store);
	store = fileStoreFromFd(rh, open_file(name));
	store->ops->set_format(store, bytes, etaexp);
	rh->solver.background.store = store;
}

/* --- The memory store, in the format given, empty -- ------------- */

static void use_memory_table(int bytes, int etaexp, int Nrecmax)
{
	RHStore *store;

	storeDestroy(&rh->solver.background.store);
	store = memoryStoreCreate();
	store->ops->set_format(store, bytes, etaexp);
	CHECK_OK(store->ops->begin_write(rh, store, "", Nrecmax));
	rh->solver.background.store = store;
}

static void use_memory(int bytes, int etaexp)
{
	use_memory_table(bytes, etaexp, 12 * NSPECT);
}

static void write_all(void)
{
	int Nwrite;

	for (int nspect = 0; nspect < NSPECT; nspect++)
		CHECK_OK(writeBackground(rh, nspect, 0, FALSE, chi[nspect], eta[nspect], sca[nspect],
								 chip[nspect], &Nwrite));
}

/* --- What the file should give back: the value itself (double file)
	   or the float rounding of value * scale, divided by scale -- --- */

static double expect(double v, int exp2)
{
	if (rh->solver.background.store->bytes == sizeof(double)) return v;
	return (double) (float) ldexp(v, exp2) / ldexp(1.0, exp2);
}

static void check_read_back(const char *what)
{
	int nspect, k, Nrec, e = rh->solver.background.store->etaexp;

	for (nspect = 0; nspect < NSPECT; nspect++) {
		ActiveBuffers *ab = &rh->solver.opacity.buf[nspect];

		memset(ab->chi_c, 0, 4 * NSPACE * sizeof(double));
		memset(ab->eta_c, 0, 4 * NSPACE * sizeof(double));
		memset(ab->sca_c, 0, NSPACE * sizeof(double));
		memset(ab->chip_c, 0, 3 * NSPACE * sizeof(double));
		CHECK_OK(readBackground(rh, nspect, 0, FALSE));

		Nrec = rh->solver.background.backgrflags[nspect].ispolarized ? 4 : 1;
		for (k = 0; k < Nrec * NSPACE; k++) {
			CHECK(ab->chi_c[k] == expect(chi[nspect][k], 0),
				  "%s: chi_c[%d] of wavelength %d: %.9g, want %.9g", what, k, nspect,
				  ab->chi_c[k], expect(chi[nspect][k], 0));
			CHECK(ab->eta_c[k] == expect(eta[nspect][k], e),
				  "%s: eta_c[%d] of wavelength %d: %.9g, want %.9g", what, k, nspect,
				  ab->eta_c[k], expect(eta[nspect][k], e));
			CHECK_CLOSE(ab->eta_c[k], eta[nspect][k], 0x1p-24, 0.0,
						"%s: eta_c[%d], wavelength %d", what, k, nspect);
		}
		for (k = 0; k < NSPACE; k++)
			CHECK(ab->sca_c[k] == expect(sca[nspect][k], 0),
				  "%s: sca_c[%d] of wavelength %d", what, k, nspect);
		if (Nrec == 4)
			for (k = 0; k < 3 * NSPACE; k++)
				CHECK(ab->chip_c[k] == expect(chip[nspect][k], 0),
					  "%s: chip_c[%d] of wavelength %d", what, k, nspect);
	}
}

static rh_status write_huge_eta(void)
{
	int       Nwrite;
	double    keep = eta[0][2];
	rh_status status;

	eta[0][2] = 1.0e10; /* times 2^100: beyond FLT_MAX */
	status    = writeBackground(rh, 0, 0, FALSE, chi[0], eta[0], sca[0], chip[0], &Nwrite);
	eta[0][2] = keep;
	return status;
}

static void free_brs(void)
{
	/* --- readBRS allocates these anew --          -------------- */

	free(rh->solver.background.backgrflags);
	free(rh->solver.background.backgrrecno);
	rh->solver.background.backgrflags = NULL;
	rh->solver.background.backgrrecno = NULL;
}

/* The end of a brs.out whose record table was cut: nextra zero record
   numbers, then the two format ints of M-1 (4 bytes, emissivity scale) */

static void append_table_end(int nextra)
{
	FILE *fp = fopen("brs.out", "ab");
	int   n;

	for (n = 0; n < 4 * nextra; n++) fputc(0, fp);
	fputc(0, fp), fputc(0, fp), fputc(0, fp), fputc(4, fp);
	fputc(0, fp), fputc(0, fp), fputc(0, fp), fputc(BACKGR_ETA_EXP, fp);
	fclose(fp);
}

static rh_status read_bad_brs(void)
{
	free_brs();
	return readBRS(rh, "readBRS", "background.dat");
}

int main(void)
{
	char        dir[] = "/tmp/rh_test_background.XXXXXX";
	struct stat st;
	int         Nrec = 0, nspect, n;
	FILE       *fp;
	long        size;

	rh->commandline.logfile = stderr;
	if (!mkdtemp(dir) || chdir(dir)) {
		perror("test_background: temporary directory");
		return 1;
	}
	setup();
	for (nspect = 0; nspect < NSPECT; nspect++) Nrec += backgroundRecords(rh, nspect);

	/* --- Single-precision file, emissivities scaled -- ------------ */

	use_file("background.dat", sizeof(float), BACKGR_ETA_EXP);
	write_all();
	check_read_back("float file");
	fstat(fileStoreFd(rh->solver.background.store), &st);
	CHECK(st.st_size == (off_t) Nrec * NSPACE * 4, "float file has %lld bytes, want %d",
		  (long long) st.st_size, Nrec * NSPACE * 4);

	/* --- The emissivities below the smallest float come back nonzero,
		   to float precision (checked above) --         -------------- */

	{
		int below = 0, zero = 0;

		for (nspect = 0; nspect < NSPECT; nspect++) {
			int Nread = (rh->solver.background.backgrflags[nspect].ispolarized ? 4 : 1) * NSPACE;

			for (int k = 0; k < Nread; k++)
				if (fabs(eta[nspect][k]) < FLT_MIN) {
					below++;
					if (rh->solver.opacity.buf[nspect].eta_c[k] == 0.0) zero++;
				}
		}
		CHECK(below >= 5 && zero == 0, "%d emissivities below FLT_MIN, %d read back as 0",
			  below, zero);
	}

	/* --- Old (double) file --                           -------------- */

	use_file("background_double.dat", sizeof(double), 0);
	write_all();
	check_read_back("double file");
	fstat(fileStoreFd(rh->solver.background.store), &st);
	CHECK(st.st_size == (off_t) Nrec * NSPACE * 8, "double file has %lld bytes",
		  (long long) st.st_size);

	/* --- The memory store (Q-75 a2) gives back the same numbers: the
		   conversion is the core's, the store holds the bytes -- ---- */

	use_memory(sizeof(float), BACKGR_ETA_EXP);
	write_all();
	check_read_back("float memory store");
	use_memory(sizeof(double), 0);
	write_all();
	check_read_back("double memory store");

	/* --- Records never put: a read fails like a short file -- ----- */

	use_memory(sizeof(float), BACKGR_ETA_EXP);
	CHECK(readBackground(rh, 1, 0, FALSE) == RH_E_DATA && Failed(rh) && rh->error.code == RH_E_DATA &&
			  rh->error.routine && !strcmp(rh->error.routine, "readBackground"),
		  "%s", "a read of records never put did not fail with RH_E_DATA in readBackground");
	ClearError(rh);
	use_memory(sizeof(float), BACKGR_ETA_EXP);
	CHECK(write_huge_eta() == RH_E_NUMERIC && Failed(rh) && rh->error.code == RH_E_NUMERIC,
		  "%s", "an emissivity of 1e10 was written to the memory store without RH_E_NUMERIC");
	ClearError(rh);

	/* --- A put beyond the table of the memory store: its own message,
		   not "Error writing file" -- ------------------------------- */

	{
		int Nwrite;

		use_memory_table(sizeof(float), BACKGR_ETA_EXP, 2);
		CHECK(writeBackground(rh, 0, 0, FALSE, chi[0], eta[0], sca[0], chip[0], &Nwrite) == RH_E_DATA &&
				  rh->error.routine && !strcmp(rh->error.routine, "writeBackground") && rh->error.message &&
				  strstr(rh->error.message, "Background store full: records") != NULL,
			  "a put beyond the table of the memory store: %s",
			  rh->error.message ? rh->error.message : "(no error)");
		ClearError(rh);
	}

	/* --- Emissivity beyond the range of the float file -- -------- */

	use_file("background.dat", sizeof(float), BACKGR_ETA_EXP);
	CHECK(write_huge_eta() == RH_E_NUMERIC && Failed(rh) && rh->error.code == RH_E_NUMERIC,
		  "%s", "an emissivity of 1e10 was written without RH_E_NUMERIC");
	ClearError(rh);

	/* --- brs.out: the format ints round trip --        -------------- */

	CHECK_OK(writeBRS(rh));
	rh->solver.background.store->bytes = rh->solver.background.store->etaexp = -1;
	free_brs();
	CHECK_OK(readBRS(rh, "readBRS", "background.dat"));
	CHECK(rh->solver.background.store->bytes == sizeof(float) && rh->solver.background.store->etaexp == BACKGR_ETA_EXP,
		  "brs.out read back as %d bytes, scale 2^%d", rh->solver.background.store->bytes,
		  rh->solver.background.store->etaexp);
	CHECK(rh->solver.background.backgrrecno[1] == backgroundRecords(rh, 0), "record of wavelength 1: %d",
		  rh->solver.background.backgrrecno[1]);

	/* --- A brs.out of an older version, without the ints: double -- */

	fp = fopen("brs.out", "r+");
	fseek(fp, 0, SEEK_END);
	size = ftell(fp);
	fclose(fp);
	CHECK(truncate("brs.out", size - 8) == 0, "%s", "truncate brs.out");
	rh->solver.background.store->bytes = rh->solver.background.store->etaexp = -1;
	free_brs();
	CHECK_OK(readBRS(rh, "readBRS", "background.dat"));
	CHECK(rh->solver.background.store->bytes == sizeof(double) && rh->solver.background.store->etaexp == 0,
		  "old brs.out read as %d bytes, scale 2^%d", rh->solver.background.store->bytes,
		  rh->solver.background.store->etaexp);

	/* --- An unknown format returns RH_E_DATA --       -------------- */

	rh->solver.background.store->bytes  = 5;
	rh->solver.background.store->etaexp = 0;
	CHECK_OK(writeBRS(rh));
	CHECK(read_bad_brs() == RH_E_DATA && Failed(rh) && rh->error.code == RH_E_DATA,
		  "%s", "brs.out with 5 bytes per value was accepted");
	CHECK(rh->error.routine && !strcmp(rh->error.routine, "xdr_BRS"), "routine %s",
		  rh->error.routine);
	ClearError(rh);

	/* --- A brs.out of another layout (B-111): the table of this run
		   has one entry per wavelength, the file's has more or fewer --- */

	rh->solver.background.store->bytes  = sizeof(float);
	rh->solver.background.store->etaexp = BACKGR_ETA_EXP;
	CHECK_OK(writeBRS(rh));
	CHECK(truncate("brs.out", size - 8) == 0, "%s", "truncate brs.out");
	append_table_end(1);
	CHECK(read_bad_brs() == RH_E_DATA && Failed(rh) && rh->error.code == RH_E_DATA,
		  "%s", "brs.out with an extra record number was accepted");
	CHECK(rh->error.routine && !strcmp(rh->error.routine, "readBRS") && rh->error.message &&
			  strstr(rh->error.message, "do not fit this run") && strstr(rh->error.message, "background.dat") &&
			  strstr(rh->error.message, "holds 4 record numbers"),
		  "message %s", rh->error.message ? rh->error.message : "(none)");
	ClearError(rh);
	CHECK(truncate("brs.out", size - 12) == 0, "%s", "truncate brs.out");
	append_table_end(0);
	CHECK(read_bad_brs() == RH_E_DATA && rh->error.message && strstr(rh->error.message, "holds 2 record numbers"),
		  "message %s", rh->error.message ? rh->error.message : "(none)");
	ClearError(rh);

	/* --- A file of before M-1 (no format ints) with an extra record
		   number is counted as that format -- ---------------------- */

	CHECK(truncate("brs.out", size - 12) == 0, "%s", "truncate brs.out");
	fp = fopen("brs.out", "ab");
	for (n = 0; n < 8; n++) fputc(0, fp);
	fclose(fp);
	CHECK(read_bad_brs() == RH_E_DATA && rh->error.message && strstr(rh->error.message, "holds 4 record numbers"),
		  "message %s", rh->error.message ? rh->error.message : "(none)");
	ClearError(rh);

	/* --- A truncated brs.out, ending inside the flags: too short,
		   not a negative count -- ------------------------------------ */

	CHECK(truncate("brs.out", size - 32) == 0, "%s", "truncate brs.out");
	CHECK(read_bad_brs() == RH_E_DATA && rh->error.message && strstr(rh->error.message, "too short") &&
			  !strstr(rh->error.message, "holds"),
		  "message %s", rh->error.message ? rh->error.message : "(none)");
	ClearError(rh);

	storeDestroy(&rh->solver.background.store);
	free_brs();
	for (nspect = 0; nspect < NSPECT; nspect++) {
		free(rh->solver.opacity.buf[nspect].chi_c);
		free(rh->solver.opacity.buf[nspect].eta_c);
		free(rh->solver.opacity.buf[nspect].sca_c);
		free(rh->solver.opacity.buf[nspect].chip_c);
	}
	free(rh->model.spectrum.as);
	free(rh->solver.opacity.buf);
	rh->solver.opacity.buf = NULL;
	unlink("background.dat");
	unlink("background_double.dat");
	unlink("brs.out");
	if (chdir("/") == 0) rmdir(dir);

	return check_summary("test_background");
}
