/* ------- file: -------------------------- test_blockstore.c -------

	   The block store of the PRD weights (store.h, Q-76 b): the file
	   flavour (rh_io) and the memory flavour (the core) behind the same
	   interface, on NSPACE locations and two subordinate lines with
	   blocks of different sizes (large enough that the file flavour
	   needs several windows of its 2 MB):

	   -- ranges of locations written by several threads at once (one
		  cursor each; the ranges do not overlap), flushed by
		  close_range, then read back through cursors, by threads
		  again, block for block;
	   -- the file has the layout of the file of before the interface:
		  subordinate lines one after the other, blocks of the locations
		  in order, floats, byte for byte (read with pread);
	   -- reading a block that was never written fails (memory), and a
		  file cut short fails with the text of before (file);
	   -- reset empties it (the file is made again, truncated, by begin;
		  the memory blocks are gone), and begun is the core's flag;
	   -- close frees; two file stores keep their own descriptors;
	   -- rhAttachStores gives the state the factory of the file
		  flavour.

	   Run under the thread sanitizer when it builds (the threads),
	   else under ASan.
	   --                                              -------------- */

#include <fcntl.h>
#include <pthread.h>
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
#include "scratchfile.h"

#define NSPACE  37
#define NSUB    2
#define NTHREAD 4

static long sizeOf(int sub, int k)
{
	return 20000 + 1500L * k + 7000L * sub; /* floats: 80 kB to 180 kB a block */
}

static prdw_t value(int sub, int k, long i)
{
	return (prdw_t) (sub * 1000 + k) + (prdw_t) (i % 977) * 0.5f;
}

typedef struct {
	RHBlockStore *st;
	int           sub, kbeg, kend;
	bool_t        write, ok;
} Job;

static void *worker(void *arg)
{
	Job          *job   = (Job *) arg;
	RHBlockRange *range = NULL;

	job->ok = FALSE;
	if (job->st->ops->open_range(rh, job->st, job->sub, job->kbeg, job->kend, job->write, &range) != RH_OK)
		return NULL;
	for (int k = job->kbeg; k < job->kend; k++) {
		prdw_t *b;

		if (job->st->ops->block(rh, range, k, "test", &b) != RH_OK) {
			job->st->ops->close_range(rh, &range, "test", FALSE);
			return NULL;
		}
		for (long i = 0; i < sizeOf(job->sub, k); i++) {
			if (job->write)
				b[i] = value(job->sub, k, i);
			else if (b[i] != value(job->sub, k, i)) {
				job->st->ops->close_range(rh, &range, "test", FALSE);
				return NULL;
			}
		}
	}
	job->ok = (job->st->ops->close_range(rh, &range, "test", job->write) == RH_OK) && range == NULL;
	return NULL;
}

/* --- All ranges of one subordinate line, in threads -- ----------- */

static bool_t runRanges(RHBlockStore *st, int sub, bool_t write)
{
	pthread_t thread[NTHREAD];
	Job       job[NTHREAD];
	bool_t    ok  = TRUE;
	int       per = (NSPACE + NTHREAD - 1) / NTHREAD;

	for (int t = 0; t < NTHREAD; t++) {
		int kbeg = t * per, kend = (kbeg + per < NSPACE) ? kbeg + per : NSPACE;

		job[t] = (Job) {st, sub, kbeg, kend, write, FALSE};
		pthread_create(&thread[t], NULL, worker, &job[t]);
	}
	for (int t = 0; t < NTHREAD; t++) {
		pthread_join(thread[t], NULL);
		ok &= job[t].ok;
	}
	return ok;
}

static void setSizes(RHBlockStore *st)
{
	long size[NSPACE];

	for (int sub = 0; sub < NSUB; sub++) {
		for (int k = 0; k < NSPACE; k++) size[k] = sizeOf(sub, k);
		st->ops->set_sizes(st, sub, size);
	}
}

/* where the blocks of a file start: after its header (Q-98); 0 if it cannot be read */

static off_t headerSize(const char *file)
{
	ScratchHeader h;
	int           fd   = open(file, O_RDONLY);
	off_t         size = 0;

	if (fd < 0) return 0;
	if (scratchHeaderRead(rh, "test", fd, file, &h) == RH_OK) {
		size = (off_t) h.headersize;
		scratchHeaderFree(&h);
	}
	ClearError(rh);
	close(fd);
	return size;
}

static void exercise(RHBlockStore *st, const char *file, bool_t isFile)
{
	const char *name = st->ops->name;

	CHECK(!st->begun, "%s: a new store has begun", name);
	CHECK_OK(st->ops->begin(rh, st, "test", file, "PRD weights of TEST 1-0", NSUB, NSPACE));
	st->begun = TRUE;
	setSizes(st);
	for (int sub = 0; sub < NSUB; sub++) CHECK(runRanges(st, sub, TRUE), "%s: write of line %d", name, sub);
	st->ops->finish(rh, st);

	/* --- Every block as written, read again by threads, twice -- --- */

	for (int pass = 0; pass < 2; pass++) {
		setSizes(st); /* every call hands the sizes in again */
		for (int sub = 0; sub < NSUB; sub++)
			CHECK(runRanges(st, sub, FALSE), "%s: read of line %d, pass %d", name, sub, pass);
	}

	if (isFile) {
		/* --- The layout of the file: line after line, location after location -- */

		off_t  base   = headerSize(file);
		int    fd     = open(file, O_RDONLY);
		off_t  offset = base;
		bool_t ok     = fd >= 0 && base > 0;

		for (int sub = 0; sub < NSUB && ok; sub++)
			for (int k = 0; k < NSPACE && ok; k++) {
				long    n = sizeOf(sub, k);
				prdw_t *b = (prdw_t *) malloc(n * sizeof(prdw_t));

				ok = pread(fd, b, n * sizeof(prdw_t), offset) == (ssize_t) (n * sizeof(prdw_t));
				for (long i = 0; ok && i < n; i++) ok = b[i] == value(sub, k, i);
				offset += n * sizeof(prdw_t);
				free(b);
			}
		CHECK(ok, "%s: layout of the file", name);
		if (fd >= 0) {
			struct stat sb;

			CHECK(fstat(fd, &sb) == 0 && sb.st_size == offset, "%s: size of the file %lld, expected %lld", name,
				  (long long) sb.st_size, (long long) offset);
			close(fd);
		}

		/* --- A file cut short: the read fails with the old text -- -- */

		CHECK(truncate(file, base + (offset - base) / 2) == 0, "%s: truncate", name);
		CHECK(!runRanges(st, 1, FALSE), "%s: a read of a cut file succeeded", name);
		CHECK(Failed(rh) && rh->error.code == RH_E_DATA &&
				  strstr(rh->error.message, "Unable to read the redistribution weights") != NULL,
			  "%s: the failure of a cut file: %s", name, rh->error.message);
		ClearError(rh);
	}

	/* --- A block that was never written (memory), reset, begin again -- */

	st->ops->reset(st);
	st->begun = FALSE;
	CHECK_OK(st->ops->begin(rh, st, "test", file, "PRD weights of TEST 1-0", NSUB, NSPACE));
	st->begun = TRUE;
	setSizes(st);
	if (isFile) {
		struct stat sb;

		CHECK(stat(file, &sb) == 0 && sb.st_size == headerSize(file), "%s: file not truncated by begin (the header only)", name);
	} else {
		CHECK(!runRanges(st, 0, FALSE), "%s: a block that was never written was read", name);
		CHECK(Failed(rh) && rh->error.code == RH_E_DATA, "%s: no error for a block never written", name);
		ClearError(rh);
	}

	/* --- Written again after the reset, and read -- ------------------ */

	for (int sub = 0; sub < NSUB; sub++) CHECK(runRanges(st, sub, TRUE), "%s: write after reset", name);
	for (int sub = 0; sub < NSUB; sub++) CHECK(runRanges(st, sub, FALSE), "%s: read after reset", name);
}

int main(void)
{
	char          dir[4096];
	const char   *tmp = getenv("TMPDIR");
	RHBlockStore *a, *b;

	snprintf(dir, sizeof(dir), "%s/rh_test_blockstore.XXXXXX", (tmp && *tmp) ? tmp : "/tmp");

	rh->commandline.logfile = stderr;
	if (!mkdtemp(dir) || chdir(dir)) {
		perror("test_blockstore: temporary directory");
		return 1;
	}
	rh->atmos->Nspace = NSPACE;

	a = fileBlockStoreCreate();
	exercise(a, "PRD_TEST_1-0.dat", TRUE);

	b = memoryBlockStoreCreate();
	exercise(b, "", FALSE);
	blockStoreDestroy(&b);
	CHECK(b == NULL, "%s", "blockStoreDestroy leaves the pointer");

	/* --- Two file stores in one process: destroying one leaves the
		   other's file open -- ----------------------------------------- */

	b = fileBlockStoreCreate();
	CHECK_OK(b->ops->begin(rh, b, "test", "PRD_TEST_b.dat", "b", NSUB, NSPACE));
	b->begun = TRUE;
	blockStoreDestroy(&a);
	CHECK(a == NULL, "%s", "blockStoreDestroy leaves the pointer (file)");
	setSizes(b);
	CHECK(runRanges(b, 0, TRUE), "%s", "destroying a store closed another's descriptor");
	a = fileBlockStoreCreate(); /* never begun: its reset must not close anything */
	a->ops->reset(a);
	CHECK(runRanges(b, 0, FALSE), "%s", "reset of an unbegun store closed a descriptor");
	blockStoreDestroy(&a);
	blockStoreDestroy(&b);

	/* --- An unwritable place: begin fails with the old text -- ------ */

	a = fileBlockStoreCreate();
	CHECK(a->ops->begin(rh, a, "test", "no_such_dir/PRD_x.dat", "x", NSUB, NSPACE) == RH_E_DATA &&
			  strstr(rh->error.message, "Unable to open temporary file no_such_dir/PRD_x.dat") != NULL,
		  "%s", "begin in a missing directory");
	ClearError(rh);
	blockStoreDestroy(&a);

	/* --- The program gives the state the factory of the file flavour -- */

	CHECK(rh->solver->factories.prd_weights == NULL, "%s", "a state has a factory before the program makes it");
	CHECK_OK(rhAttachStores(rh));
	CHECK(rh->solver->factories.prd_weights != NULL, "%s", "rhAttachStores gave no factory");
	if (rh->solver->factories.prd_weights != NULL) {
		a = rh->solver->factories.prd_weights();
		CHECK(!strcmp(a->ops->name, "file"), "%s", "the factory makes another flavour");
		blockStoreDestroy(&a);
	}
	storeDestroy(&rh->solver->background.store);

	unlink("PRD_TEST_1-0.dat");
	unlink("PRD_TEST_b.dat");
	if (chdir("/") == 0) rmdir(dir);
	return check_summary("test_blockstore");
}
