/* ------- file: -------------------------- test_store.c ------------

	   The store interface (store.h, Q-75): the file store and the memory store behind it,
	   put, get, map, reset, begin_write and close on records of
	   NSPACE values:

	   -- records put from several threads at once (different records)
		  read back by get and, after finish, by map, byte for byte, for
		  4 and for 8 bytes per value;
	   -- map gives NULL for records beyond the file, and get fails;
	   -- begin_write empties the store: the file is truncated, and the
		  records of before are gone;
	   -- two stores in one process keep their own descriptors: destroying
		  one leaves the other's file open (B-110: the statics of the file
		  store closed descriptors that were not theirs);
	   -- the same for the memory store, and its own promises (a block is
		  found by the record it starts at, a record is put once);
	   -- a state without a store: readBackground fails with RH_E_INTERNAL.

	   Run under the thread sanitizer when it builds (the put threads),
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

#define NSPACE   5
#define NTHREAD  4
#define NPERTHR  8 /* records per thread: blocks of 2, 3 and 3 */
#define NRECORDS (NTHREAD * NPERTHR)

typedef struct {
	RHStore *st;
	int      first, bytes;
	bool_t   ok;
} PutJob;

/* --- The value n of record r, in either width: distinct bytes -- */

static void fill(char *p, int r, int Nrec, int bytes)
{
	for (int i = 0; i < Nrec * NSPACE; i++) {
		double v = 1000.0 * (r + i / NSPACE) + (i % NSPACE) + 0.25;

		if (bytes == (int) sizeof(double))
			((double *) p)[i] = v;
		else
			((float *) p)[i] = (float) v;
	}
}

static void *putter(void *arg)
{
	PutJob *job     = (PutJob *) arg;
	int     sizes[] = {2, 3, 3}, r = job->first;
	char    buf[3 * NSPACE * sizeof(double)];

	job->ok = TRUE;
	for (int b = 0; b < 3; b++) {
		fill(buf, r, sizes[b], job->bytes);
		job->ok &= job->st->ops->put(job->st, r, buf, sizes[b]);
		r += sizes[b];
	}
	return NULL;
}

static void exerciseStore(RHStore *st, const char *name, int bytes, bool_t file)
{
	pthread_t   thread[NTHREAD];
	PutJob      job[NTHREAD];
	char        want[3 * NSPACE * sizeof(double)], got[3 * NSPACE * sizeof(double)];
	const char *p;
	int         recsize = NSPACE * bytes, r;

	st->ops->set_format(st, bytes, 0);
	CHECK_OK(st->ops->begin_write(rh, st, name, NRECORDS));
	for (int t = 0; t < NTHREAD; t++) {
		job[t] = (PutJob) {st, t * NPERTHR, bytes, FALSE};
		pthread_create(&thread[t], NULL, putter, &job[t]);
	}
	for (int t = 0; t < NTHREAD; t++) {
		pthread_join(thread[t], NULL);
		CHECK(job[t].ok, "%s: thread %d: put failed (%d bytes)", name, t, bytes);
	}
	CHECK_OK(st->ops->finish(rh, st));

	/* --- Every record as the thread wrote it, by get and by map -- */

	for (int t = 0; t < NTHREAD; t++) {
		static const int start[3] = {0, 2, 5}, size[3] = {2, 3, 3};

		for (int b = 0; b < 3; b++) {
			r = t * NPERTHR + start[b];
			fill(want, r, size[b], bytes);
			CHECK(st->ops->get(st, r, got, size[b]) && !memcmp(got, want, size[b] * recsize),
				  "%s: get of the block at record %d (%d bytes)", name, r, bytes);
			if (st->ops->map != NULL && (p = st->ops->map(st, r, size[b])) != NULL)
				CHECK(!memcmp(p, want, size[b] * recsize), "%s: map of the block at record %d (%d bytes)",
					  name, r, bytes);
		}
	}
	CHECK(st->ops->map == NULL || st->ops->map(st, 0, 1) != NULL, "%s: finish left no map", name);

	/* --- Beyond the end: no records --                 ------------ */

	CHECK(!st->ops->get(st, NRECORDS + 3, got, 1), "%s: get beyond the end succeeded", name);
	CHECK(st->ops->map == NULL || st->ops->map(st, NRECORDS + 3, 1) == NULL,
		  "%s: map beyond the end is not NULL", name);

	/* --- begin_write empties it --                     ------------ */

	st->ops->reset(st);
	CHECK(st->ops->map == NULL || st->ops->map(st, 0, 1) == NULL, "%s: map after reset", name);
	CHECK_OK(st->ops->begin_write(rh, st, name, NRECORDS));
	CHECK(!st->ops->get(st, 0, got, 1), "%s: a record survived begin_write", name);
	if (file) {
		struct stat sb;

		CHECK(stat(name, &sb) == 0 && sb.st_size == 0, "%s: file not truncated", name);
	}
}

/* --- What the memory store promises beyond the common part: a block is
	   found by the record it starts at, as long as it is asked for no
	   more records than were put; a record is put once; none beyond the
	   table -- ------------------------------------------------------- */

static void exerciseMemory(void)
{
	RHStore *st = memoryStoreCreate();
	char     buf[3 * NSPACE * sizeof(float)], got[3 * NSPACE * sizeof(float)];

	st->ops->set_format(st, 4, 0);
	CHECK_OK(st->ops->begin_write(rh, st, "", 10));
	fill(buf, 2, 3, 4);
	CHECK(st->ops->put(st, 2, buf, 3), "%s", "memory: put");
	CHECK(!st->ops->put(st, 2, buf, 3), "%s", "memory: a record put twice");
	CHECK(!st->ops->put(st, 9, buf, 2), "%s", "memory: put beyond the table");
	CHECK(!st->ops->put(st, -1, buf, 1), "%s", "memory: put at a negative record");
	CHECK(st->ops->get(st, 2, got, 1) && !memcmp(got, buf, NSPACE * 4), "%s", "memory: get of fewer records");
	CHECK(st->ops->get(st, 2, got, 3) && !memcmp(got, buf, 3 * NSPACE * 4), "%s", "memory: get of the block");
	CHECK(!st->ops->get(st, 2, got, 4), "%s", "memory: get of more records than put");
	CHECK(!st->ops->get(st, 3, got, 1) && st->ops->map(st, 3, 1) == NULL, "%s",
		  "memory: a record inside a block is not found");
	CHECK(!st->ops->get(st, 0, got, 1) && st->ops->map(st, 0, 1) == NULL, "%s",
		  "memory: a record never put is found");
	CHECK(st->ops->map(st, 2, 3) != NULL && !memcmp(st->ops->map(st, 2, 3), buf, 3 * NSPACE * 4), "%s",
		  "memory: map of the block");
	st->ops->reset(st);
	CHECK(!st->ops->get(st, 2, got, 1), "%s", "memory: a record survived reset");
	CHECK_OK(st->ops->begin_write(rh, st, "", 20)); /* the table grows */
	CHECK(st->ops->put(st, 15, buf, 3), "%s", "memory: put after the table grew");
	storeDestroy(&st);
}

int main(void)
{
	char     dir[] = "/tmp/rh_test_store.XXXXXX";
	RHStore *a, *b;
	int      fd_b;

	rh->commandline.logfile = stderr;
	if (!mkdtemp(dir) || chdir(dir)) {
		perror("test_store: temporary directory");
		return 1;
	}
	rh->atmos->Nspace = NSPACE;

	a = fileStoreCreate();
	CHECK(fileStoreFd(a) == -1, "a new file store has descriptor %d", fileStoreFd(a));
	exerciseStore(a, "store4.dat", 4, TRUE);
	exerciseStore(a, "store8.dat", 8, TRUE);

	/* --- The memory store: the same, and its own promises -- -------- */

	{
		RHStore *m = memoryStoreCreate();

		exerciseStore(m, "memory4", 4, FALSE);
		exerciseStore(m, "memory8", 8, FALSE);
		storeDestroy(&m);
		CHECK(m == NULL, "%s", "storeDestroy leaves the pointer");
		exerciseMemory();
	}

	/* --- Two stores: destroying one leaves the other's file -- ---- */

	b = fileStoreCreate();
	b->ops->set_format(b, 4, 0);
	CHECK_OK(b->ops->begin_write(rh, b, "store_b.dat", 10));
	fd_b = fileStoreFd(b);
	CHECK(fd_b >= 0 && fd_b != fileStoreFd(a), "descriptors %d and %d", fd_b, fileStoreFd(a));
	storeDestroy(&a);
	CHECK(a == NULL, "%s", "storeDestroy leaves the pointer");
	CHECK(fcntl(fd_b, F_GETFD) != -1, "%s", "destroying a store closed another's descriptor");
	a = fileStoreCreate(); /* never opened: its reset must not close anything */
	a->ops->reset(a);
	CHECK(fcntl(fd_b, F_GETFD) != -1, "%s", "reset of an unopened store closed a descriptor");
	storeDestroy(&a);
	storeDestroy(&b);
	CHECK(fcntl(fd_b, F_GETFD) == -1, "%s", "storeDestroy left the file open");

	/* --- The program makes the file store for a file state (rhAttachStores),
		   and none for the memory state, which the core makes -- ----- */

	rh->options->input.background_store = BG_STORE_MEMORY;
	CHECK_OK(rhAttachStores(rh));
	CHECK(rh->solver->background.store == NULL, "%s", "rhAttachStores made a store for the memory state");
	rh->options->input.background_store = BG_STORE_FILE;
	CHECK_OK(rhAttachStores(rh));
	CHECK(rh->solver->background.store != NULL && !strcmp(rh->solver->background.store->ops->name, "file") &&
			  fileStoreFd(rh->solver->background.store) == -1,
		  "%s", "rhAttachStores did not make a file store");
	storeDestroy(&rh->solver->background.store);

	/* --- A state without a store --                    ------------ */

	rh->solver->background.store = NULL;
	CHECK(readBackground(rh, 0, 0, FALSE) == RH_E_INTERNAL && Failed(rh) && rh->error.code == RH_E_INTERNAL,
		  "%s", "readBackground without a store did not fail with RH_E_INTERNAL");
	ClearError(rh);

	unlink("store4.dat");
	unlink("store8.dat");
	unlink("store_b.dat");
	if (chdir("/") == 0) rmdir(dir);
	return check_summary("test_store");
}
