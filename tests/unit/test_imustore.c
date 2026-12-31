/* ------- file: --------------------------- test_imustore.c --------

	   The Imu store (store.h, Q-76 c): the file flavour (rh_io) and
	   the memory flavour (the core) behind the same interface:

	   -- rows written by several threads at once (each its own rows),
		  read back whole, in another order;
	   -- the file is the file of before the interface: rows of
		  Nspace doubles one after the other, byte for byte (pread);
	   -- an earlier run's file opens for update and for input; the
		  memory flavour has none (open fails, errno ENOENT) and
		  a row outside its size fails;
	   -- reset empties the memory store (a new open starts at zero)
		  and leaves the file;
	   -- two file stores keep their own descriptors;
	   -- rhAttachStores gives the state the factory of the file flavour.

	   Run under the thread sanitizer when it builds, else under ASan.
	   --                                              -------------- */

#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <stdint.h>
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

#define NSPACE  53
#define NROWS   24
#define NTHREAD 4

static double value(long row, int k)
{
	return 1.0e3 * row + 0.25 * k + 1.0 / (1 + row);
}

typedef struct {
	RHImuStore *st;
	int         id;
	bool_t      ok;
} Job;

static void *writer(void *arg)
{
	Job *j = (Job *) arg;

	j->ok = TRUE;
	for (long row = j->id; row < NROWS; row += NTHREAD) {
		double buf[NSPACE];

		for (int k = 0; k < NSPACE; k++) buf[k] = value(row, k);
		if (!j->st->ops->put(j->st, row, buf)) j->ok = FALSE;
	}
	return NULL;
}

static bool_t readAll(RHImuStore *st)
{
	bool_t ok = TRUE;

	for (long row = NROWS - 1; row >= 0; row--) {
		double buf[NSPACE];

		if (!st->ops->get(st, row, buf)) return FALSE;
		for (int k = 0; k < NSPACE; k++)
			if (buf[k] != value(row, k)) ok = FALSE;
	}
	return ok;
}

/* where the rows of a file start: after its header (Q-98); 0 if it cannot be read */

static off_t headerSize(const char *path)
{
	ScratchHeader h;
	int           fd   = open(path, O_RDONLY);
	off_t         size = 0;

	if (fd < 0) return 0;
	if (scratchHeaderRead(rh, "test", fd, path, &h) == RH_OK) {
		size = (off_t) h.headersize;
		scratchHeaderFree(&h);
	}
	ClearError(rh);
	close(fd);
	return size;
}

static void exercise(RHImuStore *st, const char *path, bool_t isFile)
{
	const char *name = st->ops->name;
	pthread_t   th[NTHREAD];
	Job         job[NTHREAD];

	CHECK(!strcmp(name, (isFile) ? "file" : "memory"), "%s", "flavour name");
	CHECK(st->ops->open(rh, st, path, IMU_OPEN_NEW, NROWS, NSPACE), "%s: open new", name);
	for (int t = 0; t < NTHREAD; t++) {
		job[t] = (Job) {st, t, FALSE};
		pthread_create(&th[t], NULL, writer, &job[t]);
	}
	for (int t = 0; t < NTHREAD; t++) {
		pthread_join(th[t], NULL);
		CHECK(job[t].ok, "%s: writer %d", name, t);
	}
	CHECK(readAll(st), "%s: read back", name);

	if (isFile) {
		off_t  base = headerSize(path);
		int    fd   = open(path, O_RDONLY);
		double buf[NSPACE];
		bool_t ok = (fd >= 0 && base > 0);

		for (long row = 0; ok && row < NROWS; row++) {
			ok = pread(fd, buf, sizeof(buf), base + (off_t) row * sizeof(buf)) == (ssize_t) sizeof(buf);
			for (int k = 0; ok && k < NSPACE; k++)
				if (buf[k] != value(row, k)) ok = FALSE;
		}
		CHECK(ok, "%s: layout of the file", name);
		if (fd >= 0) close(fd);
		CHECK(st->ops->open(rh, st, path, IMU_OPEN_INPUT, NROWS, NSPACE) && readAll(st), "%s: open for input", name);
		CHECK(st->ops->open(rh, st, path, IMU_OPEN_UPDATE, NROWS, NSPACE) && readAll(st), "%s: open for update", name);
		st->ops->reset(st);
		CHECK(st->ops->open(rh, st, path, IMU_OPEN_INPUT, NROWS, NSPACE) && readAll(st), "%s: reset leaves the file", name);
		CHECK(!st->ops->open(rh, st, "no_such_dir/Imu.dat", IMU_OPEN_INPUT, NROWS, NSPACE), "%s: open of a missing file", name);
	} else {
		double buf[NSPACE] = {0};

		CHECK(!st->ops->open(rh, st, path, IMU_OPEN_INPUT, NROWS, NSPACE) && errno == ENOENT,
			  "%s: no earlier run to open", name);
		CHECK(st->ops->open(rh, st, path, IMU_OPEN_NEW, NROWS, NSPACE), "%s: open new again", name);
		CHECK(!st->ops->put(st, NROWS, buf) && !st->ops->get(st, -1, buf), "%s: rows outside", name);
		CHECK(st->ops->get(st, 3, buf) && buf[0] == 0.0 && buf[NSPACE - 1] == 0.0, "%s: a new store is zero", name);
		st->ops->reset(st);
	}
}

static bool_t readCount(const char *path, uint64_t *count)
{
	int    fd = open(path, O_RDONLY);
	bool_t ok = (fd >= 0) && pread(fd, count, sizeof *count, 48) == (ssize_t) sizeof *count;

	if (fd >= 0) close(fd);
	return ok;
}

int main(void)
{
	char        dir[4096];
	const char *tmp = getenv("TMPDIR");
	RHImuStore *a, *b;

	snprintf(dir, sizeof(dir), "%s/rh_test_imustore.XXXXXX", (tmp && *tmp) ? tmp : "/tmp");
	rh->commandline.logfile = stderr;
	if (!mkdtemp(dir) || chdir(dir)) {
		perror("test_imustore: temporary directory");
		return 1;
	}

	a = fileImuStoreCreate();
	exercise(a, "Imu_test.dat", TRUE);

	b = memoryImuStoreCreate();
	exercise(b, "", FALSE);
	imuStoreDestroy(&b);
	CHECK(b == NULL, "%s", "imuStoreDestroy leaves the pointer");

	/* two file stores: destroying one leaves the other's descriptor */
	b = fileImuStoreCreate();
	CHECK(b->ops->open(rh, b, "Imu_test_b.dat", IMU_OPEN_NEW, NROWS, NSPACE), "%s", "second file store");
	imuStoreDestroy(&a);
	CHECK(a == NULL, "%s", "imuStoreDestroy leaves the pointer (file)");
	{
		pthread_t th[NTHREAD];
		Job       job[NTHREAD];

		for (int t = 0; t < NTHREAD; t++) {
			job[t] = (Job) {b, t, FALSE};
			pthread_create(&th[t], NULL, writer, &job[t]);
		}
		for (int t = 0; t < NTHREAD; t++) {
			pthread_join(th[t], NULL);
			CHECK(job[t].ok, "%s", "the other store's descriptor survived");
		}
	}
	a = fileImuStoreCreate(); /* never opened: reset must not close anything */
	a->ops->reset(a);
	CHECK(readAll(b), "%s", "reset of an unopened store closed a descriptor");
	imuStoreDestroy(&a);
	imuStoreDestroy(&b);

	/* the file of a run (Q-98): the header says 0 rows until every row has been written once, and the
	   count when the store lets go of the file; a row written twice counts once */
	{
		uint64_t    count;
		double      row[NSPACE];
		RHImuStore *c = fileImuStoreCreate();

		for (int k = 0; k < NSPACE; k++) row[k] = 1.0 + k;
		CHECK(c->ops->open(rh, c, "Imu_toml.dat", IMU_OPEN_NEW, NROWS, NSPACE), "%s", "toml: open new");
		for (long r = 0; r < NROWS - 1; r++) CHECK(c->ops->put(c, r, row), "%s", "toml: put");
		for (long r = 0; r < NROWS - 1; r++) CHECK(c->ops->put(c, r, row), "%s", "toml: put again");
		c->ops->reset(c);
		CHECK(readCount("Imu_toml.dat", &count) && count == 0, "%s", "toml: one row missing, the count stays 0");
		CHECK(c->ops->open(rh, c, "Imu_toml.dat", IMU_OPEN_NEW, NROWS, NSPACE), "%s", "toml: open new again");
		for (long r = 0; r < NROWS; r++) CHECK(c->ops->put(c, r, row), "%s", "toml: put all");
		CHECK(c->ops->put(c, 0, row), "%s", "toml: put a row twice");
		c->ops->reset(c);
		CHECK(readCount("Imu_toml.dat", &count) && count == NROWS, "%s", "toml: every row written, the count is the rows");
		imuStoreDestroy(&c);
		unlink("Imu_toml.dat");
	}

	CHECK(rh->solver->factories.imu == NULL, "%s", "a state has a factory before the program makes it");
	CHECK_OK(rhAttachStores(rh));
	CHECK(rh->solver->factories.imu != NULL, "%s", "rhAttachStores gave no factory");
	if (rh->solver->factories.imu != NULL) {
		a = rh->solver->factories.imu();
		CHECK(!strcmp(a->ops->name, "file"), "%s", "the factory makes another flavour");
		imuStoreDestroy(&a);
	}
	storeDestroy(&rh->solver->background.store);

	unlink("Imu_test.dat");
	unlink("Imu_test_b.dat");
	if (chdir("/") == 0) rmdir(dir);
	return check_summary("test_imustore");
}
