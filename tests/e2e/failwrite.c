/* LD_PRELOAD shim of the test e2e_hdf5_retry (B-160; Linux only): makes write(), pwrite() and pwrite64() fail with EIO,
   as a network file system does under load, for the file descriptors that point to a file whose name contains
   RH_TEST_FAILWRITE_MATCH. The writes to such files are numbered from 0; those from RH_TEST_FAILWRITE_FROM (default 0)
   on, RH_TEST_FAILWRITE_COUNT of them (default 0: none; -1: all of them), fail. At exit the number of writes to such
   files (the failed ones included) is written to the file RH_TEST_FAILWRITE_REPORT, if that is set. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static volatile long counter;

static int matches(int fd)
{
	const char *m = getenv("RH_TEST_FAILWRITE_MATCH");
	char        link[64], target[PATH_MAX];
	ssize_t     n;
	int         saved = errno;

	if (m == NULL || m[0] == '\0' || fd <= 2) return 0;
	snprintf(link, sizeof link, "/proc/self/fd/%d", fd);
	n     = readlink(link, target, sizeof target - 1);
	errno = saved;
	if (n <= 0) return 0;
	target[n] = '\0';
	return strstr(target, m) != NULL;
}

/* whether this write, of a file that matches, is to fail */
static int failing(int fd)
{
	const char *f = getenv("RH_TEST_FAILWRITE_FROM"), *c = getenv("RH_TEST_FAILWRITE_COUNT");
	long        from = f ? atol(f) : 0, count = c ? atol(c) : 0, n;

	if (!matches(fd)) return 0;
	n = __sync_fetch_and_add(&counter, 1);
	return n >= from && (count < 0 || n < from + count);
}

ssize_t write(int fd, const void *buf, size_t len)
{
	static ssize_t (*real)(int, const void *, size_t);

	if (!real) real = (ssize_t(*)(int, const void *, size_t)) dlsym(RTLD_NEXT, "write");
	if (failing(fd)) {
		errno = EIO;
		return -1;
	}
	return real(fd, buf, len);
}

ssize_t pwrite(int fd, const void *buf, size_t len, off_t off)
{
	static ssize_t (*real)(int, const void *, size_t, off_t);

	if (!real) real = (ssize_t(*)(int, const void *, size_t, off_t)) dlsym(RTLD_NEXT, "pwrite");
	if (failing(fd)) {
		errno = EIO;
		return -1;
	}
	return real(fd, buf, len, off);
}

ssize_t pwrite64(int fd, const void *buf, size_t len, off_t off)
{
	static ssize_t (*real)(int, const void *, size_t, off_t);

	if (!real) real = (ssize_t(*)(int, const void *, size_t, off_t)) dlsym(RTLD_NEXT, "pwrite64");
	if (failing(fd)) {
		errno = EIO;
		return -1;
	}
	return real(fd, buf, len, off);
}

__attribute__((destructor)) static void report(void)
{
	const char *p = getenv("RH_TEST_FAILWRITE_REPORT");
	FILE       *f;

	if (p == NULL || (f = fopen(p, "a")) == NULL) return;
	fprintf(f, "%ld\n", counter);
	fclose(f);
}
