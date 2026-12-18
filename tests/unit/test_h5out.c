/* ------- file: -------------------------- test_h5out.c ------------

	   The HDF5 layer of the output files (h5out.c, Q-99):

	   -- the error printing of HDF5 is off while a file is open and the
		  handler that was there is put back at the close, the abort, and
		  after a failed open (a program that links the library keeps its own);
	   -- the _Netcdf4Dimid of the scales are 0, 1, 2 ... in the order they
		  are made: a dimension of length 0 and a dimension declared again
		  take none; h5outCoord says whether it made the scale;
	   -- a group of the name of a dataset is refused, and the failure that
		  h5outAbort returns names the object; the file is gone;
	   -- h5outPublish names the reason of a rename that fails (strerror);
	   -- a set of files (H5Pending): rhPublishH5 renames them all, and one
		  that cannot be renamed leaves none of the .tmp;
	   -- a dataset written record by record (h5outF64Stream).
	   --                                              -------------- */

#include <errno.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <unistd.h>

#include <hdf5.h>

#include "rh.h"
#include "error.h"
#include "state.h"
#include "check.h"
#include "h5out.h"
#include "h5writers.h"
#include <stdio.h>

static int    handled;
static herr_t myHandler(hid_t stack, void *data)
{
	(void) stack;
	(void) data;
	handled++;
	return 0;
}

static int exists(const char *path)
{
	struct stat st;

	return stat(path, &st) == 0;
}

static int dimid(hid_t file, const char *name)
{
	hid_t ds = H5Dopen2(file, name, H5P_DEFAULT), attr;
	int   id = -99;

	if (ds < 0) return -98;
	if ((attr = H5Aopen(ds, "_Netcdf4Dimid", H5P_DEFAULT)) >= 0) {
		H5Aread(attr, H5T_NATIVE_INT, &id);
		H5Aclose(attr);
	}
	H5Dclose(ds);
	return id;
}

static void handlerIsKept(void)
{
	H5E_auto2_t func = NULL;
	void       *data = NULL;
	H5Out      *out  = NULL;
	int         marker;
	rh_status   status;

	H5Eset_auto2(H5E_DEFAULT, myHandler, &marker);
	status = h5outOpen(rh, "test", "test_h5out_a.h5", "test", "plane_1d", &out);
	CHECK(status == RH_OK, "open: status %d", (int) status);
	H5Eget_auto2(H5E_DEFAULT, &func, &data);
	CHECK(func == NULL, "the error printing is off while the file is open");
	status = h5outClose(rh, "test", out);
	CHECK(status == RH_OK, "close: status %d", (int) status);
	H5Eget_auto2(H5E_DEFAULT, &func, &data);
	CHECK(func == myHandler && data == &marker, "the handler of the program is back after the close");
	CHECK(exists("test_h5out_a.h5.tmp"), "the file is kept as .tmp");
	remove("test_h5out_a.h5.tmp");

	out    = NULL;
	status = h5outOpen(rh, "test", "test_h5out_nodir/x.h5", "test", "plane_1d", &out);
	CHECK(status != RH_OK, "open in a directory that is not there fails");
	ClearError(rh);
	H5Eget_auto2(H5E_DEFAULT, &func, &data);
	CHECK(func == myHandler && data == &marker, "the handler is back after a failed open");

	status = h5outOpen(rh, "test", "test_h5out_b.h5", "test", "plane_1d", &out);
	CHECK(status == RH_OK, "open again");
	h5outDim(out, "x", 3);
	status = h5outAbort(rh, "test", out, RH_E_DATA);
	CHECK(status == RH_E_DATA, "abort returns the status it is given when no HDF5 call has failed");
	ClearError(rh);
	H5Eget_auto2(H5E_DEFAULT, &func, &data);
	CHECK(func == myHandler && data == &marker, "the handler is back after the abort");
	CHECK(!exists("test_h5out_b.h5.tmp"), "the abort removes the file");
	H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
}

static void dimensionIds(void)
{
	H5Out    *out  = NULL;
	double    v[2] = {1.0, 2.0};
	rh_status status;
	hid_t     f;

	CHECK(h5outOpen(rh, "test", "test_h5out_c.h5", "test", "plane_1d", &out) == RH_OK, "open");
	h5outDim(out, "a", 3);
	h5outDim(out, "empty", 0);
	h5outDim(out, "b", 2);
	h5outDim(out, "a", 3); /* declared again */
	CHECK(h5outCoord(out, "c", 2, v, "m", "a coordinate"), "h5outCoord says it made the scale");
	CHECK(!h5outCoord(out, "c", 2, v, "m", "a coordinate"), "and that it did not the second time");
	h5outDim(out, "d", 4);
	status = h5outClose(rh, "test", out);
	CHECK(status == RH_OK, "close: status %d", (int) status);
	f = H5Fopen("test_h5out_c.h5.tmp", H5F_ACC_RDONLY, H5P_DEFAULT);
	CHECK(f >= 0, "the file opens");
	if (f >= 0) {
		CHECK(dimid(f, "a") == 0, "_Netcdf4Dimid of a is 0, not %d", dimid(f, "a"));
		CHECK(dimid(f, "b") == 1, "_Netcdf4Dimid of b is 1 (the empty one has none), not %d", dimid(f, "b"));
		CHECK(dimid(f, "c") == 2, "_Netcdf4Dimid of c is 2, not %d", dimid(f, "c"));
		CHECK(dimid(f, "d") == 3, "_Netcdf4Dimid of d is 3, not %d", dimid(f, "d"));
		H5Fclose(f);
	}
	remove("test_h5out_c.h5.tmp");
}

static void groupIsNotADataset(void)
{
	H5Out    *out = NULL;
	rh_status status;

	CHECK(h5outOpen(rh, "test", "test_h5out_d.h5", "test", "plane_1d", &out) == RH_OK, "open");
	h5outDim(out, "x", 3);
	h5outGroup(out, "x");
	CHECK(h5outFailed(out), "a group of the name of a dataset fails");
	status = h5outAbort(rh, "test", out, RH_OK);
	CHECK(status != RH_OK, "abort reports the failure of the HDF5 layer, not RH_OK");
	CHECK(rh->error.message != NULL && strstr(rh->error.message, "not a group") != NULL && strstr(rh->error.message, "test_h5out_d.h5") != NULL,
		  "the message names the file and the object: %s", rh->error.message ? rh->error.message : "(none)");
	ClearError(rh);
	CHECK(!exists("test_h5out_d.h5.tmp"), "the file is gone");
}

static void publishAndSets(void)
{
	H5Pending p;
	FILE     *fp;
	rh_status status;

	/* a rename that cannot be made: the target is a directory */

	mkdir("test_h5out_dir", 0755);
	fp = fopen("test_h5out_dir.tmp", "w");
	fclose(fp);
	status = h5outPublish(rh, "test", "test_h5out_dir");
	CHECK(status != RH_OK, "publish over a directory fails");
	CHECK(rh->error.message != NULL && strstr(rh->error.message, strerror(EISDIR)) != NULL, "the message has the reason: %s",
		  rh->error.message ? rh->error.message : "(none)");
	ClearError(rh);
	CHECK(!exists("test_h5out_dir.tmp"), "the .tmp is removed");
	rmdir("test_h5out_dir");

	/* the set: the second cannot be renamed; none of the .tmp is left, the first is published */

	memset(&p, 0, sizeof p);
	mkdir("test_h5out_s2", 0755);
	fp = fopen("test_h5out_s1.tmp", "w");
	fclose(fp);
	fp = fopen("test_h5out_s2.tmp", "w");
	fclose(fp);
	fp = fopen("test_h5out_s3.tmp", "w");
	fclose(fp);
	h5PendingAdd(&p, "test_h5out_s1");
	h5PendingAdd(&p, "test_h5out_s2");
	h5PendingAdd(&p, "test_h5out_s3");
	status = rhPublishH5(rh, &p);
	CHECK(status != RH_OK, "a set with a file that cannot be renamed fails");
	ClearError(rh);
	CHECK(!exists("test_h5out_s1.tmp") && !exists("test_h5out_s2.tmp") && !exists("test_h5out_s3.tmp"), "no .tmp of the set is left");
	CHECK(!exists("test_h5out_s3"), "the file after the failing one is not published");
	remove("test_h5out_s1");
	rmdir("test_h5out_s2");

	/* the discard removes them all */

	memset(&p, 0, sizeof p);
	fp = fopen("test_h5out_s1.tmp", "w");
	fclose(fp);
	h5PendingAdd(&p, "test_h5out_s1");
	rhDiscardH5(&p);
	CHECK(!exists("test_h5out_s1.tmp"), "the discard removes the .tmp");
}

static void streamed(void)
{
	H5Out       *out = NULL;
	H5OutStream *s;
	double       row[3];
	int          k;
	hid_t        f, ds;
	double       all[12];

	CHECK(h5outOpen(rh, "test", "test_h5out_e.h5", "test", "plane_1d", &out) == RH_OK, "open");
	h5outDim(out, "r", 4);
	h5outDim(out, "c", 3);
	s = h5outF64Stream(out, "g/data", "r,c", 1, "1", "rows");
	CHECK(s != NULL, "the stream is made");
	for (k = 3; k >= 0; k--) { /* any order */
		row[0] = 10.0 * k;
		row[1] = 10.0 * k + 1;
		row[2] = 10.0 * k + 2;
		h5outStreamWrite(s, (size_t) k, row);
	}
	h5outStreamClose(s);
	CHECK(h5outClose(rh, "test", out) == RH_OK, "close");
	f  = H5Fopen("test_h5out_e.h5.tmp", H5F_ACC_RDONLY, H5P_DEFAULT);
	ds = (f >= 0) ? H5Dopen2(f, "g/data", H5P_DEFAULT) : -1;
	CHECK(ds >= 0, "the dataset is there");
	if (ds >= 0) {
		H5Dread(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, all);
		for (k = 0; k < 12; k++) CHECK(all[k] == 10.0 * (k / 3) + (k % 3), "value %d is %g", k, all[k]);
		H5Dclose(ds);
	}
	if (f >= 0) H5Fclose(f);
	remove("test_h5out_e.h5.tmp");
}

int main(void)
{
	handlerIsKept();
	dimensionIds();
	groupIsNotADataset();
	publishAndSets();
	streamed();
	return check_summary("test_h5out");
}
