/* ------- file: -------------------------- imufilestore.h ----------

	   The Imu file of a TOML run (Q-98): its header and where the rows
	   start. rh_io.

	   --------------------------                      ----------RH-- */

#ifndef __IMUFILESTORE_H__
#define __IMUFILESTORE_H__

#include <sys/types.h>

#include "rh.h"

/* The offset of the first row of the Imu file path (open as fd): 0 for a
   keyword file run; for a TOML run the size of the header, which is read
   and checked (an Imu file, rows of Nspace doubles, Nrows rows if
   Nrows >= 0). A file without a header is refused (RH_E_DATA, a message
   made with who). */
RH_NODISCARD rh_status rhImuFileBase(RHState *rh, const char *who, const char *path, int fd, long Nrows, int Nspace,
									 off_t *base);

/* What a ray run adds to the message of an Imu file with the wrong number of rows: the incoming directions
   of its PRD integral are those of the main run in the state file, and this file is not that run's (N-78);
   "" outside ray mode. Written into buf. */
const char *rhImuRowsHint(RHState *rh, char *buf, size_t size);

#endif /* !__IMUFILESTORE_H__ */
