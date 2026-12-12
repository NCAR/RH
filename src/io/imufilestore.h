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

#endif /* !__IMUFILESTORE_H__ */
