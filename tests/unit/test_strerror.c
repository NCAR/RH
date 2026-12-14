/* ------- file: -------------------------- test_strerror.c ---------

	   rhStrerror and RH_STRERROR (error.c, Q-91): the text of an errno
	   value without strerror's shared buffer, under either strerror_r
	   (glibc's GNU variant returns the text, the XSI variant fills the
	   buffer). The text of ENOENT and EINVAL is what strerror gives;
	   an errno that does not exist gets some text; a buffer that is
	   too small gives a terminated, cut text.
	   --                                              -------------- */

#include <errno.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "check.h"

int main(void)
{
	char        buf[RH_STRERROR_LEN], small[8];
	const char *text;

	text = rhStrerror(ENOENT, buf, sizeof buf);
	CHECK(strcmp(text, strerror(ENOENT)) == 0, "ENOENT: \"%s\" against \"%s\"", text, strerror(ENOENT));
	text = rhStrerror(EINVAL, buf, sizeof buf);
	CHECK(strcmp(text, strerror(EINVAL)) == 0, "EINVAL: \"%s\" against \"%s\"", text, strerror(EINVAL));

	text = rhStrerror(99999, buf, sizeof buf);
	CHECK(text != NULL && text[0] != '\0', "an unknown errno has a text");

	text = rhStrerror(ENOENT, small, sizeof small);
	CHECK(text != NULL && strlen(text) < sizeof small, "a small buffer: \"%s\"", text);

	text = RH_STRERROR(EINVAL);
	CHECK(strcmp(text, strerror(EINVAL)) == 0, "RH_STRERROR(EINVAL): \"%s\"", text);

	return check_summary("test_strerror");
}
