/* ------- file: -------------------------- test_loadbuf.c ----------

	   The buffer reader of the loader (Q-146, loader.h, loadbuf.c): bufGetLineOrEOF
	   reads the lines of a loaded name as getLineOrEOF read them from a FILE (same
	   lines, lengths, errors and messages, for lines around the limit, comments,
	   blank lines, CRLF, a last line without newline), bufGets is fgets, bufScanDouble
	   the "%lf" of fscanf, and a name that the loader does not have, or no loader at
	   all, gives an errno value. The file loader is checked against fopen.
	   --                                              -------------- */

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "rh.h"
#include "inputs.h"
#include "error.h"
#include "state.h"
#include "loader.h"
#include "fileloader.h"
#include "check.h"

#define LIMIT (MAX_LINE_SIZE - 1)

static char *spread(char c, int n, const char *tail)
{
	size_t length = (size_t) n + strlen(tail);
	char  *s      = (char *) malloc(length + 1);

	memset(s, c, (size_t) n);
	strcpy(s + n, tail);
	return s;
}

/* --- Both readers on the same text: line by line the same -- ---- */

static void sameLines(const char *what, const char *text)
{
	char      path[] = "test_loadbuf_XXXXXX";
	int       fd     = mkstemp(path);
	FILE     *fp;
	RHBuf     b;
	RHLoader  files = RH_FILE_LOADER;
	char      lineF[MAX_LINE_SIZE], lineB[MAX_LINE_SIZE];
	int       lengthF, lengthB, k;
	rh_status statusF, statusB;
	char      msgF[MAX_MESSAGE_LENGTH];

	CHECK(fd >= 0 && write(fd, text, strlen(text)) == (ssize_t) strlen(text), "%s: cannot write %s", what, path);
	close(fd);
	fp = fopen(path, "r");
	CHECK(fp != NULL && bufOpen(&files, path, &b) == 0, "%s: open", what);
	if (fp == NULL) return;
	for (k = 0; k < 20; k++) {
		lineF[0] = lineB[0] = '\0';
		statusF             = getLineOrEOF(rh, fp, path, "#", lineF, &lengthF);
		msgF[0]             = '\0';
		if (statusF != RH_OK) snprintf(msgF, sizeof msgF, "%s", rh->error.message);
		statusB = bufGetLineOrEOF(rh, &b, path, "#", lineB, &lengthB);
		CHECK(statusF == statusB, "%s, line %d: status %d vs %d", what, k, statusF, statusB);
		if (statusF != RH_OK) {
			CHECK(!strcmp(msgF, rh->error.message), "%s: message \"%s\" vs \"%s\"", what, msgF, rh->error.message);
			break;
		}
		CHECK(lengthF == lengthB, "%s, line %d: length %d vs %d", what, k, lengthF, lengthB);
		if (lengthF == EOF) break;
		CHECK(!strcmp(lineF, lineB), "%s, line %d: \"%.40s\" vs \"%.40s\"", what, k, lineF, lineB);
	}
	fclose(fp);
	bufClose(&b);
	unlink(path);
}

int main(void)
{
	RHLoader    none  = {0};
	RHLoader    files = RH_FILE_LOADER;
	RHBuf       b;
	char        line[64], *text;
	double      x, y;
	const char *numbers = "  3.5 -2e3\n0x10 abc 7";
	int         k;

	/* --- Line by line against getLineOrEOF -- ----------------------- */

	sameLines("plain", "first\n# a comment\n\n   \nsecond line\nlast without newline");
	sameLines("crlf", "one\r\n\r\ntwo\r\n");
	sameLines("empty", "");
	for (k = LIMIT - 2; k <= LIMIT + 2; k++) {
		char *t = spread('x', k, "\nnext\n");
		char  what[40];

		snprintf(what, sizeof what, "%d characters, newline", k);
		sameLines(what, t);
		free(t);
		t = spread('x', k, "");
		snprintf(what, sizeof what, "%d characters, end of file", k);
		sameLines(what, t);
		free(t);
	}
	text = spread('#', LIMIT + 50, "\nafter\n");
	sameLines("long comment", text);
	free(text);
	text = spread(' ', LIMIT + 50, "\nafter\n");
	sameLines("long blank", text);
	free(text);
	text = spread('x', LIMIT + 50, "\nafter\n");
	sameLines("long line", text);
	free(text);

	/* --- bufGets is fgets, bufScanDouble the "%lf" -- --------------- */

	{
		static const char data[] = "abcdefgh\nxy\nlast";
		RHBuf             mem;

		memset(&mem, 0, sizeof mem);
		mem.data = data;
		mem.size = sizeof data - 1;
		CHECK(bufGets(line, 5, &mem) != NULL && !strcmp(line, "abcd"), "bufGets n=5: \"%s\"", line);
		CHECK(bufGets(line, 64, &mem) != NULL && !strcmp(line, "efgh\n"), "bufGets to the newline: \"%s\"", line);
		CHECK(bufGets(line, 64, &mem) != NULL && !strcmp(line, "xy\n") && !bufEof(&mem), "bufGets xy: \"%s\"", line);
		CHECK(bufGets(line, 64, &mem) != NULL && !strcmp(line, "last") && bufEof(&mem), "bufGets last: \"%s\"", line);
		CHECK(bufGets(line, 64, &mem) == NULL, "bufGets at the end");
		bufRewind(&mem);
		CHECK(bufGetc(&mem) == 'a' && bufGetc(&mem) == 'b', "bufGetc after rewind");
		memset(&mem, 0, sizeof mem);
		mem.data = numbers;
		mem.size = strlen(numbers);
		CHECK(bufScanDouble(&mem, &x) == 1 && x == 3.5, "scan 3.5: %g", x);
		CHECK(bufScanDouble(&mem, &x) == 1 && x == -2000.0, "scan -2e3: %g", x);
		CHECK(bufScanDouble(&mem, &x) == 1 && x == 16.0, "scan 0x10: %g", x);
		CHECK(bufScanDouble(&mem, &y) == 0, "scan abc");
	}

	/* --- The loader: none, one that does not have the name, the file loader -- */

	errno = 0;
	CHECK(bufOpen(&none, "x", &b) == ENOSYS && errno == ENOSYS, "no loader: ENOSYS");
	CHECK(bufOpen(NULL, "x", &b) == ENOSYS, "NULL loader: ENOSYS");
	errno = 0;
	CHECK(bufOpen(&files, "no_such_file_for_test_loadbuf", &b) == ENOENT && errno == ENOENT, "missing file: ENOENT");
	{
		char  path[] = "test_loadbuf_XXXXXX";
		int   fd     = mkstemp(path);
		char *big    = spread('z', 200000, ""); /* more than the chunks of the file loader */

		CHECK(fd >= 0 && write(fd, big, 200000) == 200000, "write the big file");
		close(fd);
		CHECK(bufOpen(&files, path, &b) == 0 && b.size == 200000 && !memcmp(b.data, big, 200000), "the file loader reads 200000 bytes");
		bufClose(&b);
		CHECK(b.data == NULL && b.size == 0, "bufClose clears the buffer");
		unlink(path);
		free(big);
	}
	return check_summary("test_loadbuf");
}
