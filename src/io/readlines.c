/* ------- file: -------------------------- readlines.c -------------

	   Version:       rh2.0
	   Author:        Han Uitenbroek (huitenbroek@nso.edu)
	   Last modified: Thu Dec  9 11:43:18 1999 --

	   --------------------------                      ----------RH-- */

/* --- Lines of the formatted input files, for the readers of rh_io
	   (B-106: they moved here from getline.c, which the core keeps for
	   UpperCase, checkNread and copyToken: no file operation).
	   --                                              -------------- */

#include <stdio.h>
#include <string.h>

#include "rh.h"
#include "error.h"
#include "inputs.h"

/* --- Global variables --                             -------------- */

/* ------- begin -------------------------- getLineOrEOF.c ---------- */

/* --- The number of the line that starts at the byte offset of the
	   stream, counted from the start of the file; 0 if the stream
	   cannot be rewound. Called on the error path only: it leaves the
	   stream at that line -- --------------------------------------- */

static long lineNumberAt(FILE *inputFile, long offset)
{
	long number = 1;
	int  c;

	if (offset < 0 || fseek(inputFile, 0L, SEEK_SET) != 0) return 0;
	while (offset-- > 0 && (c = fgetc(inputFile)) != EOF)
		if (c == '\n') number++;
	return number;
}

#define WHITE " \t\n\v\f\r"

rh_status getLineOrEOF(RHState *rh, FILE *inputFile, const char *file, const char *commentChar,
					   char *line, int *length)
{
	size_t n, count;
	int    c;

	/* --- Reads (into char array line, MAX_LINE_SIZE) inputFile till
		   first line that does not start with commentChar and gives
		   its length in *length (NULL: not wanted), or EOF at end of
		   file. Empty lines are also ignored. A line has at most
		   MAX_LINE_SIZE - 1 characters (not counting the newline; a
		   CR before it counts): a longer one that is a comment, or
		   white space only, is skipped whole, any other is an error
		   that names the file (file, as the caller opened it), the
		   line and the limit (B-106: it was split without a message,
		   and its rest parsed as another line). The last line of a
		   file need not end with a newline. A NUL in a line ends it
		   for the caller, as it did with fgets and strlen: the line is
		   read by character, so that its length is the characters
		   read, not what strlen finds --- ------------------------ */

	if (length != NULL) *length = EOF;
	for (;;) {
		count = 0;
		while (count < MAX_LINE_SIZE - 1 && (c = fgetc(inputFile)) != EOF) {
			line[count++] = (char) c;
			if (c == '\n') break;
		}
		line[count] = '\0';
		if (count == 0) return RH_OK;
		n = strlen(line);

		/* --- No newline within the buffer: the line may still end
			   right after it (at the newline, or the end of the file) -- */

		if (line[count - 1] != '\n' && count == MAX_LINE_SIZE - 1) {
			c = fgetc(inputFile);
			if (c != '\n' && c != EOF) {
				long extra = 0; /* characters read after the buffer and c */
				int  blank = (*line != *commentChar) && strspn(line, WHITE) == n && n == count &&
							c != '\0' && strchr(WHITE, c) != NULL;

				if (*line == *commentChar || blank) {
					/* a comment or a blank line of any length: skip the rest */

					while (blank && (c = fgetc(inputFile)) != '\n' && c != EOF) {
						extra++;
						if (c == '\0' || strchr(WHITE, c) == NULL) blank = 0;
					}
					if (*line == *commentChar)
						while (c != '\n' && c != EOF) c = fgetc(inputFile);
					if (*line == *commentChar || blank) continue;
				}

				/* the line began count + 1 + extra characters before here */

				{
					long pos    = ftell(inputFile);
					long number = (pos < 0) ? 0 : lineNumberAt(inputFile, pos - (long) count - 1 - extra);

					if (number > 0)
						return Fail(rh, RH_E_DATA, "getLine",
									"%s, line %ld: the line is longer than the %d characters that are read",
									file, number, MAX_LINE_SIZE - 1);
					return Fail(rh, RH_E_DATA, "getLine",
								"%s: a line is longer than the %d characters that are read", file,
								MAX_LINE_SIZE - 1);
				}
			}
		}
		if (*line != *commentChar && strspn(line, WHITE) < n) {
			if (length != NULL) *length = (int) n;
			return RH_OK;
		}
	}
}
/* ------- end ---------------------------- getLineOrEOF.c ---------- */

/* ------- begin -------------------------- getLine.c --------------- */

rh_status getLine(RHState *rh, FILE *inputFile, const char *file, const char *commentChar, char *line)
{
	/* --- As getLineOrEOF, for a line that must be there: the end of
		   the file is an error (Q-56) --                -------------- */

	int       length;
	rh_status status = getLineOrEOF(rh, inputFile, file, commentChar, line, &length);

	if (status != RH_OK) return status;
	if (length == EOF)
		return Fail(rh, RH_E_DATA, "getLine", "Reached end of input file %s before all data was read", file);
	return RH_OK;
}
/* ------- end ---------------------------- getLine.c --------------- */
