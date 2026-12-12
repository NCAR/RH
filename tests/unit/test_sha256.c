/* ------- file: -------------------------- test_sha256.c -----------

	   The vendored SHA-256 (third_party/sha256, Q-98) against the
	   FIPS 180-2 vectors: "abc", the empty message, the 448-bit
	   message, one million "a"; and the same message fed in pieces of
	   other sizes than the block (the buffering of sha256_update).
	   --                                              -------------- */

#include <stdio.h>
#include <string.h>

#include "sha256.h"
#include "check.h"

static void hex(const BYTE h[SHA256_BLOCK_SIZE], char out[65])
{
	for (int n = 0; n < SHA256_BLOCK_SIZE; n++) sprintf(out + 2 * n, "%02x", h[n]);
}

static void digest(const char *msg, size_t len, size_t piece, char out[65])
{
	SHA256_CTX c;
	BYTE       h[SHA256_BLOCK_SIZE];

	sha256_init(&c);
	for (size_t at = 0; at < len; at += piece) sha256_update(&c, (const BYTE *) msg + at, (len - at < piece) ? len - at : piece);
	sha256_final(&c, h);
	hex(h, out);
}

int main(void)
{
	char        d[65];
	const char *m448 = "abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq";
	static char million[1000000];

	digest("abc", 3, 3, d);
	CHECK(!strcmp(d, "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad"), "abc: %s", d);
	digest("", 0, 1, d);
	CHECK(!strcmp(d, "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"), "empty: %s", d);
	digest(m448, strlen(m448), strlen(m448), d);
	CHECK(strlen(m448) == 56 && !strcmp(d, "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"), "448 bits: %s", d);
	digest(m448, strlen(m448), 7, d);
	CHECK(!strcmp(d, "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1"), "448 bits in pieces of 7: %s", d);
	memset(million, 'a', sizeof million);
	digest(million, sizeof million, sizeof million, d);
	CHECK(!strcmp(d, "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"), "a x 10^6: %s", d);
	digest(million, sizeof million, 63, d);
	CHECK(!strcmp(d, "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0"), "a x 10^6 in pieces of 63: %s", d);
	return check_summary("test_sha256");
}
