/* ------- file: -------------------------- gen_g2tables.c ---------

   Generator of the tables of bezier3_g2_moments (src/transfer/bezier_g2.c, N-91).
   Not part of the library; built only with -DRH_BUILD_G2GEN=ON.

   The moments of the G2 step, c1 = int_0^h D e^-u du and c2 = int_0^h D^2 e^-u du
   (D = 1 - t, see bezier_g2.c), are fitted in the form

	   F1(h, L) = c1 (1 + h)^2 / h,    F2(h, L) = c2 (1 + h)^3 / h,

   which are smooth and O(1) for h -> 0 and h -> infinity, and 1 - e^-h in the
   form G(h) = (1 - e^-h) (1 + h) / h.

   A table covers |L| <= lmax and 0 <= h < hmax, in nlc uniform cells in L and
   nz uniform cells in z = h / (H0 + h). In each cell F1 and F2 are Chebyshev
   interpolants of degree dz (in the local xi, from z) and dl (in the local eta,
   from L) at first-kind nodes (dz = dl = deg), values from g2_exact (long
   double); the Chebyshev coefficients with p + q > deg are dropped (total degree
   deg) and the rest is converted to monomials in xi and eta. G is a polynomial of degree dg
   in xi per z cell. Each cell is a pure function of its inputs: the output does
   not depend on the number of threads.

   usage:  gen_g2tables CONFIG OUT.c
   CONFIG: lines  table NAME lmax X nlc N hmax X H0 X nz N deg N dg N
   (# starts a comment). The layout of the output is documented in bezier_g2.c.

	   --------------------------                      ----------RH-- */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "g2_exact.h"

#define MAXT   4
#define MAXDEG 20

typedef long double ld;

typedef struct {
	char    name[32];
	double  lmax, hmax, H0;
	int     nlc, nz, dz, dl, dg, td;
	double  zlo, zhi, dzc;
	double *coef;  /* [(iz * nlc + iL) * nt + t][2], t over the kept terms */
	double *gcoef; /* [iz][dg + 1] */
	int     nt;
	double  tail[2]; /* largest dropped Chebyshev coefficient of F1, F2 (diagnostic) */
} table_t;

static ld tcoef[MAXDEG + 2][MAXDEG + 2]; /* T_p(x) = sum_i tcoef[p][i] x^i */

static void init_t(void)
{
	int p, i;

	memset(tcoef, 0, sizeof tcoef);
	tcoef[0][0] = 1;
	tcoef[1][1] = 1;
	for (p = 2; p <= MAXDEG; p++)
		for (i = 0; i <= MAXDEG; i++) tcoef[p][i] = (i > 0 ? 2 * tcoef[p - 1][i - 1] : 0) - tcoef[p - 2][i];
}

static int keep(const table_t *t, int i, int j)
{
	return i + j <= t->td;
}

/* --- Chebyshev coefficients A[p][q] of F[a][b] (values at the first-kind nodes) -- */

static void cheb_coeffs(int nzn, int nln, ld F[MAXDEG + 1][MAXDEG + 1], ld A[MAXDEG + 1][MAXDEG + 1])
{
	int p, q, a, b;

	for (p = 0; p < nzn; p++)
		for (q = 0; q < nln; q++) {
			ld sm = 0;

			for (a = 0; a < nzn; a++)
				for (b = 0; b < nln; b++)
					sm += F[a][b] * cosl(G2X_PI * p * (a + 0.5L) / nzn) * cosl(G2X_PI * q * (b + 0.5L) / nln);
			sm *= (2.0L / nzn) * (2.0L / nln);
			if (p == 0) sm *= 0.5L;
			if (q == 0) sm *= 0.5L;
			A[p][q] = sm;
		}
}

static void fit_cell(table_t *t, long c, double tail[2])
{
	int    nzn = t->dz + 1, nln = t->dl + 1, a, b, p, q, m, ii, jj, n;
	int    iz = (int) (c / t->nlc), iL = (int) (c % t->nlc);
	double dLc = 2 * t->lmax / t->nlc;
	ld     F[2][MAXDEG + 1][MAXDEG + 1], A[MAXDEG + 1][MAXDEG + 1];

	for (a = 0; a < nzn; a++)
		for (b = 0; b < nln; b++) {
			ld xi = cosl(G2X_PI * (a + 0.5L) / nzn), eta = cosl(G2X_PI * (b + 0.5L) / nln);
			ld z = t->zlo + (iz + 0.5L * (xi + 1)) * t->dzc, h = t->H0 * z / (1 - z);
			ld L = -t->lmax + (iL + 0.5L * (eta + 1)) * dLc, M[3], hh;

			g2_exact((double) h, (double) L, M, NULL);
			hh         = (double) h;
			F[0][a][b] = (0.5L * M[1] + M[0]) * (1 + hh) * (1 + hh) / hh;
			F[1][a][b] = M[0] * (1 + hh) * (1 + hh) * (1 + hh) / hh;
		}
	for (m = 0; m < 2; m++) {
		cheb_coeffs(nzn, nln, F[m], A);
		for (p = 0; p < nzn; p++)
			for (q = 0; q < nln; q++)
				if (!keep(t, p, q)) {
					if (fabsl(A[p][q]) > tail[m]) tail[m] = (double) fabsl(A[p][q]);
					A[p][q] = 0;
				}
		/* monomial coefficients in xi (index ii) and eta (jj), in the order of the layout */
		n = 0;
		for (ii = t->dz; ii >= 0; ii--)
			for (jj = t->dl; jj >= 0; jj--) {
				ld sm = 0;

				if (!keep(t, ii, jj)) continue;
				for (p = ii; p < nzn; p++)
					for (q = jj; q < nln; q++) sm += A[p][q] * tcoef[p][ii] * tcoef[q][jj];
				t->coef[((size_t) c * t->nt + n) * 2 + m] = (double) sm;
				n++;
			}
	}
}

static void fit_g(table_t *t)
{
	int iz, a, p, ii, ng = t->dg + 1;

	for (iz = 0; iz < t->nz; iz++) {
		ld Fv[MAXDEG + 1], Ac[MAXDEG + 1];

		for (a = 0; a < ng; a++) {
			ld xi = cosl(G2X_PI * (a + 0.5L) / ng), z = t->zlo + (iz + 0.5L * (xi + 1)) * t->dzc, hh = t->H0 * z / (1 - z);

			Fv[a] = -expm1l(-hh) * (1 + hh) / hh;
		}
		for (p = 0; p < ng; p++) {
			ld sm = 0;

			for (a = 0; a < ng; a++) sm += Fv[a] * cosl(G2X_PI * p * (a + 0.5L) / ng);
			sm *= 2.0L / ng;
			if (p == 0) sm *= 0.5L;
			Ac[p] = sm;
		}
		for (ii = 0; ii < ng; ii++) {
			ld sm = 0;

			for (p = ii; p < ng; p++) sm += Ac[p] * tcoef[p][ii];
			t->gcoef[iz * ng + ii] = (double) sm;
		}
	}
}

static void fit_table(table_t *t)
{
	long ncell = (long) t->nz * t->nlc;
	int  i, j;

	t->zlo = 0.0;
	t->zhi = t->hmax / (t->H0 + t->hmax);
	t->dzc = (t->zhi - t->zlo) / t->nz;
	t->nt  = 0;
	for (i = 0; i <= t->dz; i++)
		for (j = 0; j <= t->dl; j++)
			if (keep(t, i, j)) t->nt++;
	t->coef    = calloc((size_t) ncell * t->nt * 2, sizeof(double));
	t->gcoef   = calloc((size_t) t->nz * (t->dg + 1), sizeof(double));
	t->tail[0] = t->tail[1] = 0.0;
#pragma omp parallel
	{
		double tl[2] = {0.0, 0.0};
		long   cc;
		int    m;

#pragma omp for schedule(dynamic, 1)
		for (cc = 0; cc < ncell; cc++) fit_cell(t, cc, tl);
#pragma omp critical
		{
			for (m = 0; m < 2; m++)
				if (tl[m] > t->tail[m]) t->tail[m] = tl[m];
		}
	}
	fit_g(t);
}

/* --- Output: the layout is documented in bezier_g2.c; one number per line,
	   which clang-format leaves alone -- ----------------------------- */

static void emit_table(FILE *f, const table_t *t)
{
	long ncell = (long) t->nz * t->nlc, c;
	int  n, k, ng = t->dg + 1, iz;

	fprintf(f, "const double bezier3_g2_%s_c[%ld] = {\n", t->name, ncell * t->nt * 2);
	for (c = 0; c < ncell; c++)
		for (n = 0; n < t->nt; n++)
			for (k = 0; k < 2; k++) fprintf(f, "\t%.17g,\n", t->coef[((size_t) c * t->nt + n) * 2 + k]);
	fprintf(f, "};\n\nconst double bezier3_g2_%s_g[%d] = {\n", t->name, t->nz * ng);
	for (iz = 0; iz < t->nz; iz++)
		for (k = 0; k < ng; k++) fprintf(f, "\t%.17g,\n", t->gcoef[iz * ng + k]);
	fprintf(f, "};\n");
}

static int read_config(const char *path, table_t *tab, int *ntab, char *text, size_t textsize)
{
	FILE *cf = fopen(path, "r");
	char  line[512];

	if (!cf) {
		perror(path);
		return 1;
	}
	text[0] = '\0';
	*ntab   = 0;
	while (fgets(line, sizeof line, cf)) {
		char key[32];

		if (sscanf(line, "%31s", key) != 1 || key[0] == '#') continue;
		if (!strcmp(key, "table")) {
			table_t *t = &tab[*ntab];

			if (*ntab >= MAXT || sscanf(line, "%*s %31s lmax %lf nlc %d hmax %lf H0 %lf nz %d deg %d dg %d", t->name, &t->lmax, &t->nlc, &t->hmax, &t->H0, &t->nz, &t->td, &t->dg) != 8 ||
				t->td > MAXDEG || t->dg > MAXDEG) {
				fprintf(stderr, "bad table line: %s", line);
				fclose(cf);
				return 1;
			}
			t->dz = t->dl = t->td;
			(*ntab)++;
			if (strlen(text) + strlen(line) + 1 < textsize) strcat(text, line);
		}
	}
	fclose(cf);
	return *ntab > 0 ? 0 : 1;
}

int main(int argc, char **argv)
{
	table_t tab[MAXT];
	char    text[2048];
	int     ntab, k;
	FILE   *f;

	if (argc < 3) {
		fprintf(stderr, "usage: gen_g2tables CONFIG OUT.c\n");
		return 1;
	}
	if (read_config(argv[1], tab, &ntab, text, sizeof text)) return 1;
	init_t();
	gx_init();
	for (k = 0; k < ntab; k++) {
		fit_table(&tab[k]);
		printf("%s: lmax %g nlc %d hmax %g H0 %g nz %d dz %d dl %d dg %d td %d: %d terms per cell; dropped Chebyshev tail F1 %.2e F2 %.2e\n", tab[k].name, tab[k].lmax, tab[k].nlc, tab[k].hmax, tab[k].H0,
			   tab[k].nz, tab[k].dz, tab[k].dl, tab[k].dg, tab[k].td, tab[k].nt, tab[k].tail[0], tab[k].tail[1]);
	}
	f = fopen(argv[2], "w");
	if (!f) {
		perror(argv[2]);
		return 1;
	}
	fprintf(f, "/* ------- file: -------------------------- bezier_g2_tables.c ---------\n\n");
	fprintf(f, "\t   GENERATED by tools/g2tables/gen_g2tables.c (N-91): do not edit.\n");
	fprintf(f, "\t   Regenerate: see tools/g2tables/README.md. Configuration:\n\n");
	{
		char *p = text, *e;

		while ((e = strchr(p, '\n'))) {
			fprintf(f, "\t\t   %.*s\n", (int) (e - p), p);
			p = e + 1;
		}
	}
	fprintf(f, "\n\t   Layout and use: bezier_g2.c.\n\n\t   --------------------------                      ----------RH-- */\n\n");
	fprintf(f, "#include \"bezier_g2_tables.h\"\n\n");
	for (k = 0; k < ntab; k++) {
		if (k) fprintf(f, "\n");
		emit_table(f, &tab[k]);
	}
	if (fclose(f)) {
		perror(argv[2]);
		return 1;
	}
	return 0;
}
