/* The --mod mode of the normalizing-constant solvers (gmom, gcomom): the
 * solver's own image (modimg.h) driven by moddrv.c, output as without
 * --mod (and as mom's, ca's) for the same flags.  The solver's main()
 * hands over to MD_MAIN when --mod is given.  Compiled once per solver with
 *   -DMD_NAME='"gcomom"' -DMD_LABEL='"gCoMoM (modular)"' -DMD_IMAGE=gcomom_image -DMD_MAIN=gcomom_modmain
 *   -DMD_BMAX=0|1 (accept --bmax)  -DMD_NEED_R2=0|1 (gmom needs R >= 2) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <sys/time.h>
#include <gmp.h>
#include "util.h"
#include "singular.h"
#include "moddrv.h"

int MD_IMAGE(qnmodel* q, zp_t p, zp_t* res, const mi_opts* o);

static double wallclock(void) { struct timeval tv; gettimeofday(&tv, NULL); return tv.tv_sec + 1e-6*tv.tv_usec; }
static void put_double(const mpq_t q, mpf_t f) { mpf_set_q(f, q); printf("%.15e", mpf_get_d(f)); }

/* X_r = G(N-1_r)/G and Q_kr = m_k L_kr G^{+k}(N-1_r)/G */
static void measure(qnmodel* q, mpq_t* ex, int k, int r, mpq_t out)
{
	int R = q->R;
	if (k < 0) { mpq_div(out, ex[1+r], ex[0]); return; }
	if (mpz_sgn(q->L[k][r]) == 0 || q->mi[k] == 0) { mpq_set_ui(out, 0, 1); return; }
	mpq_t w; mpq_init(w);
	mpq_div(out, ex[SG_IDX_GK(R,k,r)], ex[0]);
	mpq_set_z(w, q->L[k][r]); mpq_mul(out, out, w);
	qn_mult(w, q, k, 0); mpq_mul(out, out, w);
	mpq_clear(w);
}

static void usage(const char* p)
{
	printf("Usage: %s --mod [options] model.qn\n", p);
	printf("  %s --mod: the same recursion replayed modulo word-size primes, then CRT and\n", MD_NAME);
	printf("  rational reconstruction (modimg/README.md); output as without --mod.\n");
	printf("  -l           log of the normalizing constant\n");
	printf("  -e           exact normalizing constant (numerator, denominator)\n");
	printf("  -g           normalizing constant as a double\n");
	printf("  -t           throughputs X_r\n");
	printf("  -q           mean queue lengths Q_kr, one row per station\n");
	printf("  -d           all metrics as exact rationals\n");
	printf("  -X, --no-perturb  fail on a singular system instead of the exact fallback\n");
	if (MD_BMAX) printf("  --bmax B     maximum branching factor, as in gmom (default 1)\n");
	md_usage_opts();
	printf("  -h           this help\n");
}

int MD_MAIN(int argc, char** argv)
{
	bool lo = false, eo = false, go = false, to = false, qo = false, dbg = false, nop = false;
	char* file = NULL;
	md_ctx C; md_init(&C, MD_IMAGE, MD_NAME, 0);
	for (int i = 1; i < argc; i++) {
		const char* a = argv[i];
		if (!strcmp(a, "-l")) lo = true;
		else if (!strcmp(a, "-e")) eo = true;
		else if (!strcmp(a, "-g")) go = true;
		else if (!strcmp(a, "-t")) to = true;
		else if (!strcmp(a, "-q")) qo = true;
		else if (!strcmp(a, "-d")) dbg = true;
		else if (!strcmp(a, "-X") || !strcmp(a, "--no-perturb")) nop = true;
		else if (!strcmp(a, "--mod")) ;
		else if (!strcmp(a, "-h") || !strcmp(a, "--help")) { usage(argv[0]); return 0; }
		else if (!MD_BMAX && !strcmp(a, "--bmax")) { fprintf(stderr, "%s: unknown option %s\n", MD_NAME, a); return 1; }
		else if (md_parse_opt(&C, argc, argv, &i)) ;
		else if (a[0] == '-') { fprintf(stderr, "%s: unknown option %s\n", MD_NAME, a); usage(argv[0]); return 1; }
		else file = argv[i];
	}
	if (!file) { usage(argv[0]); return 1; }
	double t0 = wallclock();
	qn_allow_rational_mi = 1;
	qnmodel* q = readmodel(file);
	if (!q) { fprintf(stderr, "%s: cannot read %s\n", MD_NAME, file); return 1; }
	qn_require_closed(q, MD_NAME, 0);
	if (q->isLD) { fprintf(stderr, "%s: load-dependent stations are not supported\n", MD_NAME); return 1; }
	int R = q->R, M = q->M, nres = SG_NRES(q);
	if (MD_NEED_R2 && R < 2) { fprintf(stderr, "%s requires at least two classes\n", MD_NAME); return 1; }
	for (int r = 0; r < R; r++) {
		if (q->N[r] == 0 || mpz_sgn(q->Z[r])) continue;
		bool dem = false;
		for (int k = 0; k < M; k++) if (q->mi[k] > 0 && mpz_sgn(q->L[k][r])) { dem = true; break; }
		if (!dem) {
			fprintf(stderr, "%s: class %d has %d jobs but no think time and no demand at any station:\n"
			                "  G = 0 and the performance measures are undefined\n", MD_NAME, r+1, q->N[r]);
			return 1;
		}
	}
	sg_qn_fix_nt(q);
	mpq_t* ex = sg_mpq_arr(nres);
	char tier[256] = "";
	int rc = md_solve(q, ex, &C);
	if (rc == 2) return 1;
	if (rc == 1) {
		if (nop) { fprintf(stderr, "%s: singular system and -X given; no exact answer\n", MD_NAME); return 1; }
		sg_ops ops = { md_solve, NULL, &C, "" };
		rc = sg_solve_tiered(q, ex, tier, sizeof tier, &ops, 1);
		if (rc != 0) {
			fprintf(stderr, "%s: singular system, and every exact fallback failed (other class orders,\n"
			                "merged stations or classes, interpolation).  bin/ca solves any well-posed model.\n", MD_NAME);
			return 1;
		}
		fprintf(stderr, "%s: singular system, solved exactly via %s\n", MD_NAME, tier);
	}
	if (C.stats) md_report(&C);
	mpf_t f; mpf_init(f);
	mpq_t v, tot; mpq_init(v); mpq_init(tot);
	bool report = !lo && !eo && !go && !to && !qo;
	if (lo) printf("%.15e\n", mpq_log(ex[0]));
	else if (eo) gmp_printf("%Zd\n%Zd\n", mpq_numref(ex[0]), mpq_denref(ex[0]));
	else if (go) { put_double(ex[0], f); printf("\n"); }
	else if (to) for (int r = 0; r < R; r++) { measure(q, ex, -1, r, v); if (dbg) gmp_printf("%Qd\n", v); else { put_double(v, f); printf("\n"); } }
	else if (qo) for (int k = 0; k < M; k++) {
		for (int r = 0; r < R; r++) { measure(q, ex, k, r, v); if (dbg) gmp_printf("%Qd", v); else put_double(v, f); if (r < R-1) printf(" "); }
		printf("\n");
	}
	else if (report) {
		if (tier[0]) printf("\nSingular system, solved exactly via %s\n", tier);
		printf("\n========== Performance Metrics ==========\n");
		if (dbg) gmp_printf("G = %Qd\n", ex[0]);
		else { printf("G = "); put_double(ex[0], f); printf("\n"); printf("log(G) = %.15e\n", mpq_log(ex[0])); }
		printf("\nX (throughputs):\n");
		for (int r = 0; r < R; r++) {
			measure(q, ex, -1, r, v);
			if (dbg) gmp_printf("X[%d] = %Qd\n", r+1, v); else { printf("X[%d] = ", r+1); put_double(v, f); printf("\n"); }
		}
		printf("\nQ (mean queue lengths):\n");
		for (int k = 0; k < M; k++) {
			printf("Q[%d] =", k+1); mpq_set_ui(tot, 0, 1);
			for (int r = 0; r < R; r++) {
				measure(q, ex, k, r, v); mpq_add(tot, tot, v);
				if (dbg) gmp_printf("\t%Qd", v); else { printf("\t"); put_double(v, f); }
			}
			if (dbg) gmp_printf("\t(total: %Qd)\n", tot); else { printf("\t(total: "); put_double(tot, f); printf(")\n"); }
		}
		printf("=========================================\n");
		printf("Elapsed time (%s): %.6f s\n", MD_LABEL, wallclock() - t0);
	}
	mpq_clear(v); mpq_clear(tot); mpf_clear(f);
	sg_mpq_arr_free(ex, nres);
	return 0;
}
