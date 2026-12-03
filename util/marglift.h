#ifndef MARGLIFT_H
#define MARGLIFT_H

/* Marginal queue-length distributions from a normalizing-constant recursion,
 * shared by progmom (gmom's basis) and progcomom (gcomom's basis).
 *
 * Fix a reference station k and let W' be the model with ONE copy of k
 * removed (the station disappears when mi_k = 1).  The unnormalized
 * probability that a given copy of k holds n jobs is
 *     F(N, n) = sum_{|j|=n} (n!/prod_r j_r!) prod_r L_kr^{j_r} G_{W'}(N - j)
 * (promom/README.md).  In generating-function form
 *     F(N, n) = [x^N] (L_k.x)^n G_{W'}(x) = n! [w^n] G_{W'}^{Z -> Z + w L_k}(N),
 * since e^{w L_k.x} is the generating function of a delay of think times
 * w L_k.  So the marginal is the polynomial in w of the normalizing
 * constant of W' with think times Z + w L_k, and any exact G recursion
 * yields it by carrying, for every quantity X it holds, the vector
 * X_n = n! [w^n] X, n = 0..Nt:
 *   - relations with coefficients free of Z (CE, queue removal, the
 *     demand terms of a PC) act on each X_n alone, so the coefficient
 *     matrices and their factorizations are those of W';
 *   - a term Z_s X becomes Z_s X_n + n L_ks X_{n-1}, the coupling of
 *     procomom/promom's recursion, read off as "Z_s -> Z_s + w L_ks";
 *   - X_n = 0 when n exceeds the total population of X.
 * n = 0 is the recursion of W' itself.
 *
 * This header holds the parts both solvers need: the model W', the exact
 * lattice convolution in this lifted form (the base levels of gmom and the
 * singular sub-models of gcomom), and the driver that fills the table
 * util/singular_marg.h expects, out[k*(Nt+1) + n] = F_k(N, n). */

#include <stdlib.h>
#include <string.h>
#include <gmp.h>
#include "util.h"

/* W': the model with one copy of station k removed.  Shares the demand rows,
 * N and Z of q (nothing here writes them); ml_wprime_free releases only what
 * it allocated.  The station disappears when mi_k = 1, so W' may have M = 0. */
static inline qnmodel* ml_wprime(const qnmodel* q, int k)
{
	qnmodel* w = (qnmodel*) calloc(1, sizeof(qnmodel));
	int j, a = 0;
	w->R = q->R; w->N = q->N; w->Z = q->Z; w->Nt = q->Nt; w->mden = 1;
	w->L = (mpz_t**) malloc((q->M ? q->M : 1) * sizeof(mpz_t*));
	w->mi = (int*) malloc((q->M ? q->M : 1) * sizeof(int));
	for (j = 0; j < q->M; j++) {
		int m = q->mi[j] - (j == k ? 1 : 0);
		if (m <= 0) continue;
		w->L[a] = q->L[j]; w->mi[a] = m; a++;
	}
	w->M = a;
	return w;
}

static inline void ml_wprime_free(qnmodel* w) { if (!w) return; free(w->L); free(w->mi); free(w); }

/* F_n(pop), n = 0..W-1, of nq single-server queues (demand rows dem[]) plus
 * a delay of think times Z + w Lk, by Buzen convolution over the box below
 * pop, in integers: with h(p) = G(p) prod_s p_s! (a polynomial in w),
 *   delay  h(p) = (Z_s + w Lk_s) h(p - 1_s),  s the first class with p_s > 0;
 *   queue  h(p) += sum_s L_js p_s h(p - 1_s),
 * then F_n = n! [w^n] h(pop) / prod_s pop_s!.  pop_s < 0 gives 0. */
static inline void ml_conv(mpq_t* out, int W, mpz_t** dem, int nq, const int* pop, mpz_t* Z, mpz_t* Lk, int r)
{
	int s, n, j;
	long bs = 1, i;
	for (n = 0; n < W; n++) mpq_set_ui(out[n], 0, 1);
	for (s = 0; s < r; s++) if (pop[s] < 0) return;
	long* rad = (long*) malloc((size_t)(r > 0 ? r : 1) * sizeof(long));
	for (s = 0; s < r; s++) { rad[s] = bs; bs *= pop[s] + 1; }
	if (W <= 0 || bs <= 0) { free(rad); return; }
	mpz_t* h = (mpz_t*) malloc((size_t)bs * (size_t)W * sizeof(mpz_t));
	for (i = 0; i < bs * W; i++) mpz_init(h[i]);
	int* p = (int*) malloc((size_t)(r > 0 ? r : 1) * sizeof(int));
	mpz_t t; mpz_init(t);
	mpz_set_ui(h[0], 1);
	for (i = 1; i < bs; i++) {   /* delay */
		long rem = i;
		for (s = r-1; s >= 0; s--) { p[s] = rem / rad[s]; rem %= rad[s]; }
		for (s = 0; s < r && p[s] == 0; s++) ;
		mpz_t* hp = h + (size_t)i*W; mpz_t* hq = h + (size_t)(i - rad[s])*W;
		for (n = 0; n < W; n++) {
			if (mpz_sgn(Z[s])) mpz_mul(hp[n], Z[s], hq[n]);
			if (n > 0 && mpz_sgn(Lk[s])) mpz_addmul(hp[n], Lk[s], hq[n-1]);
			Z_RED(hp[n]);
		}
	}
	for (j = 0; j < nq; j++)     /* queues, increasing population */
		for (i = 1; i < bs; i++) {
			long rem = i;
			for (s = r-1; s >= 0; s--) { p[s] = rem / rad[s]; rem %= rad[s]; }
			mpz_t* hp = h + (size_t)i*W;
			for (s = 0; s < r; s++) {
				if (p[s] == 0 || mpz_sgn(dem[j][s]) == 0) continue;
				mpz_t* hq = h + (size_t)(i - rad[s])*W;
#ifdef ZQ_SHIM_ACTIVE
				zp_t a = (zp_t)(((__uint128_t) mpz_fdiv_ui(dem[j][s], (unsigned long) ZP_P) * (zp_t) p[s]) % ZP_P);
				for (n = 0; n < W; n++) z_addmul_red(hp[n], a, hq[n]);
#else
				mpz_mul_ui(t, dem[j][s], p[s]);
				for (n = 0; n < W; n++) if (mpz_sgn(hq[n])) mpz_addmul(hp[n], t, hq[n]);
#endif
			}
		}
	{
		mpz_t den, f; mpz_init_set_ui(den, 1); mpz_init(f);
		for (s = 0; s < r; s++) { mpz_fac_ui(f, pop[s]); mpz_mul(den, den, f); }
		mpz_t* hp = h + (size_t)(bs-1)*W;
		for (n = 0; n < W; n++) {
			if (!mpz_sgn(hp[n])) continue;
			mpz_fac_ui(f, n);
			q_set_zmul_z(out[n], hp[n], f, den);
		}
		mpz_clear(den); mpz_clear(f);
	}
	mpz_clear(t);
	for (i = 0; i < bs * W; i++) mpz_clear(h[i]);
	free(h); free(p); free(rad);
}

/* The solver's lifted recursion on W' (M >= 1): dist[n] = F(N, n),
 * n = 0..W-1, W = Nt+1.  0 solved, 1 singular, 2 error. */
typedef int (*ml_solve_fn)(qnmodel* wp, mpz_t* Lk, int W, mpq_t* dist, void* ctx);

/* Every station's unnormalized per-copy marginal: the callback of
 * util/singular_marg.h (0 solved, 1 singular, 2 error).  A W' without
 * stations is a delay alone, and F is its convolution. */
static inline int ml_all(qnmodel* q, mpq_t* out, ml_solve_fn solve, void* ctx)
{
	int W, k, n, rc = 0;
	q->Nt = 0; for (k = 0; k < q->R; k++) q->Nt += q->N[k];
	W = q->Nt + 1;
	mpq_t* dist = (mpq_t*) malloc(W * sizeof(mpq_t));
	for (n = 0; n < W; n++) mpq_init(dist[n]);
	for (k = 0; k < q->M && rc == 0; k++) {
		for (n = 0; n < W; n++) mpq_set_ui(out[k*W + n], 0, 1);
		if (q->mi[k] <= 0) continue;
		qnmodel* wp = ml_wprime(q, k);
		if (wp->M == 0) ml_conv(dist, W, NULL, 0, q->N, q->Z, q->L[k], q->R);
		else rc = solve(wp, q->L[k], W, dist, ctx);
		ml_wprime_free(wp);
		if (rc == 0) for (n = 0; n < W; n++) mpq_set(out[k*W + n], dist[n]);
	}
	for (n = 0; n < W; n++) mpq_clear(dist[n]);
	free(dist);
	return rc;
}

/* Common output: tab is the normalized table, one row of W = Nt+1
 * probabilities per station (per copy).  -P prints the rows, -q the
 * station totals mi_k * mean (promom's conventions), neither a report. */
static inline void ml_print(const qnmodel* q, mpq_t* tab, int prob_output, int queue_output, const char* tier, const char* name, double secs)
{
	int M = q->M, W = q->Nt + 1, k, j;
	mpf_t fval; mpf_init(fval);
	if (!queue_output && !prob_output) {
		printf("========== Marginal Queue-Length Probabilities ==========\n");
		if (tier && strcmp(tier, "direct")) printf("\nSingular system, solved exactly via %s\n", tier);
	}
	for (k = 0; k < M; k++) {
		mpq_t Qk, term; mpq_init(Qk); mpq_init(term);
		mpq_t* p = tab + k*W;
		if (!queue_output && !prob_output) printf("\nStation %d:\n", k+1);
		for (j = 0; j < W; j++) {
			if (mpq_sgn(p[j])) { mpq_set_si(term, j, 1); mpq_mul(term, term, p[j]); mpq_add(Qk, Qk, term); }
			mpf_set_q(fval, p[j]);
			if (prob_output) { printf("%.15e", mpf_get_d(fval)); if (j < W-1) printf(" "); }
			else if (!queue_output) {
				double pv = mpf_get_d(fval);
				if (pv > 1e-20 || j <= 5) printf("  P(n_%d = %d) = %.15e\n", k+1, j, pv);
			}
		}
		if (prob_output) printf("\n");
		mpq_set_si(term, q->mi[k], 1); mpq_mul(Qk, Qk, term);
		mpf_set_q(fval, Qk);
		if (queue_output)       printf("%.15e\n", mpf_get_d(fval));
		else if (!prob_output)  printf("  Q[%d] = %.15e\n", k+1, mpf_get_d(fval));
		mpq_clear(Qk); mpq_clear(term);
	}
	mpf_clear(fval);
	if (!queue_output && !prob_output) {
		printf("\n=========================================================\n");
		printf("Elapsed time (%s): %g s\n", name, secs);
	}
}

#endif
