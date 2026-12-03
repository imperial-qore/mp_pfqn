/* progmom - marginal queue-length probabilities on gmom's basis.
 *
 * gmom's divide-and-conquer recursion, MoM(Bmax) (gmom/main.c, setupb.c,
 * gmom/README.md), carried with the extra index n of util/marglift.h: for
 * reference station k it runs on W' (one copy of k removed), and every basis
 * vector X becomes the vectors X_n = n! [w^n] X of the model with think
 * times Z + w L_k, n = 0..Nt.
 *
 * setupb's level system of a sub-model is A x = B v' + D v1 + (GCE child
 * terms), with the class-r constraint v1 = (E v + F v1') / n_r giving level
 * l-1.  A, B and E hold demands only; the think times sit in D (classes
 * s < r) and F (class r), linearly.  So the lifted system is, per n,
 *     A x_n = B v'_n + D v1_n + n D1 v1_{n-1} + (child terms)_n
 *     v1_n  = (E v_n + F v1'_n + n F1 v1'_{n-1}) / n_r
 * with D1 = D(Z + L_k) - D(Z), F1 likewise: setupb is simply called a
 * second time with think times Z + L_k.  A^T A and its factorization are
 * gmom's on W', reused for every n.  The lower replica levels of the full
 * model are always carried (the descent's Z_s = 0 identity does not hold
 * for the lifted think times), and level 0 at N gives F(N, n), the
 * unnormalized probability that a copy of station k holds n jobs.  Base
 * levels come from the lifted lattice convolution of util/marglift.h.
 * A singular system is solved by util/singular_marg.h, as in promom. */

#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include <string.h>
#include <sys/time.h>
#include <gmp.h>
#include <gmpla.h>
#include "gmom.h"
#include "lvtab.h"
#include "singular_marg.h"
#include "marglift.h"
#ifdef _OPENMP
#include <omp.h>
#endif

struct rusage ruse;
static int NTHREADS = 1;     /* -j: sub-models with the same copy count in parallel */
static int BMAX = 1;         /* --bmax */
static bool STATS = false;
static int PW = 1;           /* n = 0..PW-1, set per solve */
static mpz_t* LK = NULL;     /* reference demands, per solve */

static double wallclock(void) { struct timeval tv; gettimeofday(&tv, NULL); return tv.tv_sec + 1e-6*tv.tv_usec; }

/* ---- lifted vectors: PW mpq vectors of one length --------------------- */
typedef mpq_vec_t* mvec;
static mpq_vec_t vnew(int n) { return mpq_vec(n, 0, 1); }
static void vfree(mpq_vec_t v, int n) { int i; if (!v) return; for (i = 0; i < n+1; i++) mpq_clear(v[i]); free(v); }
static mvec mv_new(int len) { int m; mvec v = (mvec) malloc(PW * sizeof(mpq_vec_t)); for (m = 0; m < PW; m++) v[m] = vnew(len); return v; }
static void mv_free(mvec v, int len) { int m; if (!v) return; for (m = 0; m < PW; m++) vfree(v[m], len); free(v); }
static void mv_copy(mvec d, mvec s, int len) { int m, i; for (m = 0; m < PW; m++) for (i = 0; i < len; i++) mpq_set(d[m][i], s[m][i]); }

/* rop[nrows] += c * A[nrows x ncols] * v  (c = NULL: 1) */
static void matvec_acc(mpq_vec_t rop, mpq_mat_t A, int nrows, int ncols, mpq_vec_t v, const mpq_t c)
{
	int i, j; mpq_t t, acc; mpq_init(t); mpq_init(acc);
	for (i = 0; i < nrows; i++) {
		mpq_set_ui(acc, 0, 1);
		for (j = 0; j < ncols; j++)
			if (mpq_sgn(A[i][j]) && mpq_sgn(v[j])) { mpq_mul(t, A[i][j], v[j]); mpq_add(acc, acc, t); }
		if (!mpq_sgn(acc)) continue;
		if (c) mpq_mul(acc, acc, c);
		mpq_add(rop[i], rop[i], acc);
	}
	mpq_clear(t); mpq_clear(acc);
}

/* rop[ncols] = A^T[ncols x nrows] * v[nrows] */
static void tvec_rect(mpq_vec_t rop, mpq_mat_t A, int nrows, int ncols, mpq_vec_t v)
{
	int i, j; mpq_t t; mpq_init(t);
	for (j = 0; j < ncols; j++) {
		mpq_set_si(rop[j], 0, 1);
		for (i = 0; i < nrows; i++)
			if (mpq_sgn(A[i][j]) && mpq_sgn(v[i])) { mpq_mul(t, A[i][j], v[i]); mpq_add(rop[j], rop[j], t); }
	}
	mpq_clear(t);
}

static void matfree(mpq_mat_t A, int nr, int nc)
{
	int i, j;
	if (!A) return;
	for (i = 0; i < nr+1; i++) { for (j = 0; j < nc+1; j++) mpq_clear(A[i][j]); free(A[i]); }
	free(A);
}

/* LU of A^T A, once per (sub-model, class), as in gmom */
typedef struct { mpq_mat_t AtA; int* indx; int ncols; } nfact;

static void nfact_free(nfact* f)
{
	if (!f) return;
	matfree(f->AtA, f->ncols, f->ncols); free(f->indx); free(f);
}

/* NULL on a singular A^T A */
static nfact* nfact_new(mpq_mat_t A, int nrows, int ncols)
{
	nfact* f = (nfact*) malloc(sizeof(nfact));
	f->ncols = ncols;
	f->AtA = mpq_matzeros(ncols, ncols);
	mpq_mattransmul(f->AtA, A, A, nrows, ncols);
	f->indx = mpq_ludcmp(f->AtA, ncols);
	if (!f->indx) { f->indx = (int*) malloc(sizeof(int)); nfact_free(f); return NULL; }
	return f;
}

/* x = (A^T A)^{-1} A^T rhs, into x[ncols] */
static void nfact_solve(nfact* f, mpq_mat_t A, int nrows, mpq_vec_t rhs, mpq_vec_t x)
{
	tvec_rect(x, A, nrows, f->ncols, rhs);
	mpq_lubksb(f->AtA, x, f->ncols, f->indx);
}

/* lifted G of stations q[0..d-1] with en[j] + combo[j] copies each, at pop:
 * entry e of every v[n] */
static void base_lift(mvec v, int e, mpz_t** L, const int* q, int d, const int* en, const int* combo, int r, const int* pop, mpz_t* Z)
{
	int j, c = 0, nq = 0, m;
	for (j = 0; j < d; j++) nq += en[j] + combo[j];
	mpz_t** dem = (mpz_t**) malloc((nq ? nq : 1) * sizeof(mpz_t*));
	for (j = 0; j < d; j++) { int t; for (t = 0; t < en[j] + combo[j]; t++) dem[c++] = L[q[j]]; }
	mpq_t* out = (mpq_t*) malloc(PW * sizeof(mpq_t));
	for (m = 0; m < PW; m++) mpq_init(out[m]);
	ml_conv(out, PW, dem, nq, pop, Z, LK, r);
	for (m = 0; m < PW; m++) { mpq_set(v[m][e], out[m]); mpq_clear(out[m]); }
	free(out); free(dem);
}

static void oner(int* pop, const int* nvec, int r, int s)
{
	int c; for (c = 0; c < r; c++) pop[c] = nvec[c];
	if (s >= 1) pop[s-1] -= 1;
}

static int popsum(const int* nvec, int r) { int c, t = 0; for (c = 0; c < r; c++) t += nvec[c]; return t < PW-1 ? t : PW-1; }

/* ---- model tree (gmom's, integer multiplicities) ---------------------- */
typedef struct {
	int d, ntag, Bc, tot;
	int* v; int* q; int* en; int* tagpos; int* cdrop; int* child; int* clevel;
	int l;
	mvec vl, vl1; int lenl, lenl1;
	mvec pvl, pvl1; int lenp, lenp1;   /* both at n-1_r */
	LSB* ls; LSB* ls1;   /* ls1->D, ls1->F: the w-coefficients D1, F1 */
	nfact* fa;
} gmodel;

typedef struct { gmodel* m; int n; } gtree;

static int gm_lev(const gmodel* g, int r) { int v = r - g->Bc; return v < 1 ? 1 : v; }

static gtree* gtree_new(int M, int bmax, const int* mi)
{
	gtree* T = (gtree*) calloc(1, sizeof(gtree));
	int cap = 16, i, c, a, j, k;
	T->m = (gmodel*) calloc(cap, sizeof(gmodel));
	T->m[0].v = (int*) malloc(M * sizeof(int));
	for (k = 0; k < M; k++) T->m[0].v[k] = mi[k];
	T->n = 1;
	int* cv = (int*) malloc(M * sizeof(int));
	for (i = 0; i < T->n; i++) {
		gmodel* g = &T->m[i];
		int d = 0, tot = 0, nrem = 0;
		for (k = 0; k < M; k++) { if (g->v[k] > 0) d++; tot += g->v[k]; }
		g->d = d; g->tot = tot;
		g->q = (int*) malloc((d ? d : 1) * sizeof(int)); g->en = (int*) malloc((d ? d : 1) * sizeof(int));
		for (k = 0, a = 0; k < M; k++) if (g->v[k] > 0) { g->q[a] = k; g->en[a] = g->v[k]; a++; }
		int* rem = (int*) malloc((d ? d : 1) * sizeof(int));
		for (a = 0; a < d; a++) { k = g->q[a]; if (d >= 2 || g->v[k] >= 2) rem[nrem++] = a; }
		int ntag = nrem < bmax ? nrem : bmax;
		g->ntag = ntag; g->Bc = (d == 1) ? 1 : ntag;
		g->child  = (int*) calloc(ntag > 0 ? ntag : 1, sizeof(int));
		g->clevel = (int*) calloc(ntag > 0 ? ntag : 1, sizeof(int));
		g->tagpos = (int*) calloc(ntag > 0 ? ntag : 1, sizeof(int));
		g->cdrop  = (int*) calloc(ntag > 0 ? ntag : 1, sizeof(int));
		for (c = 0; c < ntag; c++) {
			a = rem[nrem - ntag + c]; k = T->m[i].q[a];
			memcpy(cv, T->m[i].v, M * sizeof(int)); cv[k]--;
			T->m[i].tagpos[c] = a;
			T->m[i].cdrop[c] = (cv[k] == 0);
			int found = -1;
			for (j = i+1; j < T->n && found < 0; j++)
				if (T->m[j].tot == tot-1 && !memcmp(T->m[j].v, cv, M * sizeof(int))) found = j;
			if (found < 0) {
				if (T->n == cap) { cap *= 2; T->m = (gmodel*) realloc(T->m, cap * sizeof(gmodel)); }
				memset(&T->m[T->n], 0, sizeof(gmodel));
				T->m[T->n].v = (int*) malloc(M * sizeof(int)); memcpy(T->m[T->n].v, cv, M * sizeof(int));
				T->m[T->n].tot = tot-1;
				found = T->n++;
			}
			T->m[i].child[c] = found;
		}
		free(rem);
	}
	free(cv);
	return T;
}

static void gtree_free(gtree* T)
{
	int i;
	if (!T) return;
	for (i = 0; i < T->n; i++) {
		gmodel* g = &T->m[i];
		free(g->q); free(g->child); free(g->clevel); free(g->v); free(g->en); free(g->tagpos); free(g->cdrop);
		mv_free(g->vl, g->lenl); mv_free(g->vl1, g->lenl1);
		mv_free(g->pvl, g->lenp); mv_free(g->pvl1, g->lenp1);
		lsb_free(g->ls); lsb_free(g->ls1); nfact_free(g->fa);
	}
	free(T->m); free(T);
}

/* r-component copy of an (r-1)-component basis: entry i keeps its r-1
 * values and gains G(n-1_{r-1}) = component 0 of the snapshot pv */
static mvec vext(mvec v, mvec pv, int ncomb, int r, int* len)
{
	int i, s, m;
	mvec w = mv_new(ncomb * r);
	for (m = 0; m < PW; m++)
		for (i = 0; i < ncomb; i++) {
			for (s = 0; s < r-1; s++) mpq_set(w[m][i*r+s], v[m][i*(r-1)+s]);
			mpq_set(w[m][i*r+r-1], pv[m][i*(r-1)]);
		}
	*len = ncomb * r;
	return w;
}

/* new level-l basis of g; vprev = NULL is the class start, G(n-1_r) = 0 */
static mvec level_solve(gmodel* g, gtree* GT, mvec vprev, int mmax)
{
	LSB* ls = g->ls; LSB* l1 = g->ls1;
	int s, m, nrows = ls->nrows;
	mvec x = mv_new(ls->colA);
	mpq_vec_t rhs = vnew(nrows);
	mpq_t c; mpq_init(c);
	for (m = 0; m <= mmax; m++) {
		for (s = 0; s < nrows; s++) mpq_set_ui(rhs[s], 0, 1);
		if (vprev) matvec_acc(rhs, ls->B, nrows, ls->colA, vprev[m], NULL);
		matvec_acc(rhs, ls->D, nrows, ls->colD, g->vl1[m], NULL);
		if (m > 0) { mpq_set_si(c, m, 1); matvec_acc(rhs, l1->D, nrows, ls->colD, g->vl1[m-1], c); }
		for (s = 0; s < nrows; s++)
			if (ls->cchild[s] >= 0) {
				gmodel* ch = &GT->m[g->child[ls->cchild[s]]];
				mpq_add(rhs[s], rhs[s], (ls->cslot[s] ? ch->vl1 : ch->vl)[m][ls->ccol[s]]);
			}
		nfact_solve(g->fa, ls->A, nrows, rhs, x[m]);
	}
	mpq_clear(c);
	vfree(rhs, nrows);
	return x;
}

/* a level-lv basis of g by lifted convolution at nvec */
static mvec conv_level(gmodel* g, mpz_t** L, int lv, int r, int* nvec, mpz_t* Z, int* len)
{
	int i, s, sz = nck(g->d + lv - 1, lv);
	int** I = sortbynnzpos(multichoose(g->d, lv), sz, g->d);
	int* pop = (int*) malloc(r * sizeof(int));
	mvec v = mv_new(sz * r);
	for (i = 0; i < sz; i++) for (s = 0; s < r; s++) { oner(pop, nvec, r, s); base_lift(v, i*r+s, L, g->q, g->d, g->en, I[i], r, pop, Z); }
	for (i = 0; i < sz; i++) free(I[i]);
	free(I); free(pop);
	*len = sz * r;
	return v;
}

static void fill_model(gmodel* g, mpz_t** L, int r, int* nvec, mpz_t* Z)
{
	mv_free(g->vl, g->lenl);   g->vl  = conv_level(g, L, g->l,   r, nvec, Z, &g->lenl);
	mv_free(g->vl1, g->lenl1); g->vl1 = conv_level(g, L, g->l-1, r, nvec, Z, &g->lenl1);
}

/* singularity screen: A^T A of every sub-model for every class count
 * (gmom's gb_singular; A holds demands only, so W' decides it) */
static int gb_singular(mpz_t** L, int M, int R, int bmax, const int* mi)
{
	int r, i, c, sing = 0;
	gtree* T = gtree_new(M, bmax, mi);
	for (r = 2; r <= R && !sing; r++)
		for (i = 0; i < T->n && !sing; i++) {
			gmodel* g = &T->m[i];
			if (g->d < 2) continue;
			int l = gm_lev(g, r);
			for (c = 0; c < g->ntag; c++) g->clevel[c] = gm_lev(&T->m[g->child[c]], r);
			LSB* ls = setupb(L, g->q, g->d, g->en, 1, g->ntag, g->tagpos, g->cdrop, g->clevel, r, l, NULL, NULL, 1);
			mpq_mat_t AtA = mpq_matzeros(ls->colA, ls->colA);
			mpq_mattransmul(AtA, ls->A, ls->A, ls->nrows, ls->colA);
			int* idx = mpq_ludcmp(AtA, ls->colA);
			if (!idx) sing = 1; else free(idx);
			matfree(AtA, ls->colA, ls->colA);
			lsb_free(ls);
		}
	gtree_free(T);
	return sing;
}

/* ---- lower replica levels of the full model (gmom's fill_low/lower_step) */
static void fill_low(lvtab* T, mvec* low, mpz_t** L, const int* mi, int r, int* nvec, mpz_t* Z, int lv1)
{
	int l, i, s, M = T->m;
	int* pop = (int*) malloc(r * sizeof(int));
	int* q = (int*) malloc(M * sizeof(int));
	for (i = 0; i < M; i++) q[i] = i;
	for (l = 0; l <= lv1-1; l++)
		for (i = 0; i < T->card[l]; i++)
			for (s = 0; s < r; s++) {
				oner(pop, nvec, r, s);
				base_lift(low[l], i*r+s, L, q, M, mi, T->cb[l][i], r, pop, Z);
			}
	free(pop); free(q);
}

/* advance levels 0..lv1-1 from n-1_r to n by the lifted class-r PC
 *   n_r G_n = Z_r G'_n + n L_kr G'_{n-1} + sum_j L_jr (m_j+d_j) G'^{+1_j}_n */
static void lower_step(lvtab* T, const int* mi, mpz_t** L, mpz_t* Z, int r, mvec* low, mvec above2, int nr, int lv1, int mmax)
{
	int l, i, j, s, m, M = T->m;
	mpq_t acc, c, w;
	mpq_init(acc); mpq_init(c); mpq_init(w);
	for (l = 0; l <= lv1-1; l++) {
		mvec above = (l+1 == lv1) ? above2 : low[l+1];
		for (m = mmax; m >= 0; m--)   /* G'_{n-1} is read before it is overwritten */
			for (i = 0; i < T->card[l]; i++)
				for (s = 0; s < r; s++) {
					mpq_set_z(c, Z[r-1]);
					mpq_mul(acc, c, low[l][m][i*r+s]);
					if (m > 0 && mpz_sgn(LK[r-1])) {
						q_set_zmul_si(c, LK[r-1], m, 1);
						mpq_mul(w, c, low[l][m-1][i*r+s]); mpq_add(acc, acc, w);
					}
					for (j = 0; j < M; j++) {
						if (mpz_sgn(L[j][r-1]) == 0) continue;
						q_set_zmul_si(c, L[j][r-1], mi[j] + T->cb[l][i][j], 1);
						mpq_mul(w, c, above[m][T->up[l][i*M+j]*r+s]);
						mpq_add(acc, acc, w);
					}
					mpq_set_si(w, nr, 1);
					mpq_div(low[l][m][i*r+s], acc, w);
				}
	}
	mpq_clear(acc); mpq_clear(c); mpq_clear(w);
}

/* ---- the lifted recursion on W' -------------------------------------- */
static int progmom_solve(qnmodel* wp, mpz_t* Lk, int W, mpq_t* dist, void* ctx)
{
	(void) ctx;
	double t0 = wallclock();
	int i, r, nr, m, ll, rc = 0;
	int M = wp->M, R = wp->R;
	mpz_t** L = wp->L; mpz_t* Z = wp->Z; int* N = wp->N; const int* mi = wp->mi;
	PW = W;
	/* gmom needs two classes: a single-class model gains an empty one (its
	 * demands never enter A, so it cannot make the system singular) */
	mpz_t** L2 = NULL; mpz_t Z2[2], Lk2[2]; int N2[2];
	if (R == 1) {
		L2 = (mpz_t**) malloc(M * sizeof(mpz_t*));
		for (i = 0; i < M; i++) { L2[i] = (mpz_t*) malloc(2 * sizeof(mpz_t)); mpz_init_set(L2[i][0], L[i][0]); mpz_init(L2[i][1]); }
		mpz_init_set(Z2[0], Z[0]); mpz_init(Z2[1]); mpz_init_set(Lk2[0], Lk[0]); mpz_init(Lk2[1]);
		N2[0] = N[0]; N2[1] = 0;
		L = L2; Z = Z2; N = N2; Lk = Lk2; R = 2;
	}
	LK = Lk;
	mpz_t* ZL = (mpz_t*) malloc(R * sizeof(mpz_t));   /* Z + Lk, for the w-coefficients of D and F */
	for (r = 0; r < R; r++) { mpz_init(ZL[r]); mpz_add(ZL[r], Z[r], Lk[r]); }
	nckinit(M + R + 1, R + 1);
	{ int a, b; for (a = 0; a <= M + R + 1 && a < MAXNCKTABLE; a++) for (b = 0; b <= a; b++) (void)nck(a, b); }

	gtree* GT = NULL; lvtab* T = NULL;
	mvec* low = NULL; mvec* lowr = NULL; int* lowlen = NULL;
	int* nvec = (int*) calloc(R, sizeof(int));
	if (gb_singular(L, M, R, BMAX, mi)) { rc = 1; goto done; }

	GT = gtree_new(M, BMAX, mi);
	gmodel* top = &GT->m[0];
	T = lvtab_new(M, R);
	low  = (mvec*) calloc(R, sizeof(mvec));
	lowr = (mvec*) calloc(R, sizeof(mvec));
	lowlen = (int*) calloc(R, sizeof(int));
	int ltop = 1;

	nvec[0] = N[0];
	for (r = 2; r <= R && !rc; r++) {
		int ltop_old = ltop;
		/* lower levels of the full model */
		{
			int ln = gm_lev(top, r);
			mvec* nlow = (mvec*) calloc(R, sizeof(mvec));
			int* nlen = (int*) calloc(R, sizeof(int));
			if (r == 2) {
				for (ll = 0; ll <= ln-2; ll++) { nlen[ll] = T->card[ll]*r; nlow[ll] = mv_new(nlen[ll]); }
				fill_low(T, nlow, L, mi, r, nvec, Z, ln-1);
			} else {
				for (ll = 0; ll <= ln-2; ll++) {
					if (ll <= ltop_old-2) nlow[ll] = vext(low[ll], lowr[ll], T->card[ll], r, &nlen[ll]);
					else                  nlow[ll] = vext(top->vl1, top->pvl1, T->card[ll], r, &nlen[ll]);
				}
			}
			for (ll = 0; ll < R; ll++) { mv_free(low[ll], lowlen[ll]); mv_free(lowr[ll], lowlen[ll]); lowr[ll] = NULL; }
			free(low); free(lowlen);
			low = nlow; lowlen = nlen;
			for (ll = 0; ll <= ln-2; ll++) lowr[ll] = mv_new(lowlen[ll]);
		}
		/* level systems, factored once for the sweep, all sub-models in parallel */
		int* lold = (int*) calloc(GT->n, sizeof(int));
		int bad = 0;
		#pragma omp parallel for schedule(dynamic,1) num_threads(NTHREADS)
		for (i = GT->n - 1; i >= 0; i--) {
			gmodel* g = &GT->m[i];
			int c;
			lold[i] = g->l;
			g->l = gm_lev(g, r);
			for (c = 0; c < g->ntag; c++) g->clevel[c] = gm_lev(&GT->m[g->child[c]], r);
			lsb_free(g->ls); g->ls = NULL; lsb_free(g->ls1); g->ls1 = NULL;
			nfact_free(g->fa); g->fa = NULL;
			g->ls = setupb(L, g->q, g->d, g->en, 1, g->ntag, g->tagpos, g->cdrop, g->clevel, r, g->l, nvec, Z, 0);
			g->fa = nfact_new(g->ls->A, g->ls->nrows, g->ls->colA);
			if (!g->fa) {
				lsb_free(g->ls); g->ls = NULL;   /* single-queue: convolution at every step */
				if (g->d >= 2) {
					#pragma omp atomic write
					bad = 1;
				}
				continue;
			}
			g->ls1 = setupb(L, g->q, g->d, g->en, 1, g->ntag, g->tagpos, g->cdrop, g->clevel, r, g->l, nvec, ZL, 0);
			int a, b;
			for (a = 0; a < g->ls->nrows; a++) for (b = 0; b < g->ls->colD; b++) mpq_sub(g->ls1->D[a][b], g->ls1->D[a][b], g->ls->D[a][b]);
			for (a = 0; a < g->ls->colD; a++)  for (b = 0; b < g->ls->colD; b++) mpq_sub(g->ls1->F[a][b], g->ls1->F[a][b], g->ls->F[a][b]);
		}
		if (bad) { free(lold); rc = 1; break; }
		int mmax0 = popsum(nvec, R);
		/* class start, bottom-up by total copies */
		for (int gb = GT->n; gb > 0; ) {
			int ga = gb - 1;
			while (ga > 0 && GT->m[ga-1].tot == GT->m[gb-1].tot) ga--;
			#pragma omp parallel for schedule(dynamic,1) num_threads(NTHREADS)
			for (i = gb - 1; i >= ga; i--) {
				gmodel* g = &GT->m[i];
				int lo = lold[i];
				if (r == 2 || !g->ls) {
					fill_model(g, L, r, nvec, Z);
				} else if (g->l == lo) {
					int n1, n2;
					mvec a = vext(g->vl,  g->pvl,  g->lenl/(r-1),  r, &n1);
					mvec b = vext(g->vl1, g->pvl1, g->lenl1/(r-1), r, &n2);
					mv_free(g->vl, g->lenl); mv_free(g->vl1, g->lenl1);
					g->vl = a; g->lenl = n1; g->vl1 = b; g->lenl1 = n2;
				} else {
					int n1;
					mvec b = vext(g->vl, g->pvl, g->lenl/(r-1), r, &n1);
					mv_free(g->vl1, g->lenl1); g->vl1 = b; g->lenl1 = n1;
					mv_free(g->vl, g->lenl);
					g->vl = level_solve(g, GT, NULL, mmax0); g->lenl = g->ls->colA;
				}
			}
			gb = ga;
		}
		free(lold);
		ltop = top->l;
		for (i = 0; i < GT->n; i++) {
			gmodel* g = &GT->m[i];
			mv_free(g->pvl, g->lenp);  g->pvl  = mv_new(g->lenl);  g->lenp  = g->lenl;
			mv_free(g->pvl1, g->lenp1); g->pvl1 = mv_new(g->lenl1); g->lenp1 = g->lenl1;
		}

		/* population sweep of class r */
		for (nr = 1; nr <= N[r-1]; nr++) {
			nvec[r-1] = nr;
			int mmax = popsum(nvec, R);
			if (nr == N[r-1]) {
				for (i = 0; i < GT->n; i++) {
					gmodel* g = &GT->m[i];
					mv_copy(g->pvl, g->vl, g->lenl);
					mv_copy(g->pvl1, g->vl1, g->lenl1);
				}
				for (ll = 0; ll <= ltop-2; ll++) mv_copy(lowr[ll], low[ll], lowlen[ll]);
			}
			lower_step(T, mi, L, Z, r, low, top->vl1, nr, ltop-1, mmax);
			for (int gb = GT->n; gb > 0; ) {
				int ga = gb - 1;
				while (ga > 0 && GT->m[ga-1].tot == GT->m[gb-1].tot) ga--;
				#pragma omp parallel for schedule(dynamic,1) num_threads(NTHREADS)
				for (i = gb - 1; i >= ga; i--) {
					gmodel* g = &GT->m[i];
					if (!g->ls) { fill_model(g, L, r, nvec, Z); continue; }
					LSB* ls = g->ls;
					int colA = ls->colA, colD = ls->colD, s, mm;
					/* level l-1: (E vl + F vl1 + n F1 vl1_{n-1}) / nr, previous step */
					mvec u = mv_new(colD);
					mpq_t c, inv; mpq_init(c); mpq_init(inv); mpq_set_si(inv, 1, nr);
					for (mm = 0; mm <= mmax; mm++) {
						matvec_acc(u[mm], ls->E, colD, colA, g->vl[mm], NULL);
						matvec_acc(u[mm], ls->F, colD, colD, g->vl1[mm], NULL);
						if (mm > 0) { mpq_set_si(c, mm, 1); matvec_acc(u[mm], g->ls1->F, colD, colD, g->vl1[mm-1], c); }
						for (s = 0; s < colD; s++) mpq_mul(u[mm][s], u[mm][s], inv);
					}
					mpq_clear(c); mpq_clear(inv);
					mv_free(g->vl1, g->lenl1); g->vl1 = u; g->lenl1 = colD;
					mvec x = level_solve(g, GT, g->vl, mmax);
					mv_free(g->vl, g->lenl); g->vl = x; g->lenl = colA;
				}
				gb = ga;
			}
		}
	}
	if (!rc) {
		/* level 0 of the full model at N, base component */
		mvec L0 = (ltop == 1) ? top->vl1 : low[0];
		for (m = 0; m < PW; m++) mpq_set(dist[m], L0[m][0]);
	}
	if (STATS)
		fprintf(stderr, "progmom: %d sub-models, top level %d, %.3f s%s\n", GT ? GT->n : 0, ltop, wallclock() - t0, rc ? " (singular)" : "");
done:
	if (low) for (ll = 0; ll < R; ll++) { mv_free(low[ll], lowlen[ll]); mv_free(lowr[ll], lowlen[ll]); }
	free(low); free(lowr); free(lowlen);
	if (T) lvtab_free(T);
	gtree_free(GT);
	free(nvec);
	for (r = 0; r < R; r++) mpz_clear(ZL[r]);
	free(ZL);
	if (L2) {
		for (i = 0; i < M; i++) { mpz_clear(L2[i][0]); mpz_clear(L2[i][1]); free(L2[i]); }
		free(L2); mpz_clear(Z2[0]); mpz_clear(Z2[1]); mpz_clear(Lk2[0]); mpz_clear(Lk2[1]);
	}
	return rc;
}

static int progmom_all(qnmodel* q, mpq_t* out, void* ctx)
{
	return ml_all(q, out, progmom_solve, ctx);
}

static void usage(const char* p)
{
	printf("Usage: %s [options] model.qn\n", p);
	printf("  progmom: marginal queue-length probabilities on gmom's basis\n");
	printf("  (generalized MoM, MoM(Bmax)), the gmom counterpart of mom --prob.\n");
	printf("  -P, --prob   marginal distribution per station (one copy), one row per station\n");
	printf("  -q, --qlen   mean queue length per station (total over its copies)\n");
	printf("  --bmax B     maximum branching factor (default 1), as in gmom\n");
	printf("  --mod        exact, modulo word-size primes plus CRT (--mod -h: its options)\n");
	printf("  -X, --no-perturb  fail on a singular system instead of the exact fallback\n");
	printf("               of util/singular_marg.h\n");
	printf("  -j n         threads: sub-models with the same copy count in parallel\n");
	printf("  --stats      sub-model count and timing on stderr, per station\n");
	printf("  -h           this help\n");
}

#ifndef MODIMAGE
int progmom_modmain(int argc, char** argv);   /* --mod (modimg/, mod.mk) */
#endif

int main(int argc, char** argv)
{
#ifndef MODIMAGE
	for (int a = 1; a < argc; a++) if (!strcmp(argv[a], "--mod")) return progmom_modmain(argc, argv);
#endif
	bool po = false, qo = false, nop = false;
	char* file = NULL;
	int i;
	double t0 = wallclock();
	for (i = 1; i < argc; i++) {
		const char* a = argv[i];
		if (!strcmp(a, "-P") || !strcmp(a, "--prob")) po = true;
		else if (!strcmp(a, "-q") || !strcmp(a, "--qlen")) qo = true;
		else if (!strcmp(a, "-X") || !strcmp(a, "--no-perturb")) nop = true;
		else if (!strcmp(a, "--stats")) STATS = true;
		else if (!strcmp(a, "--bmax") && i+1 < argc) BMAX = atoi(argv[++i]);
		else if (!strcmp(a, "-j") && i+1 < argc) { NTHREADS = atoi(argv[++i]); if (NTHREADS < 1) NTHREADS = 1; }
		else if (!strcmp(a, "-h") || !strcmp(a, "--help")) { usage(argv[0]); return 0; }
		else if (a[0] == '-') { fprintf(stderr, "progmom: unknown option %s\n", a); usage(argv[0]); return 1; }
		else file = argv[i];
	}
	if (!file) { usage(argv[0]); return 1; }
	if (BMAX < 1) { fprintf(stderr, "progmom: --bmax must be >= 1\n"); return 1; }
	qnmodel* q = readmodel(file);
	if (!q) { fprintf(stderr, "progmom: cannot read %s\n", file); return 1; }
	qn_require_closed(q, "progmom", 0);
	int R = q->R, M = q->M, r, k;
	for (r = 0; r < R; r++) {
		if (q->N[r] == 0 || mpz_sgn(q->Z[r])) continue;
		bool dem = false;
		for (k = 0; k < M; k++) if (q->mi[k] > 0 && mpz_sgn(q->L[k][r])) { dem = true; break; }
		if (!dem) {
			fprintf(stderr, "progmom: class %d has %d jobs but no think time and no demand at any station:\n"
			                "  G = 0 and the distribution is undefined\n", r+1, q->N[r]);
			return 1;
		}
	}
	sg_qn_fix_nt(q);
	int nres = SGM_NRES(q);
	mpq_t* tab = sg_mpq_arr(nres);
	char tier[256] = "direct";
	int rc = progmom_all(q, tab, NULL);
	if (rc == 2) return 1;
	if (rc == 0) sgm_normalize(q, tab);
	else {
		if (nop) { fprintf(stderr, "progmom: singular system and -X given; no exact answer\n"); return 1; }
		sgm_ops ops = { progmom_all, NULL };
		rc = sgm_solve_tiered(q, tab, tier, sizeof tier, &ops, 1);
		if (rc != 0) {
			fprintf(stderr, "progmom: singular system, and every exact fallback failed (other class orders,\n"
			                "merged stations or classes, interpolation).  bin/ca --prob solves any closed model.\n");
			return 1;
		}
		fprintf(stderr, "progmom: singular system, solved exactly via %s\n", tier);
	}
	ml_print(q, tab, po, qo, tier, "ProgMoM", wallclock() - t0);
	sg_mpq_arr_free(tab, nres);
	return 0;
}

#ifdef MODIMAGE
/* Modular image (gmom --prob --mod, modimg/): every station's unnormalized
 * marginal modulo p (util/singular_marg.h layout). */
#include "modimg.h"
int progmom_image(qnmodel* q, zp_t p, zp_t* res, const mi_opts* o)
{
	NTHREADS = 1; STATS = false; BMAX = o->bmax;
	return mi_run(progmom_all, NULL, q, p, res, SGM_NRES(q));
}
#endif
