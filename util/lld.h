#ifndef LLD_H
#define LLD_H
/* --lld: exact analysis of models with limited load-dependent (LLD) stations
 * on a fixed-rate solver (mom, comom, gmom, gcomom), by the reduced
 * convolution of Casale, Harrison, Ong, "Facilitating load-dependent queueing
 * analysis through factorization", Perf. Eval. 2021 (IFIP Performance),
 * Theorem 3:
 *
 *   H(N) = sum_{0 <= d <= N, |d| <= V} G_sigma(N - d) E(d)
 *
 * Station k has rates alpha_k(t) = mu[k][t-1] (MU section) and limit s_k,
 * the least s with alpha_k(t) = alpha_k(s) for every t >= s (at most Nt, so
 * every MU model is LLD; the method pays off when the limits are small).
 *   G_sigma  fixed-rate model, every station kept, demands
 *            sigma_kr = L_kr / alpha_k(s_k), think times unchanged: solved
 *            exactly by the host solver, one solve per population N - d;
 *   E(d)     small LLD constant over the states with fewer than s_k jobs at
 *            each copy of station k, each copy contributing
 *              P_k(v) = |v|!/prod v_r! prod L_kr^v_r / prod_{t<=|v|} alpha_k(t)
 *                       * (1 - alpha_k(|v|)/alpha_k(s_k))      (P_k(0) = 1)
 *            (eq. (14)); a product of these over all copies, computed here.
 *   V        min(Nt, sum_k mi_k (s_k - 1)).
 *
 * Throughputs: X_r = H(N-1_r)/H(N), the G_sigma(N-d-1_r) entries of the same
 * solves.  Queue lengths (total over the mi_k copies), Q_kr = L_kr dlogH/dL_kr,
 * differentiating Theorem 3 term by term:
 *
 *   Q_kr H(N) = sum_d [ E(d) mi_k sigma_kr G_sigma^{+k}(N-d-1_r)
 *                       + E_kr(d) G_sigma(N-d) ]
 *
 * with G^{+k} the fixed-rate model with one more copy of k (the host solver
 * exports it, util/singular.h layout) and E_kr(d) = L_kr dE(d)/dL_kr, E(d)
 * with one copy of k weighted by its class-r jobs, times mi_k.  Every term is
 * exact: no load-dependent recursion runs at all.
 *
 * The sigma model is scaled to integers: with D = lcm of the numerators of
 * alpha_k(s_k), L'_kr = D sigma_kr and Z' = D Z, so G_sigma(n) = G'(n)/D^|n|.
 *
 * Each solve goes through the host's exact path, singular fallback included
 * (util/singular.h: other class orders, merged stations or classes,
 * interpolation); -X fails instead.  The host supplies an sg_ops.
 *
 * --lld --mod: the same sum, each fixed-rate piece solved by the host's
 * multi-modular engine (mom/comom: mommod/comommod, gmom/gcomom: their Z/p
 * image through modimg/moddrv.c), so every piece is a CRT reconstruction
 * and the singular fallback interpolates per prime.  E(d) and the sum stay
 * exact rationals: they are small next to the pieces. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <gmp.h>
#include "util.h"
#include "singular.h"

#define LLD_NONE (-1000)

typedef struct lld_cfg lld_cfg;
struct lld_cfg {
	const char* name;        /* host solver, e.g. "mom" */
	sg_solve_fn solve;       /* exact direct solve, util/singular.h contract */
	sg_solve_fn interp;      /* tier-4 replacement (NULL: sg_interp_exact) */
	const char* interp_note;
	/* called once before the solves: threads (-j), no_perturb (-X) */
	void (*config)(int threads, int no_perturb);
	int takes_bmax;          /* --bmax B accepted and passed as ctx (int*) */
	int min_classes;         /* the host refuses fewer classes (gmom: 2) */
	const lld_cfg* mod;      /* the --mod counterpart (NULL: --lld refuses --mod) */
	/* extra options (the engine's --primebits, -W, ...): 1 consumed, 0 not
	 * an option of its own, -1 error (reported) */
	int (*parse_opt)(int argc, char** argv, int* i);
	void* ctx;               /* sg_ops ctx (NULL: &bmax under takes_bmax) */
	void (*report)(void);    /* after the solves, e.g. --stats */
	const char* usage_opts;  /* help lines for parse_opt's options */
};

/* Options of the mommod/comommod engines, as in mom --mod and comom --mod */
typedef struct { int primebits, nwitness, use_bounded, denbits, stats; } lld_engopt;
#define LLD_ENGOPT_INIT { 61, 0, 0, -1, 0 }
#define LLD_ENGOPT_USAGE \
	"  --primebits b  prime size in bits, 8..62 (default 61)\n" \
	"  -B, -W n, --denbits n  bounded reconstruction, witness primes, denominator bound\n" \
	"  --adaptive   stop when the reconstruction is stable instead of at the a-priori bound\n" \
	"  --stats      primes, unlucky primes and modulus size on stderr\n"
static inline int lld_engopt_parse(lld_engopt* e, int argc, char** argv, int* i, void (*apriori)(int))
{
	const char* a = argv[*i];
	if (!strcmp(a, "--primebits") && *i+1 < argc) {
		e->primebits = atoi(argv[++*i]);
		if (e->primebits < 8 || e->primebits > 62) { fprintf(stderr, "prime bit size must be in [8,62]\n"); return -1; }
		return 1;
	}
	if (!strcmp(a, "-B") || !strcmp(a, "--bounded")) { e->use_bounded = 1; if (e->nwitness == 0) e->nwitness = 1; return 1; }
	if ((!strcmp(a, "-W") || !strcmp(a, "--witness")) && *i+1 < argc) { e->nwitness = atoi(argv[++*i]); return 1; }
	if (!strcmp(a, "--denbits") && *i+1 < argc) { e->denbits = atoi(argv[++*i]); return 1; }
	if (!strcmp(a, "--adaptive")) { apriori(0); return 1; }
	if (!strcmp(a, "--stats")) { e->stats = 1; return 1; }
	return 0;
}

/* Solve a one-class model by a host that needs two classes (gmom): add an
 * empty class (no jobs, unit demands), which leaves every exported
 * constant unchanged */
static inline int lld_pad2(sg_solve_fn f, qnmodel* q, mpq_t* out, void* ctx)
{
	int M = q->M, k, rc;
	qnmodel* w = sg_qn_new(2, M);
	mpq_t* o = sg_mpq_arr(SG_NRES(w));
	memcpy(w->mi, q->mi, M * sizeof(int)); w->mden = q->mden;
	w->N[0] = q->N[0]; w->N[1] = 0; sg_qn_fix_nt(w);
	mpz_set(w->Z[0], q->Z[0]);
	for (k = 0; k < M; k++) { mpz_set(w->L[k][0], q->L[k][0]); mpz_set_ui(w->L[k][1], 1); }
	rc = f(w, o, ctx);
	if (rc == 0) {
		mpq_set(out[0], o[0]); mpq_set(out[1], o[1]);
		for (k = 0; k < M; k++) mpq_set(out[SG_IDX_GK(1,k,0)], o[SG_IDX_GK(2,k,0)]);
	}
	sg_mpq_arr_free(o, SG_NRES(w)); sg_qn_del(w);
	return rc;
}

/* ---- the lattice {0 <= d <= N, |d| <= V} ---- */
typedef struct {
	int R, n, V;
	int* N;
	int* d;          /* n vectors of R entries */
	int* tab;        /* open-addressing hash: index into d, -1 empty */
	unsigned cap;
} lld_lat;

static inline unsigned lld_hash(const int* v, int R)
{
	unsigned h = 2166136261u;
	for (int r = 0; r < R; r++) { h ^= (unsigned) v[r] + 0x9e3779b9u; h *= 16777619u; }
	return h;
}

static inline int lld_find(const lld_lat* L, const int* v)
{
	int r, t = 0;
	for (r = 0; r < L->R; r++) { if (v[r] < 0 || v[r] > L->N[r]) return -1; t += v[r]; }
	if (t > L->V) return -1;
	unsigned h = lld_hash(v, L->R) & (L->cap - 1);
	for (;;) {
		int i = L->tab[h];
		if (i < 0) return -1;
		if (!memcmp(L->d + (size_t) i * L->R, v, L->R * sizeof(int))) return i;
		h = (h + 1) & (L->cap - 1);
	}
}

static inline void lld_lat_build(lld_lat* L, int R, const int* N, int V)
{
	int r, cnt = 0, alloc = 64;
	L->R = R; L->V = V;
	L->N = (int*) malloc(R * sizeof(int)); memcpy(L->N, N, R * sizeof(int));
	L->d = (int*) malloc((size_t) alloc * R * sizeof(int));
	int* v = (int*) calloc(R, sizeof(int));
	for (;;) {
		if (cnt == alloc) { alloc *= 2; L->d = (int*) realloc(L->d, (size_t) alloc * R * sizeof(int)); }
		memcpy(L->d + (size_t) cnt * R, v, R * sizeof(int)); cnt++;
		/* next vector with entries <= N_r and sum <= V */
		int t = 0; for (r = 0; r < R; r++) t += v[r];
		for (r = 0; r < R; r++) {
			if (v[r] < N[r] && t < V) { v[r]++; break; }
			t -= v[r]; v[r] = 0;
		}
		if (r == R) break;
	}
	free(v);
	L->n = cnt;
	L->cap = 16; while (L->cap < 2u * (unsigned) cnt) L->cap <<= 1;
	L->tab = (int*) malloc(L->cap * sizeof(int));
	for (unsigned h = 0; h < L->cap; h++) L->tab[h] = -1;
	for (int i = 0; i < cnt; i++) {
		unsigned h = lld_hash(L->d + (size_t) i * R, R) & (L->cap - 1);
		while (L->tab[h] >= 0) h = (h + 1) & (L->cap - 1);
		L->tab[h] = i;
	}
}

static inline void lld_lat_free(lld_lat* L) { free(L->N); free(L->d); free(L->tab); }

/* C = A * P truncated to the lattice (C distinct from A and P) */
static inline void lld_conv(const lld_lat* L, mpq_t* C, mpq_t* A, mpq_t* P)
{
	int i, j, r, R = L->R;
	int* w = (int*) malloc(R * sizeof(int));
	mpq_t t; mpq_init(t);
	for (i = 0; i < L->n; i++) mpq_set_ui(C[i], 0, 1);
	for (j = 0; j < L->n; j++) {
		if (mpq_sgn(P[j]) == 0) continue;
		const int* b = L->d + (size_t) j * R;
		for (i = 0; i < L->n; i++) {
			if (mpq_sgn(A[i]) == 0) continue;
			const int* a = L->d + (size_t) i * R;
			for (r = 0; r < R; r++) w[r] = a[r] + b[r];
			int c = lld_find(L, w);
			if (c < 0) continue;
			mpq_mul(t, A[i], P[j]);
			mpq_add(C[c], C[c], t);
		}
	}
	mpq_clear(t); free(w);
}

/* station limit s_k: least s in 1..Nt with mu[t-1] == mu[s-1] for all t >= s */
static inline int lld_limit(const qnmodel* q, int k)
{
	int s = q->Nt;
	while (s > 1 && mpq_equal(q->mu[k][s-2], q->mu[k][q->Nt-1])) s--;
	return s < 1 ? 1 : s;
}

/* Solve the LLD model q: H[0] = H(N), H[1+r] = H(N-1_r), Q[k*R+r] = Q_kr.
 * Returns 0, or 1 on failure (reported). */
static inline int lld_solve(const lld_cfg* cfg, qnmodel* q, const sg_ops* ops, int tiered,
                            mpq_t* H, mpq_t* Q, int* nsolves, int* nfallback)
{
	int M = q->M, R = q->R, k, r, i, c;
	int Nt = 0; for (r = 0; r < R; r++) Nt += q->N[r];
	int* s = (int*) malloc(M * sizeof(int));
	mpq_t* a = sg_mpq_arr(M);           /* alpha_k(s_k) */
	int V = 0;
	for (k = 0; k < M; k++) {
		if (q->isLD) {
			for (i = 0; i < Nt; i++) if (mpq_sgn(q->mu[k][i]) <= 0) {
				fprintf(stderr, "%s --lld: station %d has a non-positive rate mu(%d)\n", cfg->name, k+1, i+1);
				free(s); sg_mpq_arr_free(a, M); return 1;
			}
			s[k] = lld_limit(q, k);
			mpq_set(a[k], q->mu[k][s[k]-1]);
		} else { s[k] = 1; mpq_set_ui(a[k], 1, 1); }
		int dem = 0; for (r = 0; r < R; r++) if (mpz_sgn(q->L[k][r])) dem = 1;
		if (!dem || q->mi[k] == 0) s[k] = 1;   /* no jobs ever stay there */
		V += q->mi[k] * (s[k] - 1);
	}
	if (V > Nt) V = Nt;

	lld_lat L; lld_lat_build(&L, R, q->N, V);
	int n = L.n;

	/* station polynomials P_k on the lattice (|v| < s_k) */
	mpq_t** P = (mpq_t**) calloc(M, sizeof(mpq_t*));
	mpz_t z, f; mpz_init(z); mpz_init(f);
	mpq_t t, u; mpq_init(t); mpq_init(u);
	for (k = 0; k < M; k++) {
		if (s[k] == 1) continue;
		P[k] = sg_mpq_arr(n);
		for (i = 0; i < n; i++) {
			const int* v = L.d + (size_t) i * R;
			int tv = 0; for (r = 0; r < R; r++) tv += v[r];
			if (tv >= s[k]) continue;
			if (tv == 0) { mpq_set_ui(P[k][i], 1, 1); continue; }
			mpz_fac_ui(z, tv);
			for (r = 0; r < R; r++) { mpz_fac_ui(f, v[r]); mpz_divexact(z, z, f); }
			for (r = 0; r < R; r++) { mpz_pow_ui(f, q->L[k][r], v[r]); mpz_mul(z, z, f); }
			mpq_set_z(t, z);
			for (c = 1; c <= tv; c++) mpq_div(t, t, q->mu[k][c-1]);
			mpq_sub(u, a[k], q->mu[k][tv-1]);       /* 1 - alpha(|v|)/alpha(s) */
			mpq_div(u, u, a[k]);
			mpq_mul(P[k][i], t, u);
		}
	}
	/* E = prod over copies; Ek[k] = the same with one copy of k left out */
	mpq_t* E = sg_mpq_arr(n);
	mpq_t* tmp = sg_mpq_arr(n);
	mpq_set_ui(E[0], 1, 1);                         /* d = 0 is the first vector */
	for (k = 0; k < M; k++) if (P[k]) for (c = 0; c < q->mi[k]; c++) {
		lld_conv(&L, tmp, E, P[k]);
		for (i = 0; i < n; i++) mpq_swap(E[i], tmp[i]);
	}
	mpq_t* Ekr = sg_mpq_arr((size_t) n * M * R);   /* E_kr(d) at [(k*R+r)*n + i] */
	{
		mpq_t* Ek = sg_mpq_arr(n);
		mpq_t* Pr = sg_mpq_arr(n);
		for (k = 0; k < M; k++) {
			if (!P[k]) continue;
			for (i = 0; i < n; i++) mpq_set_ui(Ek[i], 0, 1);
			mpq_set_ui(Ek[0], 1, 1);
			for (int j = 0; j < M; j++) if (P[j]) for (c = 0; c < q->mi[j] - (j == k); c++) {
				lld_conv(&L, tmp, Ek, P[j]);
				for (i = 0; i < n; i++) mpq_swap(Ek[i], tmp[i]);
			}
			for (r = 0; r < R; r++) {
				for (i = 0; i < n; i++) {
					mpq_set_si(t, L.d[(size_t) i * R + r] * q->mi[k], 1);
					mpq_mul(Pr[i], P[k][i], t);
				}
				lld_conv(&L, Ekr + (size_t) (k*R + r) * n, Ek, Pr);
			}
		}
		sg_mpq_arr_free(Ek, n); sg_mpq_arr_free(Pr, n);
	}

	/* integer sigma model: D = lcm of the numerators of alpha_k(s_k) */
	mpz_t Dz; mpz_init_set_ui(Dz, 1);
	for (k = 0; k < M; k++) mpz_lcm(Dz, Dz, mpq_numref(a[k]));
	qnmodel* g = sg_qn_new(R, M);
	for (k = 0; k < M; k++) {
		g->mi[k] = q->mi[k];
		mpz_divexact(z, Dz, mpq_numref(a[k]));
		mpz_mul(z, z, mpq_denref(a[k]));
		for (r = 0; r < R; r++) mpz_mul(g->L[k][r], q->L[k][r], z);
	}
	for (r = 0; r < R; r++) mpz_mul(g->Z[r], q->Z[r], Dz);
	mpq_t Dq; mpq_init(Dq); mpq_set_z(Dq, Dz);

	for (i = 0; i <= R; i++) mpq_set_ui(H[i], 0, 1);
	for (i = 0; i < M*R; i++) mpq_set_ui(Q[i], 0, 1);
	int nres = SG_NRES(g);
	mpq_t* out = sg_mpq_arr(nres);
	mpq_t sc; mpq_init(sc);
	int rc = 0;
	*nsolves = 0; *nfallback = 0;
	for (i = 0; i < n && rc == 0; i++) {
		const int* d = L.d + (size_t) i * R;
		int need = mpq_sgn(E[i]) != 0;
		for (c = 0; c < M*R && !need; c++) if (mpq_sgn(Ekr[(size_t) c * n + i])) need = 1;
		if (!need) continue;
		int nd = 0;
		for (r = 0; r < R; r++) { g->N[r] = q->N[r] - d[r]; nd += g->N[r]; }
		sg_qn_fix_nt(g);
		if (nd == 0) {
			mpq_set_ui(out[0], 1, 1);
			for (c = 1; c < nres; c++) mpq_set_ui(out[c], 0, 1);
		} else {
			char tier[256] = "";
			int sr = sg_solve_reduced(g, out, tier, sizeof tier, ops, tiered);
			if (sr == -1) {
				sr = ops->solve(g, out, ops->ctx);
				if (sr == 1 && tiered) sr = sg_solve_tiered(g, out, tier, sizeof tier, ops, 1);
			}
			if (sr == 0 && tier[0]) (*nfallback)++;
			if (sr != 0) {
				fprintf(stderr, "%s --lld: the fixed-rate model at population N-d, d = (", cfg->name);
				for (r = 0; r < R; r++) fprintf(stderr, "%d%s", d[r], r < R-1 ? "," : ")");
				fprintf(stderr, tiered ? " is singular and every exact fallback failed\n"
				                       : " is singular and -X suppresses the exact fallback\n");
				rc = 1; break;
			}
			(*nsolves)++;
		}
		/* sc = 1/D^nd: G_sigma(N-d) = out[0] sc */
		mpz_pow_ui(z, Dz, nd); mpq_set_z(sc, z); mpq_inv(sc, sc);
		mpq_mul(t, out[0], sc);                    /* G_sigma(N-d) */
		mpq_mul(u, t, E[i]); mpq_add(H[0], H[0], u);
		for (k = 0; k < M; k++) for (r = 0; r < R; r++) {
			mpq_t* e = &Ekr[(size_t) (k*R + r) * n + i];
			if (mpq_sgn(*e)) { mpq_mul(u, t, *e); mpq_add(Q[k*R+r], Q[k*R+r], u); }
		}
		if (nd == 0) continue;
		mpq_mul(sc, sc, Dq);                       /* 1/D^(nd-1) */
		for (r = 0; r < R; r++) {
			if (mpq_sgn(out[1+r]) == 0) continue;
			mpq_mul(u, out[1+r], sc); mpq_mul(u, u, E[i]);
			mpq_add(H[1+r], H[1+r], u);
		}
		/* E(d) mi_k sigma_kr G^{+k}_sigma(N-d-1_r) = E(d) mi_k L'_kr out/D^nd */
		if (mpq_sgn(E[i]) == 0) continue;
		mpq_div(sc, sc, Dq);
		for (k = 0; k < M; k++) for (r = 0; r < R; r++) {
			if (q->mi[k] == 0 || mpz_sgn(g->L[k][r]) == 0) continue;
			mpq_t* o = &out[SG_IDX_GK(R,k,r)];
			if (mpq_sgn(*o) == 0) continue;
			mpz_mul_si(z, g->L[k][r], q->mi[k]);
			mpq_set_z(u, z); mpq_mul(u, u, *o); mpq_mul(u, u, sc); mpq_mul(u, u, E[i]);
			mpq_add(Q[k*R+r], Q[k*R+r], u);
		}
	}
	/* H(N) = 0 (a class with jobs, no think time, no demand): the caller
	 * prints the constant and refuses the measures */
	if (rc == 0 && mpq_sgn(H[0]) != 0) for (i = 0; i < M*R; i++) mpq_div(Q[i], Q[i], H[0]);

	mpq_clear(sc); mpq_clear(Dq); mpz_clear(Dz);
	sg_mpq_arr_free(out, nres); sg_qn_del(g);
	sg_mpq_arr_free(Ekr, (size_t) n * M * R); sg_mpq_arr_free(E, n); sg_mpq_arr_free(tmp, n);
	for (k = 0; k < M; k++) if (P[k]) sg_mpq_arr_free(P[k], n);
	free(P);
	mpq_clear(t); mpq_clear(u); mpz_clear(z); mpz_clear(f);
	lld_lat_free(&L); free(s); sg_mpq_arr_free(a, M);
	return rc;
}

static inline void lld_put(const mpq_t v, int exact)
{
	if (exact) { gmp_printf("%Qd", v); return; }
	mpf_t f; mpf_init(f); mpf_set_q(f, v); printf("%.15e", mpf_get_d(f)); mpf_clear(f);
}

/* Called first in the host's main(): when "--lld" is on the command line,
 * read the model, solve it by lld_solve and print in the host's formats.
 * Returns LLD_NONE when "--lld" is absent, else the exit code. */
static inline int lld_dispatch(const lld_cfg* cfg, int argc, char** argv)
{
	int i, found = 0;
	for (i = 1; i < argc; i++) if (!strcmp(argv[i], "--lld")) found = 1;
	if (!found) return LLD_NONE;
	for (i = 1; i < argc; i++) if (!strcmp(argv[i], "--mod")) {
		if (!cfg->mod) { fprintf(stderr, "%s: --lld --mod is not available\n", cfg->name); return 1; }
		cfg = cfg->mod;
		break;
	}
	int lo = 0, eo = 0, go = 0, to = 0, qo = 0, dbg = 0, nop = 0, threads = 1, bmax = 1;
	const char* file = NULL;
	for (i = 1; i < argc; i++) {
		const char* a = argv[i];
		if (!strcmp(a, "--lld") || !strcmp(a, "--mod")) continue;
		if (cfg->parse_opt) {
			int pr = cfg->parse_opt(argc, argv, &i);
			if (pr < 0) return 1;
			if (pr > 0) continue;
		}
		if (!strcmp(a, "-l") || !strcmp(a, "--log"))  lo = 1;
		else if (!strcmp(a, "-e") || !strcmp(a, "--ex"))   eo = 1;
		else if (!strcmp(a, "-g") || !strcmp(a, "--nc"))   go = 1;
		else if (!strcmp(a, "-t") || !strcmp(a, "--tput")) to = 1;
		else if (!strcmp(a, "-q") || !strcmp(a, "--qlen")) qo = 1;
		else if (!strcmp(a, "-d") || !strcmp(a, "--exact")) dbg = 1;
		else if (!strcmp(a, "-X") || !strcmp(a, "--no-perturb")) nop = 1;
		else if (!strcmp(a, "-j") && i+1 < argc) { threads = atoi(argv[++i]); if (threads < 1) threads = 1; }
		else if (!strcmp(a, "--bmax") && cfg->takes_bmax && i+1 < argc) {
			bmax = atoi(argv[++i]);
			if (bmax < 1) { fprintf(stderr, "%s --lld: --bmax must be >= 1\n", cfg->name); return 1; }
		}
		else if (!strcmp(a, "--prob") || !strcmp(a, "--safe") || !strcmp(a, "--bin")) {
			fprintf(stderr, "%s: --lld cannot be combined with %s\n", cfg->name, a); return 1;
		}
		else if (a[0] == '-') { fprintf(stderr, "%s --lld: unsupported option '%s'\n", cfg->name, a); return 1; }
		else file = a;
	}
	if (!file) {
		printf("USAGE: %s --lld [-l|-e|-g|-t|-q] [-d] [-X] [-j n]%s model.qn\n", argv[0], cfg->takes_bmax ? " [--bmax B]" : "");
		printf("  Limited load-dependent stations (MU section) on %s: the load-dependent\n", cfg->name);
		printf("  normalizing constant as a sum of fixed-rate ones (Casale, Harrison, Ong,\n");
		printf("  Perf. Eval. 2021, Thm. 3), each solved exactly by %s; X and Q from the same\n", cfg->name);
		printf("  solves.  One solve per population N-d, |d| <= sum_k mi_k (s_k - 1), s_k the\n");
		printf("  rate limit of station k.  -d: exact rationals; -X: no singular fallback.\n");
		if (cfg->usage_opts) printf("%s", cfg->usage_opts);
		return -1;
	}
	qn_allow_rational_mi = 1;
	qnmodel* q = readmodel((char*) file);
	if (q->hasOpen) { fprintf(stderr, "%s --lld: the model has open classes; --lld takes closed models only\n", cfg->name); return 1; }
	for (i = 0; i < q->R; i++) if (q->N[i] < 0) { fprintf(stderr, "%s --lld: class %d is open; --lld takes closed models only\n", cfg->name, i+1); return 1; }
	if (qn_mden(q) > 1) { fprintf(stderr, "%s --lld: fractional multiplicities are not supported with --lld\n", cfg->name); return 1; }
	if (q->R < cfg->min_classes) { fprintf(stderr, "%s --lld: %s requires at least %d classes\n", cfg->name, cfg->name, cfg->min_classes); return 1; }
	sg_qn_fix_nt(q);
	if (cfg->config) cfg->config(threads, nop);
	sg_ops ops = { cfg->solve, cfg->interp, cfg->ctx ? cfg->ctx : cfg->takes_bmax ? (void*) &bmax : NULL,
	               cfg->interp_note ? cfg->interp_note : "" };
	int M = q->M, R = q->R, k, r, ns, nf;
	mpq_t* H = sg_mpq_arr(R+1);
	mpq_t* Q = sg_mpq_arr(M*R);
	if (lld_solve(cfg, q, &ops, !nop, H, Q, &ns, &nf)) return 1;
	if (cfg->report) cfg->report();
	fprintf(stderr, "%s --lld: %d fixed-rate solve%s%s\n", cfg->name, ns, ns == 1 ? "" : "s",
	        nf ? " (some reduced exactly or solved by the singular fallback)" : "");
	if (mpq_sgn(H[0]) == 0 && !eo && !go) {
		fprintf(stderr, "%s --lld: G(N) = 0, the measures are undefined\n", cfg->name);
		return 1;
	}
	mpq_t v, tot; mpq_init(v); mpq_init(tot);
	if (lo) printf("%.15e\n", mpq_log(H[0]));
	else if (eo) gmp_printf("%Zd\n%Zd\n", mpq_numref(H[0]), mpq_denref(H[0]));
	else if (go) { lld_put(H[0], 0); printf("\n"); }
	else if (to) for (r = 0; r < R; r++) { mpq_div(v, H[1+r], H[0]); lld_put(v, dbg); printf("\n"); }
	else if (qo) for (k = 0; k < M; k++) {
		for (r = 0; r < R; r++) { lld_put(Q[k*R+r], dbg); if (r < R-1) printf(" "); }
		printf("\n");
	} else {
		printmodel(q);
		printf("\n========== Performance Metrics (%s --lld) ==========\n", cfg->name);
		printf("G = "); lld_put(H[0], dbg); printf("\n");
		if (!dbg) printf("log(G) = %.15e\n", mpq_log(H[0]));
		printf("\nX (throughputs):\n");
		for (r = 0; r < R; r++) { mpq_div(v, H[1+r], H[0]); printf("X[%d] = ", r+1); lld_put(v, dbg); printf("\n"); }
		printf("\nQ (mean queue lengths):\n");
		for (k = 0; k < M; k++) {
			printf("Q[%d] =", k+1); mpq_set_ui(tot, 0, 1);
			for (r = 0; r < R; r++) { mpq_add(tot, tot, Q[k*R+r]); printf("\t"); lld_put(Q[k*R+r], dbg); }
			printf("\t(total: "); lld_put(tot, dbg); printf(")\n");
		}
		printf("=========================================\n");
	}
	mpq_clear(v); mpq_clear(tot);
	sg_mpq_arr_free(H, R+1); sg_mpq_arr_free(Q, M*R);
	return 0;
}

#endif
