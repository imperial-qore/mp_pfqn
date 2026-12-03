/* automom - pick and run the fastest exact solver of the MoM family for a model.
 *
 * For each candidate solver the work is estimated in closed form from its
 * own basis sizes (exact formulas, checked against binmom/bincomom -v):
 *   mom basis   d_m(r) = r [C(M+r-1,r) + C(M+r-2,r-1)]
 *   comom basis d_c(r) = (M+1) C(M+r-1,r-1)
 *   gcomom      U_r = sum over its sub-model family of |support| C(D+r-1,r-1)
 *   gmom        sum over its model tree (Bmax = 1 for gmom, R-1 for gmomb) of
 *               colA^3 + N_r colA^2, colA = r C(d+l-1,l), l = max(1, r-min(d,Bmax))
 *   ca          prod_r (N_r+1) R sum_k mi_k
 * and the bit size b of G for the cost of one rational operation, from the
 * a-priori bounds of util/gbound.h (log2 G_up plus the denominator bound),
 * which also give the exact prime count of mommod/comommod.  The cost is
 * theoretical only, with no machine-dependent constants: W operations of
 * cost n log2(n+1)^2 word operations each for exact rationals on n = b/64 + 1
 * limbs (quasi-linear multiplication plus the gcd of canonicalization), and
 * of cost 1 for the modular solvers, whose W already counts every prime.
 *
 * The candidates allowed by the model (domain, flags) are ranked by predicted
 * cost and run in that order until one succeeds: a refusal (binmom on mixed
 * think times or a singular system, gmom -X on a singular system) or a
 * failure moves on to the next.  --race runs the first two at once when
 * their predictions are close and keeps the first to succeed.  Closed load-dependent models
 * are ranked among ca --ld and the --lld modes of mom, comom, gcomom, gmom and
 * gmomb, each also with --mod (features_ld), ca --ld last as the never-singular resort; models with open classes are refused; a fractional multiplicity
 * (util.h qn_mult) only to mom, comom, gcomom and gmom/gmomb.
 *
 * -P (marginal queue-length distributions) ranks the marginal solvers
 * instead: camarg, promom, progmom, progmomb (progmom --bmax R-1) and
 * progcomom, with the work of their G counterparts times M stations and
 * Nt+1 lifted values per step, at the same rational operation cost. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <unistd.h>
#include <libgen.h>
#include <limits.h>
#include <sys/wait.h>
#include <signal.h>
#include <fcntl.h>
#include <gmp.h>
#include "util.h"
#include "gbound.h"

enum { S_CA, S_MOM, S_COMOM, S_GCOMOM, S_GMOM, S_BINMOM, S_BINCOMOM, S_MOMMOD, S_COMOMMOD, S_GMOMB, NSOLV };
static const char* NAME[NSOLV] = { "ca", "mom", "comom", "gcomom", "gmom", "mom_bin", "comom_bin", "mom_mod", "comom_mod", "gmomb" };
/* gmomb is bin/gmom --bmax R-1, the branching factor that brings every
 * sub-model with R-1 or more queues to basis level 1 (PEVA'11) */
/* mom_mod/comom_mod are bin/mom --mod and bin/comom --mod (the mommod and
 * comommod engines) */
/* mom_bin/comom_bin are bin/mom --bin and bin/comom --bin (binmom/,
 * bincomom/: binary splitting of each class's steps) */
static const char* BIN[NSOLV]  = { "ca", "mom", "comom", "gcomom", "gmom", "mom", "comom", "mom", "comom", "gmom" };
static const bool HAS_J[NSOLV] = { false, true, true, true, true, true, true, true, true, true };

/* -P: marginal distributions */
enum { P_CAMARG, P_PROMOM, P_PROGMOM, P_PROGMOMB, P_PROGCOMOM, NMARG };
/* ca_prob is bin/ca --prob (camarg), mom_prob bin/mom --prob (promom), gmom_prob gmom --prob (progmom),
 * gmomb_prob gmom --prob --bmax R-1, gcomom_prob gcomom --prob (progcomom) */
static const char* MNAME[NMARG] = { "ca_prob", "mom_prob", "gmom_prob", "gmomb_prob", "gcomom_prob" };
static const char* MBIN[NMARG]  = { "ca", "mom", "gmom", "gmom", "gcomom" };
static const bool MHAS_J[NMARG] = { false, false, true, true, true };

/* closed load-dependent models: ca --ld, or a fixed-rate solver with --lld
 * (util/lld.h: limited load-dependent stations as a sum of fixed-rate models) */
enum { L_CALD, L_MOM, L_COMOM, L_GCOMOM, L_GMOM, L_GMOMB,
       L_MOMMOD, L_COMOMMOD, L_GCOMOMMOD, L_GMOMMOD, L_GMOMBMOD, NLD };
/* *_lld_mod: --lld --mod, each piece by the solver's multi-modular engine */
static const char* LNAME[NLD] = { "ca_ld", "mom_lld", "comom_lld", "gcomom_lld", "gmom_lld", "gmomb_lld",
                                  "mom_lld_mod", "comom_lld_mod", "gcomom_lld_mod", "gmom_lld_mod", "gmomb_lld_mod" };
static const char* LBIN[NLD]  = { "ca", "mom", "comom", "gcomom", "gmom", "gmom",
                                  "mom", "comom", "gcomom", "gmom", "gmom" };
static const bool LHAS_J[NLD] = { false, true, true, true, true, true, true, true, true, true, true };
static bool l_mod(int s) { return s >= L_MOMMOD; }
static bool l_gmom(int s) { return s == L_GMOM || s == L_GMOMB || s == L_GMOMMOD || s == L_GMOMBMOD; }
static bool l_gmomb(int s) { return s == L_GMOMB || s == L_GMOMBMOD; }

/* how to start one candidate: binary, extra arguments, whether it takes -j */
typedef struct { const char* name; const char* bin; const char* xa[6]; bool hasj; } runspec;
static int GMOMB_B = 2;   /* R-1, set in main */
static char GMOMB_S[16] = "2";
static runspec spec_g(int s)
{
	runspec r = { NAME[s], BIN[s], { NULL }, HAS_J[s] };
	int n = 0;
	if (s == S_GMOM || s == S_GMOMB) r.xa[n++] = "-X";   /* never an approximate perturbation */
	if (s == S_GMOMB) { r.xa[n++] = "--bmax"; r.xa[n++] = GMOMB_S; }
	if (s == S_MOMMOD || s == S_COMOMMOD) r.xa[n++] = "--mod";
	if (s == S_BINMOM || s == S_BINCOMOM) r.xa[n++] = "--bin";
	return r;
}
/* promom/progmom fall back to interpolation over Nt+1 full solves on a
 * singular system; with -X they decline and the next candidate (at worst
 * camarg, which is never singular) takes over.  progcomom keeps its fallback:
 * -X would also switch off its convolution sub-models, its direct route on
 * singular sub-models. */
static runspec spec_m(int s)
{
	runspec r = { MNAME[s], MBIN[s], { NULL }, MHAS_J[s] };
	int n = 0;
	r.xa[n++] = "--prob";   /* ca_prob is ca --prob (camarg) */
	if (s == P_PROMOM || s == P_PROGMOM || s == P_PROGMOMB) r.xa[n++] = "-X";
	if (s == P_PROGMOMB) { r.xa[n++] = "--bmax"; r.xa[n++] = GMOMB_S; }
	return r;
}

/* gmom(b) --lld run with -X: a fixed-rate piece singular for gmom's basis
 * would go to exact interpolation over Q, far slower than the next
 * candidate (at worst ca --ld, never singular) */
static runspec spec_l(int s)
{
	runspec r = { LNAME[s], LBIN[s], { NULL }, LHAS_J[s] };
	int n = 0;
	if (s == L_CALD) { r.xa[n++] = "--ld"; return r; }   /* ca --ld (cald/) */
	r.xa[n++] = "--lld";
	if (l_mod(s)) r.xa[n++] = "--mod";
	if (l_gmom(s)) r.xa[n++] = "-X";
	if (l_gmomb(s)) { r.xa[n++] = "--bmax"; r.xa[n++] = GMOMB_S; }
	return r;
}

static double lnck(int n, int k) { if (k < 0 || n < k) return -INFINITY; return lgamma(n+1.0) - lgamma(k+1.0) - lgamma(n-k+1.0); }
static double nckd(int n, int k) { return exp(lnck(n, k)); }

/* ---- gcomom family: copy vectors closed under removing one copy of each of
 * the top min(R-1, |support|) support stations (same rule as gcomom) ---- */
typedef struct { int M, n, cap, hcap; int* v; int* key; } fam;
static uint64_t code(const int* v, int M) { uint64_t h = 1469598103934665603ULL; for (int k = 0; k < M; k++) { h ^= (uint64_t)(v[k]+1); h *= 1099511628211ULL; } return h; }
static int fam_add(fam* F, const int* v)
{
	uint64_t h = code(v, F->M) & (F->hcap-1);
	while (F->key[h] >= 0) { if (!memcmp(F->v + (size_t)F->key[h]*F->M, v, F->M*sizeof(int))) return 0; h = (h+1) & (F->hcap-1); }
	if (F->n == F->cap) { F->cap *= 2; F->v = realloc(F->v, (size_t)F->cap*F->M*sizeof(int)); }
	memcpy(F->v + (size_t)F->n*F->M, v, F->M*sizeof(int));
	F->key[h] = F->n++;
	if (2*F->n > F->hcap) {
		free(F->key); F->hcap *= 2; F->key = malloc(F->hcap*sizeof(int));
		for (int z = 0; z < F->hcap; z++) F->key[z] = -1;
		for (int z = 0; z < F->n; z++) { uint64_t g = code(F->v + (size_t)z*F->M, F->M) & (F->hcap-1); while (F->key[g] >= 0) g = (g+1) & (F->hcap-1); F->key[g] = z; }
	}
	return 1;
}

/* fractional multiplicity mi/mden (util.h): a never-removed base fb[k] =
 * mi % mden plus vfull[k] = mi / mden removable copies, as in gcomom and
 * gmom; integer models have fb = 0, vfull = mi */
static void split_mi(qnmodel* q, int* fb, int* vfull)
{
	int d = qn_mden(q);
	for (int k = 0; k < q->M; k++) { fb[k] = q->mi[k] % d; vfull[k] = q->mi[k] / d; }
}

static fam fam_new(int M)
{
	fam F = { M, 0, 1024, 4096, NULL, NULL };
	F.v = malloc((size_t)F.cap*M*sizeof(int)); F.key = malloc(F.hcap*sizeof(int));
	for (int z = 0; z < F.hcap; z++) F.key[z] = -1;
	return F;
}

/* U[r] for r = 1..R; returns the family size, or -1 above cap */
static long gcomom_unknowns(qnmodel* q, double* U, long cap)
{
	int M = q->M, R = q->R;
	fam F = fam_new(M);
	int* t = malloc(M*sizeof(int)); int* fb = malloc(M*sizeof(int)); int* vf = malloc(M*sizeof(int));
	split_mi(q, fb, vf);
	fam_add(&F, vf);
	for (int r = 1; r <= R; r++) U[r] = 0;
	long n = 0;
	for (int id = 0; id < F.n; id++) {
		if (F.n > cap) { n = -1; break; }
		int* v = F.v + (size_t)id*M, nt = 0, nrem = 0;
		for (int k = 0; k < M; k++) { if (v[k] > 0 || fb[k] > 0) nt++; if (v[k] > 0) nrem++; }
		int D = nrem >= R-1 ? 1 : (nt > 0 ? nt : 1);
		for (int r = 1; r <= R; r++) U[r] += nt * nckd(D + r - 1, r - 1);
		int nb = MIN(R-1, nrem), seen = 0;
		for (int k = M-1; k >= 0 && seen < nb; k--) {
			if (v[k] <= 0) continue;
			seen++;
			memcpy(t, F.v + (size_t)id*M, M*sizeof(int)); t[k]--;
			int any = 0; for (int z = 0; z < M; z++) if (t[z] || fb[z]) { any = 1; break; }
			if (any) fam_add(&F, t);
			v = F.v + (size_t)id*M;   /* fam_add may move F.v */
		}
	}
	if (n == 0) n = F.n;
	free(F.v); free(F.key); free(t); free(fb); free(vf);
	return n;
}

/* ---- gmom model tree (gmom/main.c gtree_new) on copy vectors: support d
 * = stations with a copy or a fractional base; a copy is removable unless
 * it is the last one of a one-station model without base; the GCEs remove
 * one copy of each of the last ntag = min(Bmax, #removable) of them; basis
 * level max(1, r - Bc), Bc = 1 for d = 1 else ntag.  Unit multiplicities
 * give the distinct-queue tree.  Returns sum_{r>=2} sum_models colA^3 +
 * N_r colA^2, INFINITY above cap models ---- */
static double gmom_work(qnmodel* q, int bmax, long cap, double lift)
{
	int M = q->M, R = q->R;
	if (R < 2) return INFINITY;
	fam F = fam_new(M);
	int* t = malloc(M*sizeof(int)); int* fb = malloc(M*sizeof(int)); int* vf = malloc(M*sizeof(int));
	int* rem = malloc(M*sizeof(int));
	split_mi(q, fb, vf);
	fam_add(&F, vf);
	double W = 0;
	for (int id = 0; id < F.n; id++) {
		if (F.n > cap) { W = INFINITY; break; }
		int* v = F.v + (size_t)id*M, d = 0, nrem = 0;
		for (int k = 0; k < M; k++) if (v[k] > 0 || fb[k] > 0) d++;
		for (int k = 0; k < M; k++)
			if (v[k] >= 1 && (d >= 2 || v[k] >= 2 || fb[k])) rem[nrem++] = k;
		int ntag = nrem < bmax ? nrem : bmax, Bc = (d == 1) ? 1 : ntag;
		for (int r = 2; r <= R; r++) {
			int l = r - Bc; if (l < 1) l = 1;
			double colA = r * nckd(d + l - 1, l);
			W += colA*colA*colA + lift * (double)q->N[r-1] * colA*colA;
		}
		for (int c = 0; c < ntag; c++) {
			memcpy(t, F.v + (size_t)id*M, M*sizeof(int)); t[rem[nrem - ntag + c]]--;
			fam_add(&F, t);
		}
	}
	free(F.v); free(F.key); free(t); free(fb); free(vf); free(rem);
	return W;
}

/* ---- model features ---- */
typedef struct {
	int M, R, Ntot; double bits;
	bool ld, open, mi1, frac, zmixed, distinct_rows;
	double W[NSOLV];          /* structural work, INFINITY = not estimated */
	double WL[NLD];           /* load-dependent models: cald and the --lld solvers */
	double caldq;             /* cald's extra factor for -q (one table per station left out) */
	int V; double pieces;     /* --lld: limit sum and fixed-rate solves */
	double np;                /* primes of a modular solve (61 bits each) */
	double WP[NMARG];         /* the same for the marginal solvers (-P) */
	long famsize;
} feat;

static void features(qnmodel* q, feat* f)
{
	int M = q->M, R = q->R;
	memset(f, 0, sizeof *f);
	f->M = M; f->R = R;
	f->ld = q->isLD; f->open = q->hasOpen;
	for (int r = 0; r < R; r++) { if (q->N[r] < 0) f->open = true; else f->Ntot += q->N[r]; }
	f->mi1 = true; long smi = 0;
	f->frac = qn_mden(q) > 1;
	for (int k = 0; k < M; k++) { if (q->mi[k] != 1) f->mi1 = false; smi += q->mi[k]; }
	int nz = 0, zz = 0; for (int r = 0; r < R; r++) { if (mpz_sgn(q->Z[r])) nz++; else zz++; }
	f->zmixed = nz > 0 && zz > 0;
	if (f->ld || f->open) { f->bits = 0; for (int s = 0; s < NSOLV; s++) f->W[s] = INFINITY; for (int s = 0; s < NMARG; s++) f->WP[s] = INFINITY; return; }
	/* bits of G (numerator, given the denominator bound) and the modulus
	 * that mommod/comommod draw primes for (util/gbound.h) */
	mpz_t* D = malloc((1 + q->R + q->M * q->R) * sizeof(mpz_t));
	long modbits = gb_modbits(q, D);
	double lg = gb_log2_G(q, q->N, -1);
	double bits = (isfinite(lg) && lg > 0 ? lg : 0) + (double)mpz_sizeinbase(D[0], 2);
	for (int i = 0; i < (1 + q->R + q->M * q->R); i++) mpz_clear(D[i]);
	free(D);
	f->bits = bits;

	double ca = R * (double)smi; for (int r = 0; r < R; r++) ca *= (q->N[r] + 1.0);
	double mom = 0, binmom = 0, comom = 0, bincomom = 0;
	double gmom = gmom_work(q, 1, 400000, 1), gmomb = R >= 3 ? gmom_work(q, R-1, 400000, 1) : INFINITY;
	for (int r = 1; r <= R; r++) {
		int Nr = q->N[r-1];
		double dm = r * (nckd(M+r-1, r) + nckd(M+r-2, r-1));
		double dc = (M + 1) * nckd(M+r-1, r-1);
		double sm = dm*dm*M, ss = (double)Nr * dm * (M+1);
		mom += sm + ss;
		binmom += sm + ((Nr >= 2*dm*dm) ? dm*dm*dm*log2(Nr+1.0) : ss);
		comom += dc*dc*dc + (double)Nr*dc*dc;
		bincomom += dc*dc*dc + ((Nr - M - 1 >= 2*dc*dc) ? dc*dc*dc*log2(Nr+1.0) : (double)Nr*dc*dc);
	}
	double U[64]; double gc = 0;
	f->famsize = (R < 63) ? gcomom_unknowns(q, U, 400000) : -1;
	if (f->famsize > 0) for (int r = 1; r <= R; r++) gc += U[r] * (q->N[r-1] + (double)R*R) * R;
	double np = (modbits > 0 ? modbits : 2.0 * bits) / 60.0 + 1;   /* primes of 61 bits */
	f->W[S_CA] = ca; f->W[S_MOM] = mom; f->W[S_COMOM] = comom;
	f->W[S_GCOMOM] = f->famsize > 0 ? gc : INFINITY;
	f->W[S_GMOM] = gmom > 0 ? gmom : INFINITY;
	f->W[S_GMOMB] = gmomb > 0 ? gmomb : INFINITY;
	f->W[S_BINMOM] = binmom; f->W[S_BINCOMOM] = bincomom;
	f->W[S_MOMMOD] = mom * np; f->W[S_COMOMMOD] = comom * np;
	f->np = np;

	/* marginal solvers: one run per station, Nt+1 lifted values per step.
	 * camarg: a Buzen convolution over the lattice per station; promom: a
	 * dense LU of mom's level system at every step plus Nt+1 solves;
	 * progmom/progcomom: their G recursion with Nt+1 back-substitutions per
	 * step (factorizations per class, as in gmom/gcomom) */
	double lift = f->Ntot + 1.0, prom = 0, gcp = 0;
	for (int r = 1; r <= R; r++) {
		double dm = r * (nckd(M+r-1, r) + nckd(M+r-2, r-1));
		prom += dm*dm*dm + (double)q->N[r-1] * (dm*dm*dm + lift*dm*dm);
	}
	if (f->famsize > 0) for (int r = 1; r <= R; r++) gcp += U[r] * (q->N[r-1] * lift + (double)R*R) * R;
	double pgm = gmom_work(q, 1, 400000, lift), pgmb = R >= 3 ? gmom_work(q, R-1, 400000, lift) : INFINITY;
	f->WP[P_CAMARG] = ca / smi * M * (smi + 1.0);   /* M x (copies+1) x R x lattice */
	f->WP[P_PROMOM] = M * prom;
	f->WP[P_PROGMOM] = pgm > 0 && isfinite(pgm) ? M * pgm : INFINITY;
	f->WP[P_PROGMOMB] = pgmb > 0 && isfinite(pgmb) ? M * pgmb : INFINITY;
	f->WP[P_PROGCOMOM] = f->famsize > 0 ? M * gcp : INFINITY;
}

/* Closed load-dependent model.  --lld (util/lld.h) solves one fixed-rate
 * model per population N-d, 0 <= d <= N, |d| <= V = min(Nt, sum_k mi_k
 * (s_k - 1)), s_k the rate limit of station k, with demands L_kr/mu_k(s_k)
 * scaled to integers: its work is the number of pieces times the solver's W
 * on that model at N (an upper bound, the pieces have fewer jobs), at the
 * rational cost of its bit size.  ca --ld convolves over the population
 * lattice: per load-dependent station (or replicated one, folded into a
 * load-dependent station) a sum over the sub-lattice of every point,
 * prod_r (N_r+1)(N_r+2)/2; per single-server station and the delay an
 * in-place update, R x lattice; -q repeats the table with each station left
 * out (caldq = M+1). */
static void features_ld(qnmodel* q, feat* f)
{
	int M = q->M, R = q->R, Nt = f->Ntot, k, r;
	for (int s = 0; s < NLD; s++) f->WL[s] = INFINITY;
	double lat = 1, sub = 1;
	for (r = 0; r < R; r++) { lat *= q->N[r] + 1.0; sub *= (q->N[r] + 1.0) * (q->N[r] + 2.0) / 2.0; }
	double cald = lat * R;   /* delay */
	int V = 0;
	mpq_t* a = malloc(M * sizeof(mpq_t));
	for (k = 0; k < M; k++) {
		int sk = Nt;
		while (sk > 1 && mpq_equal(q->mu[k][sk-2], q->mu[k][Nt-1])) sk--;
		if (sk < 1) sk = 1;
		mpq_init(a[k]); mpq_set(a[k], q->mu[k][sk-1]);
		int dem = 0; for (r = 0; r < R; r++) if (mpz_sgn(q->L[k][r])) dem = 1;
		if (q->mi[k] == 0 || !dem) continue;
		V += q->mi[k] * (sk - 1);
		bool li = sk == 1 && q->mi[k] == 1;
		cald += li ? lat * R : sub;
	}
	if (V > Nt) V = Nt;
	f->WL[L_CALD] = cald; f->caldq = M + 1.0; f->V = V;
	/* pieces: vectors d <= N with |d| <= V, counted by sum over classes */
	double* c = calloc(V + 1, sizeof(double)); c[0] = 1;
	for (r = 0; r < R; r++) {
		double* c2 = calloc(V + 1, sizeof(double));
		for (int t = 0; t <= V; t++) if (c[t] > 0) for (int x = 0; x <= q->N[r] && t + x <= V; x++) c2[t+x] += c[t];
		free(c); c = c2;
	}
	f->pieces = 0; for (int t = 0; t <= V; t++) f->pieces += c[t];
	free(c);
	if (f->frac) { for (k = 0; k < M; k++) mpq_clear(a[k]); free(a); return; }   /* --lld refuses */
	/* the fixed-rate model of the pieces: demands L_kr/mu_k(s_k), scaled by
	 * D = lcm of the numerators of mu_k(s_k), think times D Z */
	qnmodel g = *q;
	mpz_t D, z; mpz_init_set_ui(D, 1); mpz_init(z);
	for (k = 0; k < M; k++) mpz_lcm(D, D, mpq_numref(a[k]));
	g.L = malloc(M * sizeof(mpz_t*)); g.Z = malloc(R * sizeof(mpz_t));
	for (k = 0; k < M; k++) {
		g.L[k] = malloc(R * sizeof(mpz_t));
		mpz_divexact(z, D, mpq_numref(a[k])); mpz_mul(z, z, mpq_denref(a[k]));
		for (r = 0; r < R; r++) { mpz_init(g.L[k][r]); mpz_mul(g.L[k][r], q->L[k][r], z); }
	}
	for (r = 0; r < R; r++) { mpz_init(g.Z[r]); mpz_mul(g.Z[r], q->Z[r], D); }
	g.isLD = 0; g.mu = NULL;
	feat fs; features(&g, &fs);
	f->bits = fs.bits; f->famsize = fs.famsize;
	f->WL[L_MOM] = f->pieces * fs.W[S_MOM];
	f->WL[L_COMOM] = f->pieces * fs.W[S_COMOM];
	f->WL[L_GCOMOM] = f->pieces * fs.W[S_GCOMOM];
	f->WL[L_GMOM] = f->pieces * fs.W[S_GMOM];
	f->WL[L_GMOMB] = f->pieces * fs.W[S_GMOMB];
	/* --mod: word operations over every prime, as mom_mod/comom_mod */
	f->WL[L_MOMMOD] = f->pieces * fs.W[S_MOMMOD];
	f->WL[L_COMOMMOD] = f->pieces * fs.W[S_COMOMMOD];
	f->WL[L_GCOMOMMOD] = f->pieces * fs.W[S_GCOMOM] * fs.np;
	f->WL[L_GMOMMOD] = f->pieces * fs.W[S_GMOM] * fs.np;
	f->WL[L_GMOMBMOD] = f->pieces * fs.W[S_GMOMB] * fs.np;
	for (k = 0; k < M; k++) { for (r = 0; r < R; r++) mpz_clear(g.L[k][r]); free(g.L[k]); mpq_clear(a[k]); }
	for (r = 0; r < R; r++) mpz_clear(g.Z[r]);
	free(g.L); free(g.Z); free(a); mpz_clear(D); mpz_clear(z);
}

/* ca --ld has no -d; gmomb needs three classes */
static bool allowed_l(const feat* f, int s, bool dbg)
{
	if (!isfinite(f->WL[s])) return false;
	if (s == L_CALD) return !dbg;
	return !l_gmomb(s) || f->R >= 3;
}

static double ratop(const feat* f);
static double predict_l(const feat* f, int s, int threads, bool qflag)
{
	/* the modular candidates count word operations over all primes */
	double t = fmax(f->WL[s], 1.0) * (l_mod(s) ? 1.0 : ratop(f));
	if (s == L_CALD && qflag) t *= f->caldq;
	/* primes in parallel (modular), sub-models of one level (gcomom, gmomb) */
	if (threads > 1 && (l_mod(s) || s == L_GCOMOM || s == L_GMOMB)) t /= threads;
	return t;
}

/* -P: integer multiplicities only (the marginal at one copy) */
static bool allowed_m(const feat* f, int s)
{
	if (!isfinite(f->WP[s]) || f->frac) return false;
	return s != P_PROGMOMB || f->R >= 3;
}

/* word operations per exact rational operation on numbers of b bits:
 * n = b/64 + 1 limbs, quasi-linear multiplication plus the gcd that
 * canonicalizes every result, n log2(n+1)^2 */
static double ratop(const feat* f)
{
	double n = f->bits / 64.0 + 1.0, lg = log2(n + 1.0);
	return n * lg * lg;
}

static double predict_m(const feat* f, int s, int threads)
{
	double t = fmax(f->WP[s], 1.0) * ratop(f);
	/* sub-models of one level in parallel, ideally */
	if (threads > 1 && (s == P_PROGCOMOM || s == P_PROGMOMB)) t /= threads;
	return t;
}

static bool allowed(const feat* f, int s, bool dbg)
{
	if (!isfinite(f->W[s])) return false;
	/* fractional multiplicities: only the solvers that accept them */
	if (f->frac && s != S_MOM && s != S_COMOM && s != S_GCOMOM && s != S_GMOM && s != S_GMOMB) return false;
	switch (s) {
	case S_GMOM:   return f->R >= 2 && !dbg;
	case S_GMOMB:  return f->R >= 3 && !dbg;
	case S_BINMOM: return !f->zmixed;
	case S_MOMMOD: return !dbg;          /* no -d */
	default:       return true;
	}
}

static double predict(const feat* f, int s, int threads)
{
	/* the modular solvers work in machine words: their W counts word
	 * operations over all primes */
	bool modular = (s == S_MOMMOD || s == S_COMOMMOD);
	double t = fmax(f->W[s], 1.0) * (modular ? 1.0 : ratop(f));
	/* ideal parallel speedup: independent primes, and the sub-models of one
	 * level in gcomom/gmomb (gmom's Bmax = 1 tree is a chain) */
	if (threads > 1 && (modular || s == S_GCOMOM || s == S_GMOMB)) t /= threads;
	return t;
}

/* ---- running a solver ---- */
static char BINDIR[PATH_MAX];

/* start a candidate; its stdout goes to outfd (-1: inherited), its stderr
 * to /dev/null if quiet */
static pid_t spawn(const runspec* rs, char** flags, int nflags, const char* jarg, const char* model, int outfd, bool quiet)
{
	char path[PATH_MAX + 64];
	snprintf(path, sizeof path, "%s/%s", BINDIR, rs->bin);
	char* av[40]; int n = 0;
	av[n++] = (char*) rs->bin;
	for (int i = 0; i < nflags; i++) av[n++] = flags[i];
	for (int i = 0; i < 6 && rs->xa[i]; i++) av[n++] = (char*) rs->xa[i];
	if (jarg && rs->hasj) { av[n++] = "-j"; av[n++] = (char*) jarg; }
	av[n++] = (char*) model; av[n] = NULL;
	fflush(stdout); fflush(stderr);
	pid_t p = fork();
	if (p == 0) {
		if (outfd >= 0) dup2(outfd, 1);
		if (quiet) { int dn = open("/dev/null", O_WRONLY); if (dn >= 0) dup2(dn, 2); }
		execv(path, av); fprintf(stderr, "automom: cannot run %s\n", path); _exit(127);
	}
	return p;
}

static int wait_rc(pid_t p) { int st; if (waitpid(p, &st, 0) < 0) return 128; return WIFEXITED(st) ? WEXITSTATUS(st) : 128; }

static void copy_out(int fd)
{
	char buf[65536]; ssize_t k;
	lseek(fd, 0, SEEK_SET);
	while ((k = read(fd, buf, sizeof buf)) > 0) fwrite(buf, 1, k, stdout);
	fflush(stdout);
}

static int run(const runspec* s, char** flags, int nflags, const char* jarg, const char* model)
{
	return wait_rc(spawn(s, flags, nflags, jarg, model, -1, false));
}

static int tmpfile_fd(void)
{
	char tmpl[] = "/tmp/automom.XXXXXX";
	int fd = mkstemp(tmpl);
	if (fd >= 0) unlink(tmpl);
	return fd;
}

/* buffered run: the output of a failed attempt is discarded */
static int run_capture(const runspec* s, char** flags, int nflags, const char* jarg, const char* model, bool quiet)
{
	int fd = tmpfile_fd();
	if (fd < 0) return run(s, flags, nflags, jarg, model);
	int rc = wait_rc(spawn(s, flags, nflags, jarg, model, fd, quiet));
	if (rc == 0) copy_out(fd);
	close(fd);
	return rc;
}

/* run a and b at once, keep the first to succeed and kill the other;
 * returns 0, or nonzero if both failed.  Both run with stderr discarded. */
static int race(const runspec* a, const runspec* b, char** flags, int nflags, const char* jarg, const char* model, bool explain)
{
	int fa = tmpfile_fd(), fb = tmpfile_fd();
	if (fa < 0 || fb < 0) { if (fa >= 0) close(fa); if (fb >= 0) close(fb); return -1; }
	pid_t pa = spawn(a, flags, nflags, jarg, model, fa, true);
	pid_t pb = spawn(b, flags, nflags, jarg, model, fb, true);
	int rc = 1;
	for (int left = 2; left > 0; left--) {
		int st; pid_t w = waitpid(-1, &st, 0);
		if (w != pa && w != pb) { left++; continue; }
		int ok = WIFEXITED(st) && WEXITSTATUS(st) == 0;
		bool isa = (w == pa);
		if (isa) pa = 0; else pb = 0;
		if (ok) {
			pid_t other = isa ? pb : pa;
			if (other > 0) { kill(other, SIGKILL); waitpid(other, NULL, 0); }
			if (explain) fprintf(stderr, "automom: race won by %s\n", (isa ? a : b)->name);
			copy_out(isa ? fa : fb);
			rc = 0; break;
		}
	}
	close(fa); close(fb);
	return rc;
}

static void usage(const char* p)
{
	printf("Usage: %s [options] model.qn\n", p);
	printf("Runs the exact solver of the MoM family predicted to be fastest for the model.\n");
	printf("  -l -e -g -t -q   output, as in every solver (-d is passed through; its format is the solver's)\n");
	printf("  -P               marginal queue-length distributions instead: the fastest of ca_prob, mom_prob,\n");
	printf("                   gmom_prob, gmomb_prob (gmom --prob --bmax R-1) and gcomom_prob, -P passed on\n");
	printf("  -j n             threads, for the solvers that take -j\n");
	printf("  --explain        print the candidates, their predicted costs (word operations) and the choice\n");
	printf("  --dry-run        print the choice and exit\n");
	printf("  --solver NAME    run NAME (one of ca mom comom gcomom gmom gmomb mom_bin comom_bin mom_mod comom_mod;\n");
	printf("                   gmomb is gmom --bmax R-1; with -P one of ca_prob mom_prob gmom_prob gmomb_prob gcomom_prob;\n");
	printf("                   on a load-dependent model one of ca_ld mom_lld comom_lld gcomom_lld gmom_lld gmomb_lld,\n");
	printf("                   or the --lld --mod ones: mom_lld_mod comom_lld_mod gcomom_lld_mod gmom_lld_mod gmomb_lld_mod)\n");
	printf("  --race           run the two best candidates at once when the second's predicted cost is\n");
	printf("                   within 3x of the first, keep the first to finish (stderr discarded)\n");
	printf("  --features       print the cost features (W per solver, bit size of G)\n");
}

int main(int argc, char** argv)
{
	char* flags[16]; int nf = 0;
	bool explain = false, dry = false, featmode = false, dbg = false, racing = false, marg = false;
	const char* jarg = NULL; const char* force = NULL; char* file = NULL;
	for (int i = 1; i < argc; i++) {
		const char* a = argv[i];
		if (!strcmp(a, "-l") || !strcmp(a, "-e") || !strcmp(a, "-g") || !strcmp(a, "-t") || !strcmp(a, "-q") || !strcmp(a, "-d")) {
			if (nf < 15) flags[nf++] = argv[i];
			if (!strcmp(a, "-d")) dbg = true;
		}
		else if (!strcmp(a, "-P") || !strcmp(a, "--prob")) marg = true;
		else if (!strcmp(a, "-j") && i+1 < argc) jarg = argv[++i];
		else if (!strcmp(a, "--explain")) explain = true;
		else if (!strcmp(a, "--dry-run")) { dry = true; explain = true; }
		else if (!strcmp(a, "--features")) featmode = true;
		else if (!strcmp(a, "--race")) racing = true;
		else if (!strcmp(a, "--solver") && i+1 < argc) force = argv[++i];
		else if (!strcmp(a, "-h") || !strcmp(a, "--help")) { usage(argv[0]); return 0; }
		else if (a[0] == '-') { fprintf(stderr, "automom: unknown option %s\n", a); return 1; }
		else file = argv[i];
	}
	if (!file) { usage(argv[0]); return 1; }
	if (marg && nf > 0) {
		fprintf(stderr, "automom: -P cannot be combined with -l -e -g -t -q -d (the marginal solvers'\n"
		                "  -q is a per-station total, not Q_kr)\n");
		return 1;
	}
	/* solvers live next to this binary */
	char self[PATH_MAX]; ssize_t L = readlink("/proc/self/exe", self, sizeof self - 1);
	if (L > 0) { self[L] = 0; snprintf(BINDIR, sizeof BINDIR, "%s", dirname(self)); } else snprintf(BINDIR, sizeof BINDIR, "./bin");

	qn_allow_rational_mi = 1;   /* fractional mi: routed to mom/comom/gcomom/gmom */
	qnmodel* q = readmodel(file);
	if (!q) { fprintf(stderr, "automom: cannot read %s\n", file); return 1; }
	nckinit(MAXNCKTABLE - 1, MAXNCKTABLE - 1);
	feat f; features(q, &f);
	GMOMB_B = q->R - 1 > 0 ? q->R - 1 : 1;
	snprintf(GMOMB_S, sizeof GMOMB_S, "%d", GMOMB_B);
	int threads = jarg ? atoi(jarg) : 1;

	if (featmode && marg) {
		printf("M %d R %d Ntot %d bits %.1f famsize %ld\n", f.M, f.R, f.Ntot, f.bits, f.famsize);
		for (int s = 0; s < NMARG; s++) printf("%s %.6e %d\n", MNAME[s], f.WP[s], allowed_m(&f, s));
		return 0;
	}
	if (featmode && f.ld && !f.open) {
		features_ld(q, &f);
		printf("M %d R %d Ntot %d bits %.1f V %d pieces %.0f\n", f.M, f.R, f.Ntot, f.bits, f.V, f.pieces);
		for (int s = 0; s < NLD; s++) printf("%s %.6e %d\n", LNAME[s], f.WL[s], allowed_l(&f, s, false));
		return 0;
	}
	if (featmode) {
		printf("M %d R %d Ntot %d bits %.1f famsize %ld\n", f.M, f.R, f.Ntot, f.bits, f.famsize);
		for (int s = 0; s < NSOLV; s++) printf("%s %.6e %d\n", NAME[s], f.W[s], allowed(&f, s, false));
		return 0;
	}

	if (marg) {
		if (f.ld || f.open || f.frac) {
			fprintf(stderr, "automom: -P needs a closed model with load-independent stations and integer\n"
			                "  multiplicities (no marginal solver covers %s)\n",
			        f.open ? "open/mixed classes" : f.ld ? "load-dependent stations" : "fractional multiplicities");
			return 1;
		}
		char* pflag[1] = { "-P" };
		int ord[NMARG], n = 0; double pt[NMARG];
		for (int s = 0; s < NMARG; s++) {
			pt[s] = allowed_m(&f, s) ? predict_m(&f, s, threads) : INFINITY;
			if (force) { if (!strcmp(force, MNAME[s])) ord[n++] = s; }
			else if (isfinite(pt[s])) ord[n++] = s;
		}
		if (force && n == 0) { fprintf(stderr, "automom: unknown marginal solver %s\n", force); return 1; }
		for (int i = 0; i < n; i++) for (int j = i+1; j < n; j++) if (pt[ord[j]] < pt[ord[i]]) { int t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
		/* camarg is never singular, and always a candidate: the solvers run
		 * with -X that decline a singular system fall through to the rest */
		if (explain) {
			fprintf(stderr, "automom: -P, M=%d R=%d Ntot=%d\n", f.M, f.R, f.Ntot);
			for (int s = 0; s < NMARG; s++) {
				if (isfinite(pt[s])) fprintf(stderr, "  %-9s cost %10.3g\n", MNAME[s], pt[s]);
				else fprintf(stderr, "  %-9s %s\n", MNAME[s], isfinite(f.WP[s]) ? "not applicable" : "not estimated");
			}
			fprintf(stderr, "automom: running %s\n", MNAME[ord[0]]);
		}
		if (dry) return 0;
		runspec rs[NMARG];
		for (int s = 0; s < NMARG; s++) rs[s] = spec_m(s);
		int i0 = 0;
		if (racing && !force && n >= 2 && pt[ord[1]] < 3.0 * pt[ord[0]]) {
			if (explain) fprintf(stderr, "automom: racing %s and %s\n", MNAME[ord[0]], MNAME[ord[1]]);
			int rc = race(&rs[ord[0]], &rs[ord[1]], pflag, 1, jarg, file, explain);
			if (rc == 0) return 0;
			if (rc > 0) i0 = 2;
		}
		for (int i = i0; i < n; i++) {
			int s = ord[i];
			int rc = (i < n-1) ? run_capture(&rs[s], pflag, 1, jarg, file, s != P_CAMARG && s != P_PROGCOMOM)
			                   : run(&rs[s], pflag, 1, jarg, file);
			if (rc == 0) return 0;
			if (i < n-1) fprintf(stderr, "automom: %s failed or declined (exit %d), trying %s\n", MNAME[s], rc, MNAME[ord[i+1]]);
		}
		return 1;
	}

	/* outside the MoM family */
	if (f.open) {
		fprintf(stderr, "automom: the model has open classes; no solver takes them\n");
		return 1;
	}
	if (f.ld) {
		features_ld(q, &f);
		bool qflag = false;
		for (int z = 0; z < nf; z++) if (!strcmp(flags[z], "-q")) qflag = true;
		int ord[NLD], n = 0; double pt[NLD];
		/* the --lld --mod candidates run only on --solver: measured slower
		 * than their rational --lld runs in 6 of 7 timings (a CRT per piece
		 * on numbers that stay small), while their word-operation cost
		 * predicts them 20-30x cheaper */
		for (int s = 0; s < NLD; s++) {
			pt[s] = allowed_l(&f, s, dbg) ? predict_l(&f, s, threads, qflag) : INFINITY;
			if (force) { if (!strcmp(force, LNAME[s])) ord[n++] = s; }
			else if (isfinite(pt[s]) && !l_mod(s)) ord[n++] = s;
		}
		if (force && n == 0) { fprintf(stderr, "automom: unknown solver %s for a load-dependent model\n", force); return 1; }
		if (n == 0) { fprintf(stderr, "automom: no solver takes this load-dependent model with these flags\n"); return 1; }
		for (int i = 0; i < n; i++) for (int j = i+1; j < n; j++) if (pt[ord[j]] < pt[ord[i]]) { int t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
		/* ca --ld is never singular: keep it the last resort behind the --lld
		 * solvers that decline a singular piece (gmom -X) or fail */
		if (!force) {
			int ic = -1; for (int i = 0; i < n; i++) if (ord[i] == L_CALD) ic = i;
			if (ic > 0 && ic < n-1) { int t = ord[ic]; for (int i = ic; i < n-1; i++) ord[i] = ord[i+1]; ord[n-1] = t; }
			if (ic == 0) n = 1;   /* ca --ld predicted fastest: nothing to fall back to */
		}
		if (explain) {
			fprintf(stderr, "automom: load-dependent, M=%d R=%d Ntot=%d, --lld: V=%d, %.0f fixed-rate solves\n", f.M, f.R, f.Ntot, f.V, f.pieces);
			for (int s = 0; s < NLD; s++) {
				if (isfinite(pt[s])) fprintf(stderr, "  %-14s cost %10.3g%s\n", LNAME[s], pt[s], l_mod(s) && !force ? "  (--solver only)" : "");
				else fprintf(stderr, "  %-14s %s\n", LNAME[s], isfinite(f.WL[s]) ? "not applicable (domain or flags)" : "not estimated");
			}
			fprintf(stderr, "automom: running %s\n", LNAME[ord[0]]);
		}
		if (dry) return 0;
		runspec rs[NLD];
		for (int s = 0; s < NLD; s++) rs[s] = spec_l(s);
		int i0 = 0;
		if (racing && !force && n >= 2 && pt[ord[1]] < 3.0 * pt[ord[0]]) {
			if (explain) fprintf(stderr, "automom: racing %s and %s\n", LNAME[ord[0]], LNAME[ord[1]]);
			int rc = race(&rs[ord[0]], &rs[ord[1]], flags, nf, jarg, file, explain);
			if (rc == 0) return 0;
			if (rc > 0) i0 = 2;
		}
		for (int i = i0; i < n; i++) {
			int s = ord[i];
			int rc = (i < n-1) ? run_capture(&rs[s], flags, nf, jarg, file, l_gmom(s))
			                   : run(&rs[s], flags, nf, jarg, file);
			if (rc == 0) return 0;
			if (i < n-1) fprintf(stderr, "automom: %s failed or declined (exit %d), trying %s\n", LNAME[s], rc, LNAME[ord[i+1]]);
		}
		return 1;
	}

	/* rank */
	int ord[NSOLV], n = 0; double pt[NSOLV];
	for (int s = 0; s < NSOLV; s++) {
		pt[s] = allowed(&f, s, dbg) ? predict(&f, s, threads) : INFINITY;
		if (force) { if (!strcmp(force, NAME[s])) ord[n++] = s; }
		else if (isfinite(pt[s])) ord[n++] = s;
	}
	if (force && n == 0) { fprintf(stderr, "automom: unknown solver %s\n", force); return 1; }
	for (int i = 0; i < n; i++) for (int j = i+1; j < n; j++) if (pt[ord[j]] < pt[ord[i]]) { int t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
	if (explain) {
		fprintf(stderr, "automom: M=%d R=%d Ntot=%d, gcomom family %ld sub-models\n", f.M, f.R, f.Ntot, f.famsize);
		for (int s = 0; s < NSOLV; s++) {
			if (isfinite(pt[s])) fprintf(stderr, "  %-9s cost %10.3g\n", NAME[s], pt[s]);
			else fprintf(stderr, "  %-9s %s\n", NAME[s], isfinite(f.W[s]) ? "not applicable (domain or flags)" : "not estimated");
		}
		fprintf(stderr, "automom: running %s\n", NAME[ord[0]]);
	}
	if (dry) return 0;
	runspec rs[NSOLV];
	for (int s = 0; s < NSOLV; s++) rs[s] = spec_g(s);
	int i0 = 0;
	if (racing && !force && n >= 2 && pt[ord[1]] < 3.0 * pt[ord[0]]) {
		if (explain) fprintf(stderr, "automom: racing %s and %s\n", NAME[ord[0]], NAME[ord[1]]);
		int rc = race(&rs[ord[0]], &rs[ord[1]], flags, nf, jarg, file, explain);
		if (rc == 0) return 0;
		if (rc > 0) { i0 = 2; if (i0 < n) fprintf(stderr, "automom: %s and %s failed or declined, trying %s\n", NAME[ord[0]], NAME[ord[1]], NAME[ord[2]]); }
	}
	for (int i = i0; i < n; i++) {
		int s = ord[i];
		int rc = (i < n-1) ? run_capture(&rs[s], flags, nf, jarg, file, s == S_GMOM || s == S_GMOMB || s == S_BINMOM)
		                   : run(&rs[s], flags, nf, jarg, file);
		if (rc == 0) return 0;
		if (i < n-1) fprintf(stderr, "automom: %s failed or declined (exit %d), trying %s\n", NAME[s], rc, NAME[ord[i+1]]);
	}
	return 1;
}
