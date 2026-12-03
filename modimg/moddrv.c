/* Prime loop, CRT and rational reconstruction for the solvers built on a
 * Z/p image (moddrv.h, modimg/README.md). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/types.h>
#include <sys/wait.h>
#include "moddrv.h"
#include "gbound.h"
#include "singular.h"
#include "singular_marg.h"

void md_init(md_ctx* c, md_image_fn image, const char* name, int marg)
{
	memset(c, 0, sizeof *c);
	c->image = image; c->name = name; c->marg = marg;
	c->nthreads = 1; c->primebits = 61; c->o.bmax = 1;
}

int md_parse_opt(md_ctx* c, int argc, char** argv, int* i)
{
	const char* a = argv[*i];
	if (!strcmp(a, "-j") && *i+1 < argc) { c->nthreads = atoi(argv[++*i]); if (c->nthreads < 1) c->nthreads = 1; return 1; }
	if (!strcmp(a, "--primebits") && *i+1 < argc) { c->primebits = atoi(argv[++*i]); return 1; }
	if (!strcmp(a, "-W") && *i+1 < argc) { c->nwitness = atoi(argv[++*i]); if (c->nwitness < 0) c->nwitness = 0; return 1; }
	if (!strcmp(a, "--adaptive")) { c->adaptive = 1; return 1; }
	if (!strcmp(a, "--stats")) { c->stats = 1; return 1; }
	if (!strcmp(a, "--bmax") && *i+1 < argc) { c->o.bmax = atoi(argv[++*i]); if (c->o.bmax < 1) c->o.bmax = 1; return 1; }
	return 0;
}

void md_usage_opts(void)
{
	printf("  -j n         worker processes, primes split among them (default 1)\n");
	printf("  --primebits b  prime size in bits, 20..62 (default 61)\n");
	printf("  -W n         witness primes: n further primes must reproduce the result (default 0)\n");
	printf("  --adaptive   stop when the reconstruction is stable instead of at the a-priori bound\n");
	printf("  --stats      primes, unlucky primes and modulus size on stderr\n");
}

void md_report(const md_ctx* c)
{
	fprintf(stderr, "%s: %ld modular solve(s), %ld primes, %ld unlucky, last modulus %lu bits\n",
	        c->name, c->tot_solves, c->tot_primes, c->tot_unlucky, c->last_bits);
}

/* descending primes below cand, above floorval (mommod/engine.c) */
static int next_prime_below(mpz_t cand, unsigned long floorval, zp_t* out)
{
	for (;;) {
		mpz_sub_ui(cand, cand, 1);
		if (mpz_cmp_ui(cand, floorval) <= 0) return 0;
		if (mpz_probab_prime_p(cand, 25) != 0) { *out = (zp_t) mpz_get_ui(cand); return 1; }
	}
}

/* Denominator bound for an exported constant at population n.  Integer
 * multiplicities: prod_{r: Z_r != 0} n_r! (util/gbound.h).  Rational
 * multiplicities e = a/d: a station factor (e)_m / prod_r n_r! has
 * denominator dividing d^m prod_r n_r!, and the product over stations and
 * the delay divides mden^{|n|} prod_r n_r! (prod_k n_kr! divides n_r!). */
static void md_den(mpz_t D, const qnmodel* q, const int* n)
{
	long md = qn_mden(q);
	int r, tot = 0;
	if (md <= 1) { gb_den(D, q, n); return; }
	mpz_t f; mpz_init(f);
	mpz_set_ui(D, 1);
	for (r = 0; r < q->R; r++) { if (n[r] <= 0) continue; tot += n[r]; mpz_fac_ui(f, (unsigned long) n[r]); mpz_mul(D, D, f); }
	mpz_ui_pow_ui(f, (unsigned long) md, (unsigned long) tot); mpz_mul(D, D, f);
	mpz_clear(f);
}

/* Bits of modulus that make every bounded reconstruction exact, -1 if a
 * bound is not finite.  util/singular.h layout: G(N), G(N-1_r) and
 * G^{+k}(N-1_r), each bounded on its own (as gb_modbits).  Marginal
 * layout: q_k(N, n) = n! [w^n] G_{W'}(N) with Z -> Z + w L_k, so
 * 0 <= q_k(N, n) and sum_n q_k(N, n) = G(N) (the copy of k holds some
 * number of jobs); every G_{W'}(N - j) has a denominator dividing that of
 * G(N), and the multinomial weights are integers. */
static long md_bounds(const qnmodel* q, int marg, int nres, mpz_t* DB)
{
	int M = q->M, R = q->R, r, i;
	int* n = (int*) malloc(R * sizeof(int));
	double need = 0.0;
	long ret;
	for (i = 0; i < nres; i++) mpz_init(DB[i]);
	if (marg) {
		for (r = 0; r < R; r++) n[r] = q->N[r];
		md_den(DB[0], q, n);
		for (i = 1; i < nres; i++) mpz_set(DB[i], DB[0]);
		double lg = gb_log2_G(q, n, -1);
		if (isinf(lg) && lg < 0) need = 0.0;
		else if (!isfinite(lg)) { free(n); return -1; }
		else need = 1.0 + (lg > 0 ? lg : 0.0) + 2.0 * (double) mpz_sizeinbase(DB[0], 2);
	} else {
		for (i = 0; i < nres; i++) {
			int s = -1, kx = -1;
			if (i == 0) ;
			else if (i <= R) s = i - 1;
			else { s = (i - 1 - R) % R; kx = (i - 1 - R) / R; }
			for (r = 0; r < R; r++) n[r] = q->N[r] - (r == s);
			md_den(DB[i], q, n);
			double lg = gb_log2_G(q, n, kx);
			if (isinf(lg) && lg < 0) continue;
			if (!isfinite(lg)) { free(n); return -1; }
			double b = 1.0 + (lg > 0 ? lg : 0.0) + 2.0 * (double) mpz_sizeinbase(DB[i], 2);
			if (b > need) need = b;
		}
	}
	(void) M;
	free(n);
	ret = (long) ceil(need) + 2;
	return ret;
}

/* Images of one batch of primes: in process, or split over forked workers
 * that write residues and status into a shared mapping.  A worker that
 * dies leaves status -1, reported as an error (2). */
static void run_batch(md_ctx* c, qnmodel* q, int nres, const zp_t* pl, int nb, zp_t* rbuf, int* st)
{
	int b, w;
	if (c->nthreads <= 1 || nb == 1) {
		for (b = 0; b < nb; b++) st[b] = c->image(q, pl[b], rbuf + (size_t)b*nres, &c->o);
		return;
	}
	size_t sz = (size_t)nb*nres*sizeof(zp_t) + (size_t)nb*sizeof(int);
	void* sh = mmap(NULL, sz, PROT_READ|PROT_WRITE, MAP_SHARED|MAP_ANONYMOUS, -1, 0);
	if (sh == MAP_FAILED) {
		for (b = 0; b < nb; b++) st[b] = c->image(q, pl[b], rbuf + (size_t)b*nres, &c->o);
		return;
	}
	zp_t* sr = (zp_t*) sh;
	int* ss = (int*) (sr + (size_t)nb*nres);
	for (b = 0; b < nb; b++) ss[b] = -1;
	int nw = c->nthreads < nb ? c->nthreads : nb;
	pid_t* pids = (pid_t*) malloc(nw * sizeof(pid_t));
	fflush(stdout); fflush(stderr);
	for (w = 0; w < nw; w++) {
		pid_t pid = fork();
		if (pid == 0) {
			for (b = w; b < nb; b += nw) ss[b] = c->image(q, pl[b], sr + (size_t)b*nres, &c->o);
			fflush(stderr);
			_exit(0);
		}
		pids[w] = pid;
		if (pid < 0)   /* no process: this worker's share runs here */
			for (b = w; b < nb; b += nw) ss[b] = c->image(q, pl[b], sr + (size_t)b*nres, &c->o);
	}
	for (w = 0; w < nw; w++) if (pids[w] > 0) { int status; waitpid(pids[w], &status, 0); }
	for (b = 0; b < nb; b++) {
		st[b] = ss[b];
		if (st[b] == 0) memcpy(rbuf + (size_t)b*nres, sr + (size_t)b*nres, nres*sizeof(zp_t));
		if (st[b] < 0) { fprintf(stderr, "%s: a worker process died (prime %llu)\n", c->name, (unsigned long long) pl[b]); st[b] = 2; }
	}
	free(pids);
	munmap(sh, sz);
}

/* num/den agrees with residue r mod p */
static int agrees(const mpz_t num, const mpz_t den, zp_t r, zp_t p)
{
	unsigned long n = mpz_fdiv_ui(num, p), d = mpz_fdiv_ui(den, p);
	return (zp_t)(((__uint128_t) r * d) % p) == (zp_t) n;
}

int md_solve(qnmodel* q, mpq_t* out, void* vctx)
{
	md_ctx* c = (md_ctx*) vctx;
	int R = q->R, i, r, rc = 0, done = 0;
	sg_qn_fix_nt(q);
	int nres = c->marg ? SGM_NRES(q) : SG_NRES(q);
	c->tot_solves++;

	unsigned long floorv = 3;
	for (r = 0; r < R; r++) if ((unsigned long) q->N[r] + 1 > floorv) floorv = (unsigned long) q->N[r] + 1;
	if ((unsigned long) q->Nt + 1 > floorv) floorv = (unsigned long) q->Nt + 1;
	if ((unsigned long) qn_mden(q) + 1 > floorv) floorv = (unsigned long) qn_mden(q) + 1;

	mpz_t* DB = (mpz_t*) malloc(nres * sizeof(mpz_t));
	long tbits = md_bounds(q, c->marg, nres, DB);
	if (c->adaptive) tbits = -1;

	mpz_t M, cand, pz;
	mpz_init(M); mpz_init(cand); mpz_init(pz);
	mpz_ui_pow_ui(cand, 2, (unsigned long) c->primebits);
	if (mpz_cmp_ui(cand, floorv) <= 0) {
		fprintf(stderr, "%s: --primebits %d gives no prime above %lu\n", c->name, c->primebits, floorv);
		rc = 2;
	}
	mpz_t *acc = (mpz_t*) malloc(nres * sizeof(mpz_t));
	mpz_t *num = (mpz_t*) malloc(nres * sizeof(mpz_t)), *den = (mpz_t*) malloc(nres * sizeof(mpz_t));
	mpz_t *pnum = (mpz_t*) malloc(nres * sizeof(mpz_t)), *pden = (mpz_t*) malloc(nres * sizeof(mpz_t));
	for (i = 0; i < nres; i++) { mpz_init(acc[i]); mpz_init(num[i]); mpz_init(den[i]); mpz_init(pnum[i]); mpz_init(pden[i]); }
	int haveprev = 0;

	long nprimes = 0, unlucky = 0, nsing = 0, consec = 0;
	int cap = 0; zp_t* pl = NULL; zp_t* rbuf = NULL; int* st = NULL;

	while (rc == 0 && !done) {
		/* batch size: one probe prime first (singular models stop after
		 * two; the probe also warms caches the workers inherit), then all
		 * the primes the bound still needs, or geometric growth */
		int nb;
		long have = nprimes ? (long) mpz_sizeinbase(M, 2) : 0;
		if (nprimes == 0) nb = 1;
		else if (tbits >= 0) {
			long rem = (tbits - have) / (c->primebits - 1) + 1;
			nb = rem < 1 ? 1 : (rem > 4096 ? 4096 : (int) rem);
		} else {
			nb = (int)(nprimes / 4) + 1;
			if (nb < c->nthreads) nb = c->nthreads;
			if (nb > 4096) nb = 4096;
		}
		if (nb > cap) {
			cap = nb;
			pl = (zp_t*) realloc(pl, cap * sizeof(zp_t));
			rbuf = (zp_t*) realloc(rbuf, (size_t)cap * nres * sizeof(zp_t));
			st = (int*) realloc(st, cap * sizeof(int));
		}
		for (i = 0; i < nb; i++)
			if (!next_prime_below(cand, floorv, &pl[i])) {
				fprintf(stderr, "%s: exhausted the primes of %d bits; raise --primebits\n", c->name, c->primebits);
				rc = 2; break;
			}
		if (rc) break;
		run_batch(c, q, nres, pl, nb, rbuf, st);
		for (i = 0; i < nb && rc == 0; i++) {
			if (st[i] == 0) {
				int j;
				consec = 0;
				for (j = 0; j < nres; j++) zp_crt_step(acc[j], M, rbuf[(size_t)i*nres + j], pl[i]);
				mpz_set_ui(pz, (unsigned long) pl[i]);
				if (mpz_sgn(M) == 0) mpz_set(M, pz); else mpz_mul(M, M, pz);
				nprimes++;
			} else if (st[i] == 1) {
				nsing++; consec++;
				/* singular at two primes and solved at none: the system is
				 * singular over Q (a prime making a nonsingular system
				 * singular is as rare as any unlucky prime) */
				if (nprimes == 0 && nsing >= 2) rc = 1;
			} else if (st[i] == 3) {
				unlucky++; consec++;
			} else rc = 2;
			if (rc == 0 && consec > 40) {
				fprintf(stderr, "%s: the image failed modulo 40 primes in a row\n", c->name);
				rc = 2;
			}
		}
		if (rc || nprimes == 0) {
			/* a singular probe is confirmed by a second prime */
			continue;
		}
		if (tbits >= 0) {
			if ((long) mpz_sizeinbase(M, 2) <= tbits) continue;
			int ok = 1;
			for (i = 0; i < nres && ok; i++) if (!zp_ratrecon_bounded(num[i], den[i], acc[i], M, DB[i])) ok = 0;
			if (ok) done = 1;
			else {
				fprintf(stderr, "%s: the a-priori bound of %ld bits did not reconstruct; continuing adaptively\n", c->name, tbits);
				tbits = -1;
			}
		} else {
			int ok = 1, same = haveprev;
			for (i = 0; i < nres && ok; i++) {
				if (!zp_ratrecon(num[i], den[i], acc[i], M)) { ok = 0; break; }
				if (same && (mpz_cmp(num[i], pnum[i]) || mpz_cmp(den[i], pden[i]))) same = 0;
			}
			if (ok && same) done = 1;
			else if (ok) { for (i = 0; i < nres; i++) { mpz_set(pnum[i], num[i]); mpz_set(pden[i], den[i]); } haveprev = 1; }
			else haveprev = 0;
		}
		/* witness primes: further images must reproduce every value */
		if (done && c->nwitness > 0) {
			int nw = c->nwitness, j, bad = 0;
			if (nw > cap) {
				cap = nw;
				pl = (zp_t*) realloc(pl, cap * sizeof(zp_t));
				rbuf = (zp_t*) realloc(rbuf, (size_t)cap * nres * sizeof(zp_t));
				st = (int*) realloc(st, cap * sizeof(int));
			}
			for (i = 0; i < nw; i++)
				if (!next_prime_below(cand, floorv, &pl[i])) { rc = 2; break; }
			if (rc) break;
			run_batch(c, q, nres, pl, nw, rbuf, st);
			for (i = 0; i < nw; i++) {
				if (st[i] != 0) { unlucky++; continue; }
				for (j = 0; j < nres && !bad; j++)
					if (!agrees(num[j], den[j], rbuf[(size_t)i*nres + j], pl[i])) bad = 1;
				for (j = 0; j < nres; j++) zp_crt_step(acc[j], M, rbuf[(size_t)i*nres + j], pl[i]);
				mpz_set_ui(pz, (unsigned long) pl[i]); mpz_mul(M, M, pz);
				nprimes++;
			}
			if (bad) {
				fprintf(stderr, "%s: a witness prime disagreed; continuing adaptively\n", c->name);
				done = 0; tbits = -1; haveprev = 0;
			}
		}
	}

	if (rc == 0)
		for (i = 0; i < nres; i++) {
			mpz_set(mpq_numref(out[i]), num[i]);
			mpz_set(mpq_denref(out[i]), den[i]);
			mpq_canonicalize(out[i]);
		}
	c->tot_primes += nprimes; c->tot_unlucky += unlucky;
	c->last_bits = nprimes ? mpz_sizeinbase(M, 2) : 0;
	if (c->stats)
		fprintf(stderr, "%s: %s, %ld primes, %ld unlucky, modulus %lu bits, bound %ld bits\n",
		        c->name, rc == 0 ? "solved" : rc == 1 ? "singular" : "error",
		        nprimes, unlucky, c->last_bits, c->adaptive ? -1L : tbits);

	for (i = 0; i < nres; i++) { mpz_clear(acc[i]); mpz_clear(num[i]); mpz_clear(den[i]); mpz_clear(pnum[i]); mpz_clear(pden[i]); mpz_clear(DB[i]); }
	free(acc); free(num); free(den); free(pnum); free(pden); free(DB);
	free(pl); free(rbuf); free(st);
	mpz_clear(M); mpz_clear(cand); mpz_clear(pz);
	return rc;
}
