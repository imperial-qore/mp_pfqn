#ifndef MODDRV_H
#define MODDRV_H
/* The driver side of the multi-modular solvers (modimg/README.md): runs a
 * solver's Z/p image (modimg.h) for as many word-size primes as the
 * a-priori bounds of util/gbound.h require, combines the residues by CRT
 * and reconstructs every exported quantity as an exact rational.
 *
 * md_solve() has the util/singular.h callback contract (0 solved, 1
 * singular, 2 error), so the drivers hand it to sg_solve_tiered() and
 * sgm_solve_tiered() unchanged: the fallback tiers re-solve derived and
 * perturbed models through the same CRT loop.
 *
 * Parallelism is by processes: with -j n the primes of a batch are split
 * over n forked workers writing into shared memory.  The images are the
 * rational solvers compiled against zq_shim.h, with their globals and
 * caches, so they are run sequentially within a process, never threaded. */
#include <gmp.h>
#include "util.h"
#include "zpla.h"
#include "modimg.h"

typedef int (*md_image_fn)(qnmodel* q, zp_t p, zp_t* res, const mi_opts* o);

typedef struct {
	md_image_fn image;
	mi_opts     o;
	const char* name;       /* for messages, e.g. "gcomom" */
	int  marg;              /* 0: util/singular.h layout, 1: util/singular_marg.h layout */
	int  nthreads;          /* -j: worker processes */
	int  primebits;         /* --primebits (default 61) */
	int  nwitness;          /* -W: extra primes that must agree with the result */
	int  adaptive;          /* --adaptive: ignore the a-priori bound */
	int  stats;             /* --stats */
	/* totals over every md_solve call (fallback tiers included) */
	long tot_primes, tot_unlucky, tot_solves;
	unsigned long last_bits;
} md_ctx;

void md_init(md_ctx* c, md_image_fn image, const char* name, int marg);
/* parse one driver option at argv[*i]; returns 1 if consumed */
int  md_parse_opt(md_ctx* c, int argc, char** argv, int* i);
void md_usage_opts(void);
int  md_solve(qnmodel* q, mpq_t* out, void* ctx);
void md_report(const md_ctx* c);

#endif
