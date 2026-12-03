/* The --mod mode of the marginal solvers (promom, procomom, progmom,
 * progcomom): the solver's own image (modimg.h) driven by moddrv.c,
 * output by util/marglift.h's ml_print as without --mod.  The solver's
 * main() hands over to MD_MAIN when --mod is given.  Compiled once per
 * solver with
 *   -DMD_NAME='"progcomom"' -DMD_LABEL='"ProgCoMoM (modular)"' -DMD_IMAGE=progcomom_image -DMD_MAIN=progcomom_modmain
 *   -DMD_BMAX=0|1 (accept --bmax) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdbool.h>
#include <sys/time.h>
#include <gmp.h>
#include "util.h"
#include "singular_marg.h"
#include "marglift.h"
#include "moddrv.h"

int MD_IMAGE(qnmodel* q, zp_t p, zp_t* res, const mi_opts* o);

static double wallclock(void) { struct timeval tv; gettimeofday(&tv, NULL); return tv.tv_sec + 1e-6*tv.tv_usec; }

static void usage(const char* p)
{
	printf("Usage: %s --mod [options] model.qn\n", p);
	printf("  %s --mod: the same recursion replayed modulo word-size primes, then CRT and\n", MD_NAME);
	printf("  rational reconstruction (modimg/README.md); output as without --mod.\n");
	printf("  -P, --prob   marginal distribution at one copy of each station, one row per station\n");
	printf("  -q, --qlen   mean queue length per station, total over its copies\n");
	printf("  -X, --no-perturb  fail on a singular system instead of the exact fallback\n");
	if (MD_BMAX) printf("  --bmax B     maximum branching factor, as in gmom (default 1)\n");
	md_usage_opts();
	printf("  -h           this help\n");
}

int MD_MAIN(int argc, char** argv)
{
	bool po = false, qo = false, nop = false;
	char* file = NULL;
	md_ctx C; md_init(&C, MD_IMAGE, MD_NAME, 1);
	for (int i = 1; i < argc; i++) {
		const char* a = argv[i];
		if (!strcmp(a, "-P") || !strcmp(a, "--prob")) po = true;
		else if (!strcmp(a, "-q") || !strcmp(a, "--qlen")) qo = true;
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
	qnmodel* q = readmodel(file);
	if (!q) { fprintf(stderr, "%s: cannot read %s\n", MD_NAME, file); return 1; }
	qn_require_closed(q, MD_NAME, 0);
	if (q->isLD) { fprintf(stderr, "%s: load-dependent stations are not supported\n", MD_NAME); return 1; }
	sg_qn_fix_nt(q);
	int M = q->M, W = q->Nt + 1;
	mpq_t* tab = sg_mpq_arr(M * W);
	char tier[256] = "direct";
	int rc = md_solve(q, tab, &C);
	if (rc == 2) return 1;
	if (rc == 0) sgm_normalize(q, tab);
	else {
		if (nop) { fprintf(stderr, "%s: singular system and -X given; no exact answer\n", MD_NAME); return 1; }
		sgm_ops ops = { md_solve, &C };
		rc = sgm_solve_tiered(q, tab, tier, sizeof tier, &ops, 1);
		if (rc != 0) {
			fprintf(stderr, "%s: singular system, and every exact fallback failed "
			                "(class orders, merged stations or classes, interpolation)\n", MD_NAME);
			return 1;
		}
		fprintf(stderr, "%s: singular system, solved exactly via %s\n", MD_NAME, tier);
	}
	if (C.stats) md_report(&C);
	ml_print(q, tab, po, qo, tier, MD_LABEL, wallclock() - t0);
	sg_mpq_arr_free(tab, M * W);
	return 0;
}
