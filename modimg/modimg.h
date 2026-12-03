#ifndef MODIMG_H
#define MODIMG_H
/* The image side of the multi-modular solvers (modimg/README.md).
 *
 * A solver compiled with -DMODIMAGE and -include zq_shim.h appends one
 * entry point, <solver>_image(), which runs its own solve callback (the
 * one util/singular.h or util/singular_marg.h calls) modulo p and returns
 * the residues of the exported quantities:
 *   0  solved, res[] holds the residues (normal form, not Montgomery);
 *   1  the solver found its system singular;
 *   2  hard error (already reported);
 *   3  unlucky prime: a division by a residue 0 the rational solve would
 *      not have made.
 * The driver side (moddrv.h) never sees the shim. */
#include "zpla.h"

typedef struct {
	int bmax;        /* gmom, progmom: --bmax */
} mi_opts;

#ifdef ZQ_SHIM_ACTIVE
#include "singular.h"
static inline int mi_run(sg_solve_fn solve, void* ctx, qnmodel* q, zp_t p, zp_t* res, int nres)
{
	int i, rc;
	zp_setmod(p);
	mpq_t* out = sg_mpq_arr(nres);
	rc = solve(q, out, ctx);
	if (rc == 0 && ZP_SINGULAR) rc = 3;
	if (rc == 0) for (i = 0; i < nres; i++) res[i] = zp_from_mont(out[i]->v);
	sg_mpq_arr_free(out, nres);
	return rc;
}
#endif

#endif
