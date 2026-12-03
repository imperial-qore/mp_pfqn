/* The mpq operations with no meaning in a Z/p image (zq_shim.h).  They
 * are reached only by output code, which the images never run. */
#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>
#include "zpla.h"

typedef struct { zp_t v; } zq_struct;

static void zq_die(const char* what)
{
	fprintf(stderr, "zq_shim: %s used inside a modular image (internal error)\n", what);
	abort();
}
mpz_ptr zq_numref_unsupported(const zq_struct* a) { (void)a; zq_die("mpq_numref"); return NULL; }
mpz_ptr zq_denref_unsupported(const zq_struct* a) { (void)a; zq_die("mpq_denref"); return NULL; }
void    zq_getnd_unsupported(mpz_ptr z, const zq_struct* a) { (void)z; (void)a; zq_die("mpq_get_num/den"); }
void    zq_mpf_set_q_unsupported(mpf_ptr f, const zq_struct* a) { (void)f; (void)a; zq_die("mpf_set_q"); }
