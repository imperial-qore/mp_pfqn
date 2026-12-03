#ifndef ZQ_SHIM_H
#define ZQ_SHIM_H
/* zq_shim.h - compile an exact rational solver as its image in Z/p.
 *
 * Force-included (gcc -include) ahead of every source of a solver, this
 * header replaces GMP's mpq_t by a single machine word, a residue mod the
 * current prime held in Montgomery form (zpla/), and every mpq_* call by
 * the same operation in Z/p.  The solver's code is compiled unchanged:
 * its recursion, factorizations and sub-model tree become the image of
 * the rational computation under reduction mod p, which is what the
 * multi-modular drivers (modimg/moddrv.h) reconstruct by CRT.
 *
 * The map is a ring homomorphism wherever the rational code divides only
 * by values that are nonzero mod p.  A division by a residue 0 sets
 * ZP_SINGULAR and the prime is discarded ("unlucky"); the rational code
 * would never divide by an exact zero.  Value tests keep their meaning
 * for zero (mpq_sgn != 0, mpq_equal, mpq_cmp == 0), lose it for order
 * (mpq_cmp < 0 compares residues: used only by pivot searches, where any
 * nonzero pivot gives the same unique solution), and mpq_get_d returns a
 * residue (used only by progress output).  Code that manipulates the
 * numerator or denominator of an mpq through mpq_numref/mpq_denref must
 * go through q_set_zz/q_div_si (util/qz.h) instead; the raw macros
 * resolve to functions that abort, so a missed site fails loudly.
 *
 * mpz_t stays GMP's: model data (demands, think times) and the integer
 * convolutions of gcomom/progcomom run exactly and are reduced on entry.
 */
#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>
#include "zpla.h"

typedef struct { zp_t v; } zq_struct;
typedef zq_struct zq_t[1];
typedef zq_struct* zq_ptr;
typedef const zq_struct* zq_srcptr;

#define ZQ_INL static inline __attribute__((always_inline, unused))

/* Montgomery product, as zpla.c's redc (inlined: the inner loops of the
 * solvers are nothing but products and sums) */
ZQ_INL zp_t zq_redc(__uint128_t T)
{
	zp_t m = (zp_t)((zp_t)T * ZP_PINV);
	zp_t t = (zp_t)((T + (__uint128_t)m * (__uint128_t)ZP_P) >> 64);
	return (t >= ZP_P) ? t - ZP_P : t;
}
ZQ_INL zp_t zq_mulw(zp_t a, zp_t b) { return zq_redc((__uint128_t)a * (__uint128_t)b); }
ZQ_INL zp_t zq_addw(zp_t a, zp_t b) { zp_t s = a + b; return (s >= ZP_P) ? s - ZP_P : s; }
ZQ_INL zp_t zq_subw(zp_t a, zp_t b) { return (a >= b) ? a - b : a + ZP_P - b; }

ZQ_INL void zq_init(zq_ptr x) { x->v = 0; }
ZQ_INL void zq_clear(zq_ptr x) { (void)x; }
ZQ_INL void zq_set(zq_ptr r, zq_srcptr a) { r->v = a->v; }
ZQ_INL void zq_swap(zq_ptr a, zq_ptr b) { zp_t t = a->v; a->v = b->v; b->v = t; }
ZQ_INL void zq_add(zq_ptr r, zq_srcptr a, zq_srcptr b) { r->v = zq_addw(a->v, b->v); }
ZQ_INL void zq_sub(zq_ptr r, zq_srcptr a, zq_srcptr b) { r->v = zq_subw(a->v, b->v); }
ZQ_INL void zq_mul(zq_ptr r, zq_srcptr a, zq_srcptr b) { r->v = zq_mulw(a->v, b->v); }
ZQ_INL void zq_neg(zq_ptr r, zq_srcptr a) { r->v = a->v ? ZP_P - a->v : 0; }
ZQ_INL void zq_abs(zq_ptr r, zq_srcptr a) { r->v = a->v; }
ZQ_INL void zq_inv(zq_ptr r, zq_srcptr a) { r->v = zp_invv(a->v); }
ZQ_INL void zq_div(zq_ptr r, zq_srcptr a, zq_srcptr b) { r->v = zq_mulw(a->v, zp_invv(b->v)); }
ZQ_INL void zq_canonicalize(zq_ptr x) { (void)x; }
ZQ_INL int  zq_sgn(zq_srcptr a) { return a->v != 0; }
ZQ_INL int  zq_equal(zq_srcptr a, zq_srcptr b) { return a->v == b->v; }
ZQ_INL int  zq_cmp(zq_srcptr a, zq_srcptr b)
{
	zp_t x = zp_from_mont(a->v), y = zp_from_mont(b->v);
	return (x > y) - (x < y);
}
ZQ_INL void zq_set_si(zq_ptr r, long n, unsigned long d)
{
	r->v = zp_from_si(n);
	if (d != 1) {
		zp_t dd = zp_to_mont((zp_t)(d % ZP_P));
		r->v = zq_mulw(r->v, zp_invv(dd));
	}
}
ZQ_INL void zq_set_ui(zq_ptr r, unsigned long n, unsigned long d)
{
	r->v = zp_to_mont((zp_t)(n % ZP_P));
	if (d != 1) {
		zp_t dd = zp_to_mont((zp_t)(d % ZP_P));
		r->v = zq_mulw(r->v, zp_invv(dd));
	}
}
ZQ_INL void zq_set_z(zq_ptr r, mpz_srcptr z) { r->v = zp_to_mont((zp_t) mpz_fdiv_ui(z, (unsigned long) ZP_P)); }
/* mpq_set_num then mpq_set_den: the pair sets num/den */
ZQ_INL void zq_set_num(zq_ptr r, mpz_srcptr z) { zq_set_z(r, z); }
ZQ_INL void zq_set_den(zq_ptr r, mpz_srcptr z)
{
	zp_t d = zp_to_mont((zp_t) mpz_fdiv_ui(z, (unsigned long) ZP_P));
	r->v = zq_mulw(r->v, zp_invv(d));
}
ZQ_INL void zq_set_d(zq_ptr r, double d)
{
	long n = (long) d;
	if ((double) n != d) { fprintf(stderr, "zq_shim: mpq_set_d(%g) is not an integer\n", d); abort(); }
	r->v = zp_from_si(n);
}
ZQ_INL double zq_get_d(zq_srcptr a) { return (double) zp_from_mont(a->v); }

/* not meaningful in an image: defined in zq_shim.c, abort if reached */
mpz_ptr zq_numref_unsupported(zq_srcptr a);
mpz_ptr zq_denref_unsupported(zq_srcptr a);
void    zq_getnd_unsupported(mpz_ptr z, zq_srcptr a);
void    zq_mpf_set_q_unsupported(mpf_ptr f, zq_srcptr a);

/* ---- the renaming ---- */
#undef mpq_t
#undef mpq_ptr
#undef mpq_srcptr
#define mpq_t       zq_t
#define mpq_ptr     zq_ptr
#define mpq_srcptr  zq_srcptr
#undef mpq_init
#undef mpq_clear
#undef mpq_set
#undef mpq_swap
#undef mpq_add
#undef mpq_sub
#undef mpq_mul
#undef mpq_div
#undef mpq_neg
#undef mpq_abs
#undef mpq_inv
#undef mpq_canonicalize
#undef mpq_sgn
#undef mpq_equal
#undef mpq_cmp
#undef mpq_set_si
#undef mpq_set_ui
#undef mpq_set_z
#undef mpq_set_num
#undef mpq_set_den
#undef mpq_set_d
#undef mpq_get_d
#undef mpq_numref
#undef mpq_denref
#undef mpq_get_num
#undef mpq_get_den
#undef mpf_set_q
#define mpq_init         zq_init
#define mpq_clear        zq_clear
#define mpq_set          zq_set
#define mpq_swap         zq_swap
#define mpq_add          zq_add
#define mpq_sub          zq_sub
#define mpq_mul          zq_mul
#define mpq_div          zq_div
#define mpq_neg          zq_neg
#define mpq_abs          zq_abs
#define mpq_inv          zq_inv
#define mpq_canonicalize zq_canonicalize
#define mpq_sgn          zq_sgn
#define mpq_equal        zq_equal
#define mpq_cmp          zq_cmp
#define mpq_set_si       zq_set_si
#define mpq_set_ui       zq_set_ui
#define mpq_set_z        zq_set_z
#define mpq_set_num      zq_set_num
#define mpq_set_den      zq_set_den
#define mpq_set_d        zq_set_d
#define mpq_get_d        zq_get_d
#define mpq_numref       zq_numref_unsupported
#define mpq_denref       zq_denref_unsupported
#define mpq_get_num      zq_getnd_unsupported
#define mpq_get_den      zq_getnd_unsupported
#define mpf_set_q        zq_mpf_set_q_unsupported
/* util.h's mpq_log compiles against the shim and aborts through
 * mpq_numref if reached; it is used only by output code */
#define ZQ_SHIM_ACTIVE 1

#endif
