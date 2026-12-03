#ifndef MMENGINE_H
#define MMENGINE_H

/* API of the multi-modular MoM engine (mommod/engine.c). */

#include <stddef.h>
#include <gmp.h>
#include "util.h"

/* Prime count per batch (OpenMP threads), prime size in bits, witness
 * primes and denominator bound for bounded reconstruction (-B). */
void mommod_config(int nthreads, int primebits, int nwitness, int use_bounded, int denbits);
/* 1 (default): size the modulus from util/gbound.h; 0: adaptive schedule only */
void mommod_apriori(int on);
/* Primes used, unlucky primes discarded, and modulus bits of the last run. */
void mommod_stats(long* primes, long* unlucky, unsigned long* modbits);
/* Exact exported constants of q (layout of util/singular.h) through every
 * tier: 0 solved, 1 every tier failed, 2 hard error already reported. */
int mommod_solve_tiered(qnmodel* q, mpq_t* out, char* tier, size_t tsz);
/* The direct solve alone (no tiers): 0 solved, 1 singular, 2 error; the
 * util/singular.h callback contract (ctx is ignored).  Used by --lld --mod. */
int mommod_solve_direct(qnmodel* q, mpq_t* out, void* ctx);
/* Tier 4 alone: interpolation of the exact limit of a perturbation, per
 * prime.  Same contract; usable as sg_ops.interp (ctx is ignored). */
int mommod_interp(qnmodel* q, mpq_t* out, void* ctx);

#endif
