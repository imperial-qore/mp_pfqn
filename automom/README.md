# automom - run the fastest exact MoM-family solver for a model

```bash
make -C automom                           # plain C
./bin/automom -t models/09_asymmetric.qn  # same output flags as every solver
./bin/automom --explain -q model.qn       # also show the candidates and their costs
./bin/automom --dry-run model.qn          # only show the choice
./bin/automom -P model.qn                 # marginal queue-length distributions
```

## Options

| flag | meaning |
|---|---|
| `-l -e -g -t -q` | output, passed to the chosen solver (all candidates accept them) |
| `-d` | passed through; the exact-rational format is the chosen solver's own |
| `-P`, `--prob` | marginal queue-length distributions instead: the fastest marginal solver, see below (not combinable with the flags above) |
| `-j n` | threads, given to the solvers that take `-j` (the costs of mommod/comommod, gcomom/gmomb and, under `-P`, progcomom/progmomb are divided by `n`, an ideal speedup) |
| `--explain` | candidates, predicted costs (word operations) and choice on stderr |
| `--dry-run` | the same, without running anything |
| `--solver NAME` | force one candidate (with `-P`, one of the marginal solvers) |
| `--race` | when the second-best cost is within 3x of the best, run both at once and keep the first to succeed (the other is killed; both with stderr discarded) |
| `--features` | the cost features of the model: W per solver and the bit size of G (with `-P`, the marginal solvers') |

## How it chooses

Candidates: `ca`, `mom`, `comom`, `gcomom`, `gmom`, `gmomb`, `mom_bin`,
`comom_bin`, `mom_mod`, `comom_mod` (`mom --bin`, `comom --bin`, `mom --mod`, `comom --mod`). `gmomb` is `gmom --bmax R-1`: R-1
removals bring every sub-model with at least R-1 queues to basis level 1
(PEVA'11), and on M=8..12, R=3..5 it was 2x to 250x faster than both
`--bmax 1` and `--bmax M`. For each one the work W is computed in closed form
from the solver's own basis sizes, which are exact (checked against
`binmom -v`/`bincomom -v`):

| solver | W |
|---|---|
| ca | prod_r (N_r+1) R sum_k mi_k |
| mom, mommod | sum_r d_m(r)^2 M + N_r d_m(r) (M+1), d_m(r) = r [C(M+r-1,r) + C(M+r-2,r-1)] |
| comom, comommod | sum_r d_c(r)^3 + N_r d_c(r)^2, d_c(r) = (M+1) C(M+r-1,r-1) |
| binmom, bincomom | as mom/comom, with d^3 log N_r for a class long enough to be split |
| gcomom | sum_r U_r (N_r + R^2) R, U_r from its sub-model family (built in full) |
| gmom, gmomb | sum over its model tree (built as gmom builds it) and r >= 2 of colA^3 + N_r colA^2, colA = r C(d+l-1,l), l = max(1, r-min(d,B)), B = 1 or R-1 |

The modular solvers multiply W by their prime count, which is now known
exactly in advance: the modulus of `util/gbound.h` over 60 bits per prime.
The predicted cost is theoretical only, with no fitted or
machine-dependent constants:

```
cost = W x c_op       c_op = n log2(n+1)^2,  n = b/64 + 1 limbs   (exact rationals)
                      c_op = 1                                    (mommod, comommod)
```

Here b is the bit size of G from the same bounds: log2 of the saddle-point
bound on G, plus the denominator bound `prod N_r!` over the classes with
think time. An exact rational operation costs a quasi-linear
multiplication plus the gcd that canonicalizes every result. The modular
solvers work in machine words, and their W already counts every prime.
With `-j n` the parallel solvers' costs are divided by `n`. The costs are
in word operations: they rank the candidates, they are not seconds.

Until 2026-12 the cost was `exp(c0) W^c1 b^c2`, with (c0, c1, c2) per
solver fitted to timings on picard09 (`calibrate.py`, `calib.h`,
`calib_frac.h`). Those constants were machine and load dependent and are
gone.

Domain filters: `gmom` only for R >= 2 (`gmomb` from R = 3,
where it differs from `gmom`), and always run with `-X` so that it fails
rather than returning an approximate perturbation;
`binmom` not with mixed zero/non-zero think times; `mom --mod` not with `-d`.
A model with a fractional multiplicity (`3/2 L1 ... LR`) goes only to the
solvers that accept one: `mom`, `comom`, `gcomom`, `gmom`/`gmomb`.  The
gcomom family and the gmom tree are counted on copy vectors with a
never-removed base `frac(mi)`, the same rule as those solvers, so `gmom` is
also a candidate for integer `mi > 1` (it used to be excluded; no routing of
the test models changed).
The candidates are run in order of predicted cost until one succeeds; a
refusal (binmom or gmom on a singular system) moves on to the next, and the
output of a failed attempt is discarded.

Models with open classes are refused: no solver takes them since the MVA solvers were removed.

## Load-dependent models

A closed model with a MU section is ranked among `ca --ld` and the `--lld` modes of the fixed-rate
solvers (`util/lld.h`: limited load-dependent stations as a sum of fixed-rate models, Casale,
Harrison, Ong, Perf. Eval. 2021, Thm. 3). Candidates:

| solver | W |
|---|---|
| ca --ld | R prod_r (N_r+1) for the delay and each single-server station, plus prod_r (N_r+1)(N_r+2)/2 per load-dependent or replicated station (a sum over the sub-lattice of every point); times M+1 under `-q` (one table per station left out) |
| mom_lld, comom_lld, gcomom_lld, gmom_lld, gmomb_lld | P x the solver's W above on the fixed-rate model of the pieces (demands `L_kr / mu_k(s_k)`, scaled to integers), P the number of vectors `0 <= d <= N` with `|d| <= V = min(Nt, sum_k mi_k (s_k - 1))`, `s_k` the rate limit of station k |

W on the pieces is taken at the full population N, an upper bound. The rational operation cost is
the one above, with b the bit size of G of the fixed-rate model. `gmom_lld` and `gmomb_lld` run with
`-X`: a piece singular for gmom's basis would otherwise go to exact interpolation over Q. `ca --ld` is
never singular and always runs last when an `--lld` candidate ranks above it; when it ranks first it
runs alone. `-d` excludes it (it has no `-d`). The measured ordering agrees: `ca --ld` on small models
and where the limits cover the population (`V = Nt`, every population solved), `gcomom_lld` on
`models/30_lld_multiserver.qn`, `32_lld_replicas.qn` (1.85 s against 0.21 s) and on 32 raised to 25
jobs per class (127 s against 0.35 s). `--features` prints V, P and the W of each candidate.

The `--lld --mod` variants (`mom_lld_mod`, `comom_lld_mod`, `gcomom_lld_mod`, `gmom_lld_mod`,
`gmomb_lld_mod`; W = P x the modular word operations over all primes, as `mom_mod`) are listed by
`--explain` but run only on `--solver`. Their predicted cost is 20-30x below the rational `--lld`
runs, yet they measured slower in 6 of 7 timings (gcomom on 32: 0.20 s rational, 0.81 s modular; on
240 and 600 jobs: mom 0.84 s against 2.9 s, 0.40 s against 2.3 s): each piece pays its own prime
search, modulus bound and CRT on numbers that stay small. Their use is gmom on degenerate models,
where the singular fallback interpolates per prime (two set2 models: over 25 min rational, 97 s and
58 s with `--mod`).

## Marginal distributions (`-P`)

`-P` ranks the exact marginal solvers instead and passes `-P` on, so the
output is one row of `Nt+1` probabilities per station, at one copy, as in
every one of them. Candidates:

| solver | W |
|---|---|
| camarg | M (sum_k mi_k + 1) R prod_r (N_r+1): one lattice convolution per station |
| promom | M sum_r [d_m(r)^3 + N_r (d_m(r)^3 + (Nt+1) d_m(r)^2)]: a dense LU per step, Nt+1 solves |
| progmom, progmomb | M x gmom's tree work with N_r colA^2 times Nt+1 (Bmax 1 and R-1) |
| progcomom | M sum_r U_r (N_r (Nt+1) + R^2) R |

That is, each solver's G recursion run once per reference station, with
`Nt+1` lifted values per step (`util/marglift.h`). The rational operation
cost is the one above, with b the bit size of G.

`promom`, `progmom` and `progmomb` run with `-X`, because their exact
fallback on a singular system is interpolation over `Nt+1` full solves.
They decline instead and the next candidate takes over. `camarg` is never
singular and always a candidate, so it is the final safety net.
`progcomom` keeps its fallback: `-X` would also switch off its convolution
sub-models, its direct route on singular sub-models. `procomom` is not a
candidate, since it is slower than `promom` everywhere it was timed.

`-P` needs a closed, load-independent model with integer multiplicities.
Open, mixed, load-dependent and fractional models are refused with a
message, because no marginal solver covers them.

## Limits

The costs assume a non-singular model: a singular one adds the cost
of the chosen solver's exact fallback, which the model does not price. The constant factors of each solver
(sparsity, per-step overheads, process start-up) are not modelled either, so on
small models, where every candidate finishes in milliseconds, the pick is not
necessarily the fastest.
