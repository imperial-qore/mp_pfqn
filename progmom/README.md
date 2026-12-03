# progmom - marginal queue-length probabilities on gmom's basis

No binary of its own: this solver is `gmom --prob` (`util/prob.h`). It was
`bin/progmom`; its objects are linked into `bin/gmom` as one relocatable object.
The solver is still called `progmom` below.

`progmom` computes the exact marginal queue-length distribution
`P(n_k = n)` of every station, and the mean queue lengths that follow, by
running `gmom`'s divide-and-conquer recursion, MoM(Bmax) (see
`gmom/README.md`), with an extra index `n`. It is to `gmom` what `promom`
is to `mom`. `progcomom` is the same construction on `gcomom`'s basis.

```bash
source ./setup-env.sh
make -C gmom                               # builds bin/gmom, --prob included
./bin/gmom --prob models/09_asymmetric.qn -P      # distribution, one row per station
./bin/gmom --prob models/09_asymmetric.qn -q --bmax 2
```

| flag | meaning |
|---|---|
| `-P`, `--prob` | marginal distribution at one copy of each station, one row of `Nt+1` probabilities per station |
| `-q`, `--qlen` | mean queue length per station, total over its `mi` copies |
| (none) | both, in readable form |
| `--bmax B` | maximum branching factor, as in `gmom` (default 1) |
| `-X`, `--no-perturb` | fail on a singular system instead of the exact fallback |
| `-j n` | threads, as in `gmom` |
| `--stats` | sub-model count and timing on stderr, once per reference station |

## The lift

The construction is `progcomom`'s (`progcomom/README.md`, and the header of
`util/marglift.h`). For reference station `k`, the recursion runs on `W'`
(one copy of `k` removed) with think times `Z + w L_k`, and carries
`X_n = n! [w^n] X` for every basis vector. The full model's level-0 base
entry at `N` is then `F(N, n)`.

On `gmom`'s level system this is especially simple. `setupb` writes

```
A x = B v' + D v1 + (GCE child terms)        level l
v1  = (E v + F v1') / n_r                    level l-1, class-r PC
```

`A`, `B` and `E` hold demands only. The think times sit in `D` (the
classes `s < r`) and `F` (class `r`), linearly. The lifted system for each
`n` is therefore

```
A x_n = B v'_n + D v1_n + n D1 v1_{n-1} + (child terms)_n
v1_n  = (E v_n + F v1'_n + n F1 v1'_{n-1}) / n_r
```

with `D1 = D(Z + L_k) - D(Z)`, and `F1` likewise. `setupb` (linked from
`gmom/` unchanged) is just called a second time with think times
`Z + L_k`. `A^T A` and its factorization are `gmom`'s on `W'`, reused for
every `n`.

Other differences from `gmom`:

- **Lower replica levels are always carried.** `gmom`'s downward pass uses
  an identity that holds only when every `Z_s` is zero, and the lifted think
  times `Z_s + w L_ks` are not zero. The full model's levels `0..l-2` are
  advanced by the lifted class-`r` population constraint, and `F(N, n)` is
  read from level 0.
- **Base levels and single-queue models** come from the lifted lattice
  convolution `ml_conv` (`util/marglift.h`). These are the class-2 start
  and the single-queue models whose square system is singular.
- **Single-class models** gain an empty second class (`N = 0`, zero
  demands), since `gmom` needs `R >= 2`. Its demands enter only `B` and
  `E`, never `A`, so it cannot make the system singular.
- **Singular systems** are decided by `gmom`'s screen (`gb_singular`) on
  `W'` and sent to `util/singular_marg.h`. There is no perturbation and no
  class reordering inside the solver: tier 1 of the fallback tries the other
  class orders.

## Validation

Against `bin/ca --prob -P` (exact convolution marginals):

- **Non-singular models in `models/` (16 of them):** 01, 02, 03, 04, 09,
  13, 18-24 and the three `lcfs_*`. All match `camarg` bit for bit at the
  printed 15 digits. This holds at `--bmax 1, 2, 3, 6` (02, 03, 04, 09, 20,
  22 and `lcfs_3class` at each value) and with `-j 4`.
- **Random models (80):** the same set as for `progcomom`. All 80 are
  exact, but 45 go through the exact fallback:

  | fallback route | models |
  |---|---|
  | interpolation | 24 |
  | merged stations | 15 |
  | class order | 4 |
  | merged classes | 2 |

  `gmom`'s basis is singular on equal or proportional demand rows, as
  `gmom/README.md` records, and `progmom` inherits that. `progcomom` solves
  all 80 directly.
- **Edge cases:** the same as for `progcomom`.

## Performance

See the table in `progcomom/README.md`. `--bmax 2` is 1.6-6.5x faster than
`--bmax 1` at R = 3 and 4.3x at R = 4, in line with `gmom`. `progcomom` is faster still, and
it is the better choice on models with equal or proportional demands.

## Limits

- Closed models with integer multiplicities only. Open, mixed,
  load-dependent and fractional-multiplicity models are rejected.
- Singular models go to the exact fallback, whose interpolation tier costs
  `Nt+1` full solves. `05_sparse` takes 189 s this way and `07_mixed` 237 s
  (both exact), against 0.3 s and 0.9 s with `progcomom`. `08_multiclass`
  needs only another class order. `bin/automom -P` runs `progmom` with `-X`,
  so a singular model falls through to the next candidate instead.

## Multi-modular mode (`--mod`)

`gmom --prob --mod` runs this same solver's source modulo word-size primes (compiled
a second time against `modimg/zq_shim.h`), then combines the residues by CRT
and rational reconstruction. The output is the same as without `--mod`.
Under `--mod`, `-j n` means worker processes over primes. `gmom --prob --mod -h`
lists the options of the mode, and `modimg/README.md` describes the
construction.
