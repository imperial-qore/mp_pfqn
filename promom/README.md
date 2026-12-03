# promom - marginal queue-length probabilities on the MoM basis

No binary of its own: this solver is `mom --prob` (`util/prob.h`). It was
`bin/promom`; its objects are linked into `bin/mom` as one relocatable object.
The solver is still called `promom` below.

`promom` is the MoM-basis counterpart of `procomom`: it computes the exact
marginal queue-length distribution `P(n_k = n)` of every station, and the mean
queue lengths that follow from it, in exact rational arithmetic.

```bash
source ./setup-env.sh
make -C mom                        # builds bin/mom, --prob included
./bin/mom --prob models/02_bottleneck.qn -P    # distribution, one row per station
./bin/mom --prob models/02_bottleneck.qn -q    # mean queue lengths
```

| flag | meaning |
|---|---|
| `-P`, `--prob` | marginal distribution per station, one row of `sumN+1` probabilities per station |
| `-q`, `--qlen` | mean queue length per station (station total, comparable with `ca -q` summed over classes) |
| (none) | both, in readable form |

## The quantity

Fix a reference station, rotated to be station M. For the model augmented
with the replica vector `d` (station `j` has `mi_j + d_j` servers), at
population `P`,

```
q_d(P, n) = sum_{|k|=n} (n! / prod_r k_r!) prod_r L_{M,r}^{k_r} g_{d,-M}(P-k)
```

is the unnormalized probability that the reference COPY of station M holds
exactly `n` jobs; `g_{d,-M}` is the constant of the same model with that copy
removed. Summing over `n` gives the ordinary constant, and
`P(n_M = n) = q(N,n) / G(N)`.

## Three identities

Everything follows from the multinomial form above.

**n-recursion.** Splitting off the class of one of the `n` jobs, via the
multinomial Pascal rule `n!/prod k_r! = sum_r (n-1)!/(k_1!..(k_r-1)!..k_R!)`:

```
q_d(P, n) = sum_r L_{M,r} q_d(P - 1_r, n-1),     n >= 1
q_d(P, 0) = g_{d,-M}(P)
```

**CE.** Removing a replica of station `j` from `W - M` and applying mom's
convolution equation under the sum:

```
q_d(P, n) = q_{d-1_j}(P, n) + sum_r L_{j,r} q_d(P - 1_r, n)
```

identical to mom's, since a replica of any station leaves the count at the
reference copy alone.

**PC.** Applying mom's population constraint to `g_{d,-M}` at `P-k` and
converting back. The population there is `P - k`, not `P`, and the `k_s` term
that this produces is again resolved by the multinomial Pascal rule, which is
where the `n` factor comes from:

```
P_s q_d(P,n) - n L_{M,s} q_d(P-1_s, n-1)
    = Z_s q_d(P-1_s, n) + sum_j m'_j L_{j,s} q_{d+1_j}(P-1_s, n)
m'_j = mi_j + d_j - [j = M]
```

The `-[j = M]` matters: the station sum runs over `W - M`, which has one copy
of station M fewer. Without it the system reduces to mom's at `n = 0` and
returns `G(P)` where `q(P,0) = g_{-M}(P)` is wanted. That was the one real
error in the first implementation, and it is visible immediately on a
two-station single-class model.

Summing the PC over all classes with `Z = 0` and substituting the n-recursion
gives the conditioned form of mom's server-count identity, used by the
descent:

```
sum_j m'_j q(m+1_j, Q, n) = (|Q| - n + |m| - 1) q(m, Q, n)
```

mom's divisor `|Q| + |m|`, less the `n` jobs pinned at the reference copy and
less that copy itself.

The identity is the PC summed over every class, so it holds only when every
`Z` is zero. With mixed think times the sum keeps the terms
`Z_u q(m, Q-1_u, n)`, two decrements below `N`, which the top two levels do
not carry; the descent then returned wrong (even negative) probabilities
without any warning. For mixed think times the sweep therefore carries levels
`0..r-2` as well, as `mom` does, each advanced along class `r` by the class-`r`
PC with its `n`-coupled term,

```
nr q_l(i, P-1_s, n) = Z_r q_l(i, P-1_s-1_r, n)
                    + sum_j m'_j L_jr q_{l+1}(i+1_j, P-1_s-1_r, n)
                    + n L_Mr q_l(i, P-1_s-1_r, n-1)
```

with every right-hand term at the previous point, and `q(N, n)` is read from
level 0 directly, with no descent. Models whose think times are all zero or
all positive keep the cheaper descent.

## Structure

The per-step system therefore has exactly procomom's shape,

```
A q(n) = B q_prev(n) + n [ DC q(n-1) + DD q_prev(n-1) ]
```

only assembled over the MoM basis rather than the CoMoM one. Columns are

```
[0, cardk*r)                 level-r,     index w*r + s
[cardk*r, (cardk+cardi)*r)   level-(r-1), index (cardk+i)*r + s
```

with `w` over `multichoose(M, r)`, `i` over `multichoose(M, r-1)`, and `s = 0`
meaning `P`, `s >= 1` meaning `P - 1_s`. Rows are mom's CE rows, its class-`s`
population constraints, and its class-`r` population constraints (the `B2r`
block), all with the `n`-coupled terms added. The system is square: the row
count identity `ce + cardi*(r-1) = cardk*r` is mom's `A12` row count.

- `genqmatrix.c` builds the four blocks densely, in the manner of
  `procomom/genpmatrix.c`.
- `main.c` sweeps the population as `mom/main.c` does, solving for
  `n = 0..sum(Ncur)` at each step, with the class transition handled as mom
  handles it (the old top level becomes the new level-`(r-1)` block).
- `qdecrease.c` is `mom/mdecrease.c` carrying the `n` index, descending to
  level 0 where the base component is `q(N,n)`. It is skipped for mixed think
  times, where `main.c` carries the lower levels instead (`lowlv_*`).

Dropping every `n`-coupled term recovers mom's own recursion, which is the
structural check that the port is faithful.

## Validation

Two independent oracles, since the obvious one turned out to be unreliable.

**Against exact convolution.** `promom -q` equals `bin/ca -q` summed over
classes to full double precision on all 9 models it solves:

```
01_single 0.0e+00   02_bottleneck 4.6e-16   03_think     3.1e-16
04_replicated 1.8e-16   09_asymmetric 2.3e-16   13_gld_small 0.0e+00
lcfs_1class 0.0e+00   lcfs_2class 4.3e-16     lcfs_3class  3.5e-16
```

**Against procomom.** `promom -P` is bit-for-bit identical to
`bin/comom --prob -P` on every model with all `mi_k = 1`.

**Where they disagree, procomom is wrong.** On `04_replicated` (station 1 has
`mi = 3`), against the exact per-station queue lengths from `ca`:

| station | mi | exact (ca) | procomom | promom |
|---|---|---|---|---|
| 1 | 3 | 2.534588116251616 | 0.8609086881853183 | 2.534588116251616 |
| 2 | 1 | 7.025688729838590 | 7.711274616873007 | 7.025688729838591 |
| 3 | 1 | 10.43972315390979 | 11.42781669494167 | 10.43972315390979 |

`procomom` is off at every station once any `mi > 1` is present, not only at
the replicated one. This is a pre-existing `procomom` defect, unrelated to
this module.

**Replicated stations.** `mi_k > 1` means `mi_k` replicated single-server
queues (this is how `bin/ca` expands them), so the distribution `-P` prints is
the marginal at ONE copy; `-q` multiplies its mean by `mi_k` to report the
station total, which is what makes the `ca` comparison above line up.

## Limits

- Closed models only; open/mixed (`LAMBDA`) and load-dependent (`MU`) stations
  are rejected with a message rather than mis-solved.
- The step matrix is mom's, so `promom` is singular on exactly the models that
  `bin/mom -X` rejects. Of the 28 models in `models/`, the direct solve
  succeeds on 9 and stops on 19: 15 mom-singular (`05`, `06`, `07`, `08`, `10`, `11`, `12`, the
  8 `test_singular*`), 2 load-dependent (`14_ld_multi`, `15_repairman`) and 2
  open/mixed (`16_mixed`, `17_mixed_ld`). The singular set is exactly
  `mom --safe`'s Tier 2 + Tier 3 set, which is the check that the shared
  coefficient matrix behaves as it should.

  On a singular system `promom` now runs the exact fallback of
  `util/singular_marg.h`, the marginal counterpart of mom's `util/singular.h`
  tiers: other class orders, stations with identical demands folded into
  one, classes with proportional demands and think times aggregated, then
  the exact limit of a perturbation by Lagrange interpolation over Nt+1
  perturbed solves. The interpolation works on the UNNORMALIZED marginals
  q_k(N, n), which are homogeneous polynomials of degree Nt in (L, Z) like G;
  the normalized probabilities are only rational in t. One extra perturbed
  solve is predicted from the interpolant and must match exactly, otherwise
  the tier reports failure. Every tier is exact; the route taken goes to
  stderr (and to stdout in the default text report). `-X`/`--no-perturb`
  restores the old fail-fast behaviour, which `mom --prob --safe` uses.

  On the 305 small brute-force models `promom` is now exact on all 305; the
  121 it used to decline were recovered by class order (14), merged stations
  and/or classes, possibly with a class order (78), and interpolation (29).
  On `models/`, `05_sparse` and `07_mixed` go through interpolation and
  `08_multiclass`/`11_swapped` through class order; `06_large`, `10_diverse`
  and `12_expanded` take more than 300 s in the fallback (interpolation
  costs Nt+1 full solves with long rationals), where `camarg` is cheaper.

## Multi-modular mode (`--mod`)

`mom --prob --mod` runs this same solver's source modulo word-size primes (compiled
a second time against `modimg/zq_shim.h`), then combines the residues by CRT
and rational reconstruction. The output is the same as without `--mod`.
Under `--mod`, `-j n` means worker processes over primes. `mom --prob --mod -h`
lists the options of the mode, and `modimg/README.md` describes the
construction.
