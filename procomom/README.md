# procomom - ProCoMoM, marginal queue-length probabilities on the CoMoM basis

No binary of its own: this solver is `comom --prob` (`util/prob.h`). It was
`bin/procomom`; its objects are linked into `bin/comom` as one relocatable object.
The solver is still called `procomom` below.

`procomom` computes the marginal queue-length distribution `P(n_k = n)` of
every station and the mean queue lengths that follow, by carrying a
probability vector alongside CoMoM's population recursion:

```
A p(n) = B p_prev(n) + n [ DC p(n-1) + DD p_prev(n-1) ]
```

`bin/mom --prob` is the same construction on the MoM basis; see `promom/README.md`
for the derivation of the three identities behind that recursion, which apply
here too.

```bash
source ./setup-env.sh
make -C comom
./bin/comom --prob models/02_bottleneck.qn -P    # distribution, one row per station
./bin/comom --prob models/02_bottleneck.qn -q    # mean queue lengths
./bin/comom --prob models/02_bottleneck.qn -p 20 # perturbed (approximate) solve
./bin/comom --prob models/08_multiclass.qn -X -q # fail on a singular system
```

On a singular system `procomom` runs the exact fallback of
`util/singular_marg.h`, the same as `promom` (see `promom/README.md`, Limits):
other class orders, merged identical stations, merged proportional classes,
then exact interpolation of a perturbation limit. It used to auto-perturb at
digit 20 and return an approximation (abs error up to ~1e-16 after the
multiserver fixes); that mode is still available on request with `-p digit`.
`-X`/`--no-perturb` fails instead. On the 305 small brute-force models every
`-P` and `-q` result is now exact (before: 228 and 261). The interpolation
tier costs Nt+1 full solves, so on models where a single perturbed solve was
already impractical (`05_sparse`, below) it is impractical too; use `camarg`.

`--progress` reports per-step timing on stderr; stdout stays machine-readable.
A run can take hours, and without it a slow run is indistinguishable from a
hung one.

## Where the time goes

Two quite different cost regimes, worth telling apart before optimising:

**Large basis, small numbers.** `10_diverse` (M=8, R=4) is NOT singular and
never perturbs, but its basis is 1320:

```
station 1/8  class 1/4  Nr 1/25  basis 1320  gen 0.08s  AtA 4.6s  LU 1.2s  solve 0.1s  step 6.5s  peak 2 bits
```

560 steps at ~6.5 s is about an hour, roughly 75% of it in `mpq_mattransmul`
forming `AtA`/`AtB`/`AtDC`/`AtDD`. Those four products are rebuilt from
scratch every step even though `A`, `B`, `DC`, `DD` depend on the population
only through the scalars `nd_s = Ncur[s-1] - Dn[d][s-1]` in the PC rows.
Updating `AtA` incrementally instead would remove most of that. NOT DONE.

**Coefficient growth after perturbation.** `05_sparse` hits `Singular AtA at
class 2, Nr=1`, retries at digit 20, and the rationals then inflate without
bound:

```
class 2/4  Nr 6/6   LU   0.01s  solve  0.01s  step   0.07s  peak   13 bits
class 3/4  Nr 4/4   LU   0.99s  solve  1.01s  step   2.05s  peak 1426 bits
class 4/4  Nr 1/2   LU 142.91s  solve 44.95s  step 187.92s
```

`AtA` stays flat at 0.04 s -- its matrices hold the small original demands --
while LU and back-substitution explode. This model is impractical for
`procomom`, not merely slow, and the incremental-`AtA` idea above would not
help it. `bin/ca --prob` returns it exactly in seconds and is the right tool
there.

## Multiserver stations: three defects, all fixed

Found by parity testing against `bin/mom --prob` and exact `bin/ca` on
`04_replicated`. Before the fixes, `procomom -q` was wrong at EVERY station of
any model containing a replicated station, not only the replicated one:

| station | mi | exact (ca) | procomom before | procomom now |
|---|---|---|---|---|
| 1 | 3 | 2.534588116251616 | 0.8609086881853183 | 2.534588116251616 |
| 2 | 1 | 7.025688729838590 | 7.711274616873007 | 7.025688729838591 |
| 3 | 1 | 10.43972315390979 | 11.42781669494167 | 10.43972315390979 |

`procomom -P` is now bit-for-bit identical to `promom -P` on this model, the
two bases agreeing exactly as they should.

Wider `mi>1` coverage is in `bugs/procomom_multiserver/`: four small fixtures
putting the replicated station first, last (which exercises the replicated
REFERENCE path for every station in turn), everywhere, and alongside think
times. All four match `ca` and `camarg` exactly, `-P` bit-for-bit. They exist
because the replicated models in `models/` cannot serve as a quick check --
`10_diverse` needs about an hour and `11_swapped` is degenerate.

**1. Missing multiplicities.** `genpmatrix.c` never referenced `qnm->mi`,
while the CoMoM system it mirrors carries `mi[k-1]*L[k-1][s-1]` in its
population constraints (`comom/setupls.c:103`) and `mi[k-1]*L[k-1][r-1]` in
the class-`r` block (`comom/setupls.c:135`). Both are now weighted. Any `mi`
factor is the identity when all `mi = 1`, so this cannot change a
single-server result, and none changed.

**2. No column for the reference station's own replica.** The station being
measured is rotated to position M, and its replica term carries multiplicity
`mi_M - 1` (see the PC identity in `promom/README.md`). The basis holds the
base component plus stations `1..M-1`, so station M had nowhere to live.

The stride is now set per rotation (`set_stride` in `main.c`): `M+1`
components when the reference station is replicated, `M` otherwise. Widening
it unconditionally does NOT work -- with a single-server reference the weight
`mi_M - 1` is zero everywhere, so the extra column is unconstrained and
`A^T A` goes singular. That is presumably why station M was dropped in the
first place; the omission is only correct while `mi_M = 1`.

**3. Per-copy versus per-station means.** `mi_k > 1` means `mi_k` replicated
single-server queues, so the distribution is the marginal at ONE copy and the
station total is `mi_k` times its mean. `-q` now applies that factor, which is
what makes it comparable with `ca -q` summed over classes. `-P` remains the
per-copy distribution, the same convention as `promom -P`.

## Fixed: duplicated rows on the perturbation retry

`main.c` printed each station's result inside the rotation loop, but a
singular solve `goto`s back to `solve_attempt` and recomputes ALL stations
with the perturbed model. Rows already emitted were therefore printed twice.
On `11_swapped` (M=2) `-q` produced three rows, the first two identical, so
any downstream parse silently mis-associated stations. Both `-q` and `-P` now
buffer their results and print only after all `M` stations have succeeded.

## Relation to promom

| | procomom | promom |
|---|---|---|
| basis | CoMoM: population shift x station | MoM: replica combination x class decrement |
| singular models | exact fallback (`util/singular_marg.h`); `-p` for the old perturbation | exact fallback (`util/singular_marg.h`) |
| replicated station elsewhere | correct (after the fixes above) | correct |
| replicated REFERENCE station | correct (after the fixes above) | correct |
| `-P` convention | marginal at one copy | marginal at one copy |
| `-q` convention | station total (`mi` x per-copy mean) | station total |

## Multi-modular mode (`--mod`)

`comom --prob --mod` runs this same solver's source modulo word-size primes (compiled
a second time against `modimg/zq_shim.h`), then combines the residues by CRT
and rational reconstruction. The output is the same as without `--mod`.
Under `--mod`, `-j n` means worker processes over primes. `comom --prob --mod -h`
lists the options of the mode, and `modimg/README.md` describes the
construction.
