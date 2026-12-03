# mom --prob --safe - marginal probabilities, exact wherever a class order makes them so

`bin/mom --prob` inherits mom's coefficient matrix, so it is singular on exactly
the models `bin/mom -X` rejects. By default `promom` then runs its own exact
fallback (`util/singular_marg.h`); this wrapper calls `promom -X`, as
`mom --safe` calls `mom -X`, so the tiers below are its own.
`mom --prob --safe` recovers the models whose singularity depends only on which
class is processed last, using the class-permutation tier of Casale, "CoMoM"
(IEEE TSE 2009), Appendix A, and the tier driver shared with `mom --safe`,
`comom --safe` and `gmom --safe` (`util/safe_tiers.c`).

```bash
source ./setup-env.sh
make -C mom          # builds bin/mom --prob, --safe included
./bin/mom --prob --safe models/08_multiclass.qn -q
```

Options are those of `promom`: `-P` (distribution per station), `-q` (mean
queue length per station).

## Tiers

| tier | method | handles |
|---|---|---|
| 1 | `bin/mom --prob -X` | non-singular models |
| 2 | `promom -X` with a different recursion class (O(R) search) | singularities that depend only on which class is processed last |
| 3 | exact convolution marginals (`bin/ca --prob`) | genuine degeneracies no class order removes |

Tier 3 is `bin/ca --prob`, not `bin/ca`: the other wrappers fall back to `ca`,
exact for `G`/`X`/`Q`, but that returns mean queue lengths rather than
marginal DISTRIBUTIONS. `camarg` is the convolution analogue for
distributions and has no coefficient matrix, so it is exact on degenerate
models too. It costs the full population lattice, exponential in `R`, which
is why it is the last tier. This module originally had no Tier 3 and declined
those models; `camarg` was written to close that.

## Output is not un-permuted

The other wrappers map a Tier-2 `-t`/`-q` result back to the original class
order, because those results are indexed by class. `promom`'s `-P` and `-q`
are indexed by STATION and carry no class index at all: the marginal at a
station does not depend on the order the classes are processed in. So this
wrapper declares `permuted_flags = ""` and prints a Tier-2 result exactly as
it comes back. That field was added to `safe_cfg` for this module; the three
existing wrappers declare `"-t -q"` and are unaffected.

## Validation

`mom --prob --safe -q` equals `bin/ca -q` summed over classes on all 11 of the 28
models in `models/` that it answers, `promom` alone answering 9:

```
Tier 1/2 (11): 01_single 02_bottleneck 03_think 04_replicated 08_multiclass
               09_asymmetric 11_swapped 13_gld_small lcfs_1class lcfs_2class
               lcfs_3class                      max relative error 4.6e-16
Tier 3   (13): 05 06 07 10 12 and the 8 test_singular*, via camarg,
               all exact against ca (max relative error 3.8e-16)
declined  (4): 2 load-dependent (14_ld_multi 15_repairman),
               2 open/mixed (16_mixed 17_mixed_ld)

24 of 28 answered, all exact, against 11 before camarg existed.
```

Tier 3 in action on a model the wrapper used to decline:

```
05_sparse   7.029371599625782  2.714314259317468  1.210158762282142  3.466738499139438  5.579416879635168
ca summed   7.029371599625782  2.714314259317468  1.210158762282142  3.466738499139439  5.579416879635168
```

Tier 2 recovers the two models `promom` alone declines for a
class-order-dependent singularity, the same two `mom --safe` answers at its
Tier 2:

```
08_multiclass  3.970840712887463e+00  7.058318574225073e+00  3.970840712887463e+00
ca (summed)    3.970840712887463e+00  7.058318574225074e+00  3.970840712887463e+00

11_swapped     2.695487897605068e-03  7.996452677998317e+00
ca (summed)    2.695487897605068e-03  7.996452677998317e+00
```

`mom --safe`, `comom --safe` and `gmom --safe` are bit-for-bit unchanged by the
`safe_cfg` extension.

A load-dependent model never reaches the class search (the driver skips it
for `isLD`), so with no Tier 3 it is reported as out of domain rather than as
singular -- otherwise `14_ld_multi` and `15_repairman` would be blamed on a
degeneracy they do not have.

## Relation to the other wrappers

| wrapper | Tier 1/2 solver | Tier 3 | Tier 2 does real work? |
|---|---|---|---|
| `mom --safe` | `mom -X` | `ca` | yes |
| `comom --safe` | `comom` | `ca` | yes |
| `gmom --safe` | `gmom -X` | `ca` | no, gmom reorders internally |
| `mom --prob --safe` | `promom` | `camarg` | yes |
