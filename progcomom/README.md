# progcomom - marginal queue-length probabilities on gcomom's basis

No binary of its own: this solver is `gcomom --prob` (`util/prob.h`). It was
`bin/progcomom`; its objects are linked into `bin/gcomom` as one relocatable object.
The solver is still called `progcomom` below.

`progcomom` computes the exact marginal queue-length distribution
`P(n_k = n)` of every station, and the mean queue lengths that follow, by
running `gcomom`'s recursion (CoMoM basis with r-1 queue removals per level,
see `gcomom/README.md`) with an extra index `n`. It is to `gcomom` what
`procomom` is to `comom` and `promom` is to `mom`; `progmom` is the same
construction on `gmom`'s basis.

```bash
source ./setup-env.sh
make -C gcomom                          # builds bin/gcomom, --prob included
./bin/gcomom --prob models/09_asymmetric.qn -P # distribution, one row per station
./bin/gcomom --prob models/09_asymmetric.qn -q # mean queue lengths
```

| flag | meaning |
|---|---|
| `-P`, `--prob` | marginal distribution at one copy of each station, one row of `Nt+1` probabilities per station |
| `-q`, `--qlen` | mean queue length per station, total over its `mi` copies (comparable with `ca -q` summed over classes) |
| (none) | both, in readable form |
| `-X`, `--no-perturb` | fail on a singular system instead of the exact fallback |
| `-j n` | threads, as in `gcomom` |
| `--stats` | `gcomom`'s statistics on stderr, once per reference station |

The output conventions are `promom`'s and `procomom`'s.

## The lift (`util/marglift.h`)

For reference station `k` let `W'` be the model with one copy of `k` removed.
The unnormalized probability that a copy of `k` holds `n` jobs is

```
F(N, n) = sum_{|j|=n} (n!/prod j_r!) prod L_kr^{j_r} G_{W'}(N - j)
        = n! [w^n] G_{W'}(N)  with think times  Z -> Z + w L_k
```

because `e^{w L_k.x}` is the generating function of a delay with think times
`w L_k`. So the marginal is a normalizing constant of `W'` that is polynomial
in `w`. The `n`-coupled terms that `promom` derives one identity at a time
all come from this one substitution. Any exact G recursion yields it by
carrying `X_n = n! [w^n] X` for every quantity `X`:

- relations whose coefficients do not contain `Z` (CE, queue removal, the
  demand side of a PC) act on each `X_n` separately. The coefficient
  matrices, the row selection and the block LU factorizations are therefore
  `gcomom`'s on `W'`, computed once and reused for every `n`;
- a term `Z_s X` becomes `Z_s X_n + n L_ks X_{n-1}`;
- `X_n = 0` once `n` exceeds the total population of `X`, so each step
  only runs `n` up to its own population.

For `gcomom` that means:

```
class-c PC  n_c P_n[d] = Z_c P'_n[d] + n L_kc P'_{n-1}[d] + sum_k v_k L_kc Q'_n[k,d]
PC (s < c)  right-hand side (N_s-d_s) P_n[d] - Z_s P_n[d+1_s] - n L_ks P_{n-1}[d+1_s]
idle class  Z_s Q_n[k,d+1_s] - (N_s-d_s) Q_n[k,d] = -n L_ks Q_{n-1}[k,d+1_s]
```

The last row needs some care. A class with no demand in a sub-model's
support and no think time is decoupled in `gcomom` (`Q = 0` while it has
jobs). Here it is decoupled only if the reference station has no demand in
it either. Otherwise its lifted think time `w L_ks` is nonzero, and it keeps
the population-constraint row even with `Z_s = 0`.

The full model's `P_n[0]` at `N` is `F(N, n)`. `W'` loses station `k` when
`mi_k = 1`. When `W'` has no station left, it is a delay alone and `F` is a
closed-form convolution.

Singular sub-models whose population lattice fits go to the lifted integer
convolution: `gcomom`'s, with `PW = Nt+1` polynomial coefficients per lattice
point and the delay `prod_s (Z_s + w L_ks)^{n_s}`. The cap is `gcomom`'s
4e6 entries, now counted as lattice x `(Nt+1)` x `(support+1)`. Anything
else goes to `util/singular_marg.h`: other class orders, merged stations or
classes, then exact interpolation.

## Validation

Against `bin/ca --prob -P` (exact convolution marginals):

- **Non-singular models in `models/` (16 of them):** 01, 02, 03, 04, 09,
  13, 18-24 and the three `lcfs_*`. All match `camarg` bit for bit at the
  printed 15 digits, including `04_replicated` (`mi = 3`) and the
  mixed-think-time models.
- **Singular models (15):** 13 are exact, all solved by the direct route
  through convolution sub-models: 05, 07, 08, 11, 12 and the 8
  `test_singular*`. `06_large` and `10_diverse` exceed the 300 s limit (see
  Limits).
- **Random models (80):** R <= 3, M <= 4, N_r <= 3, `mi` in {1,2,3}, think
  times, and demands drawn from {0,1,2,3,5}, so zero and equal demands are
  common. All 80 are exact, every one by the direct route.
- **Edge cases:**
  - a class whose only demand is at the reference station, with `Z = 0`
    (the idle-class row above);
  - a single class;
  - a single station.

## Performance

Wall clock with `-q`, one core, shared host (`Z = 0`, distinct random
demands; `09` is the model file):

| model | camarg | promom | procomom | progmom | progmom --bmax 2 | progcomom |
|---|---|---|---|---|---|---|
| 09_asymmetric M=6 R=3 | 0.5 s | 9.7 s | >120 s | 6.8 s | 4.2 s | 2.6 s |
| M=8 R=3 N=(4,4,10) | 0.03 s | 17.9 s | >120 s | 10.1 s | 1.6 s | 0.6 s |
| M=12 R=3 N=(3,3,8) | 0.03 s | >120 s | >120 s | >120 s | 6.8 s | 2.5 s |
| M=5 R=4 N=(3,3,3,6) | 0.02 s | 5.6 s | >120 s | 4.7 s | 1.1 s | 0.26 s |

`progcomom` is the fastest of the moment-basis marginal solvers, for the
same reason `gcomom` beats `comom`: small blocks instead of one dense
system. Each step costs `Nt+1` back-substitutions per block. `camarg` is
still faster on these small lattices, since its cost is
`M x prod (N_r+1)`. The moment bases pay off once the lattice is large
compared to the basis: many jobs, few classes.

`bin/automom -P` picks among `camarg`, `promom`, `progmom`, `progmomb`
(`progmom --bmax R-1`) and `progcomom` from a cost model calibrated for
them (`automom/README.md`).

## Limits

- Closed models with integer multiplicities only. Open, mixed and
  load-dependent models are rejected, and so are fractional multiplicities:
  the marginal "at one copy" is undefined for them.
- A singular sub-model whose lifted lattice exceeds the cap goes to
  interpolation, which costs `Nt+1` full solves. This happens on `06_large`
  (576k lattice points x 76) and `10_diverse` (96k x 71). Both take more
  than 300 s, as they do with `promom`, while `camarg` takes 25 s and
  seconds respectively.

## Multi-modular mode (`--mod`)

`gcomom --prob --mod` runs this same solver's source modulo word-size primes (compiled
a second time against `modimg/zq_shim.h`), then combines the residues by CRT
and rational reconstruction. The output is the same as without `--mod`.
Under `--mod`, `-j n` means worker processes over primes. `gcomom --prob --mod -h`
lists the options of the mode, and `modimg/README.md` describes the
construction.
