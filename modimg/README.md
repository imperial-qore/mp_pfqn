# modimg - the multi-modular mode (`--mod`) of the MoM-family solvers

`modimg/` gives an exact rational solver a multi-modular mode built from that
solver's own source, unchanged. Six solvers have it, as the option `--mod`:

| solver | output under `--mod` |
|---|---|
| `gmom`, `gcomom` | `-l -e -g -t -q -d`, as without `--mod` |
| `mom --prob`, `comom --prob`, `gmom --prob`, `gcomom --prob` (promom, procomom, progmom, progcomom) | `-P -q`, as without `--mod` |

`mom --mod` and `comom --mod` run older, hand-written engines (`mommod/`,
`comommod/`), not built here. `binmom`/`bincomom` have no modular mode: binary splitting
saves work only while the integers grow, and modulo p they do not.

```bash
source ./setup-env.sh
make -C gcomom                          # plain C; builds the --mod mode too
./bin/gcomom --mod -t models/09_asymmetric.qn
./bin/gcomom --prob --mod -P -j 8 models/09_asymmetric.qn
./bin/gcomom --mod -h                   # the options of the modular mode
```

## How it works

**The image.** `zq_shim.h` is force-included ahead of every source of the
rational solver (`gcc -include`). It redefines `mpq_t` as one machine word,
a residue modulo the current prime in Montgomery form (`zpla/`), and every
`mpq_*` call as the same operation in Z/p. The solver's recursion,
factorizations and sub-model tree then compute the image of the rational
computation modulo p. Each solver adds one image entry point under
`#ifdef MODIMAGE` (`gcomom_image`, ...). It runs the callback that
`util/singular.h` or `util/singular_marg.h` already calls, and returns the
residues of the exported quantities:

- G solvers: `G(N)`, `G(N-1_r)`, `G^{+k}(N-1_r)` (the `util/singular.h` layout);
- marginal solvers: the unnormalized per-copy marginal `q_k(N, n)` of every
  station (the `util/singular_marg.h` layout).

The image objects are linked into one relocatable object with only the entry
point left global (`ld -r`, `objcopy --keep-global-symbol`), so they cannot
clash with the solver's own rational objects, which go into the same binary.
`mod.mk` holds the shared build. Each solver's `Makefile` names its sources
and adds `$(MODOBJS)` to its link line. Its `main()` hands over to
`<solver>_modmain` (the driver, below) as soon as `--mod` is on the command
line.

**What the shim preserves.** Reduction mod p is a ring homomorphism, so
sums, products and divisions by values that are nonzero mod p map exactly.
A division by a residue 0 sets `ZP_SINGULAR`, and that prime is dropped as
unlucky. A zero test (`mpq_sgn != 0`, `mpq_equal`) keeps its meaning. An
order test (`mpq_cmp < 0`) compares residues instead: only pivot searches
use it, and any nonzero pivot gives the same unique solution. Code that
wrote an mpq's numerator or denominator directly now goes through
`q_set_zmul_si`, `q_set_zmul_z` and `q_div_si` (`util/util.h`). The raw
`mpq_numref`/`mpq_denref` resolve to functions that abort inside an image,
so a missed site fails loudly. `mpz_t` stays GMP's. The integer convolution
sub-models (`gcomom`, `progcomom`, `util/marglift.h`) reduce their lattices
mod p and run on machine words (`Z_RED`, `z_addmul_red`).

**The driver** (`moddrv.c`, with `gdrv.c`/`mdrv.c` compiled as `<solver>_modmain`):

- The modulus is sized in advance from `util/gbound.h`. A quantity at
  population n with value at most `G_up` and denominator dividing `D` is
  exact once `M > 2 G_up D^2`.
  - `D` is `prod_{r: Z_r != 0} n_r!` for integer multiplicities.
  - It is `mden^{|n|} prod_r n_r!` for rational ones. A station factor
    `(e)_m / prod n_r!` with `e = a/d` has a denominator dividing
    `d^m prod n_r!`.
  - The marginals use the bound of `G(N)`: `q_k(N, n) >= 0` and
    `sum_n q_k(N, n) = G(N)`.
- One probe prime runs first. If it and a second prime both report a
  singular system, `md_solve` returns 1. Then all the primes the bound still
  needs run in one batch.
- With `-j n` the batch is split over `n` forked worker processes that write
  into shared memory. The images keep the rational solvers' globals and
  caches, so they are never threaded.
- CRT, then bounded rational reconstruction (`zp_ratrecon_bounded`). If a
  bound fails to reconstruct (it should not), or `--adaptive` is given, the
  loop grows geometrically until two reconstructions agree.
- `-W n` runs `n` further primes that must reproduce every value.
- `md_solve` has the fallback callback contract (0 solved, 1 singular,
  2 error). A singular model therefore goes through `sg_solve_tiered` or
  `sgm_solve_tiered` (other class orders, merged stations or classes, exact
  interpolation), and each derived or perturbed model is solved by the same
  CRT loop. The images run with the solvers' internal fallbacks off, except
  the exact convolution sub-models.

`gmom --mod` never perturbs: where `gmom` falls back to an approximate
perturbation, `gmom --mod` goes to the exact tiers.

## Options

Under `--mod` every solver takes its usual output flags and `-X` (fail on a
singular system), plus the options below. Its other options (`--stats`
excepted) do not apply. `-j` changes meaning: without `--mod` it is threads
over sub-models (`gmom`, `gcomom`, `progmom`, `progcomom`), and with `--mod`
it is worker processes over primes.

| flag | meaning |
|---|---|
| `-j n` | worker processes, primes split among them (default 1) |
| `--primebits b` | prime size in bits (default 61) |
| `-W n` | witness primes (default 0) |
| `--adaptive` | stop at a stable reconstruction instead of the a-priori bound |
| `--stats` | primes, unlucky primes and modulus size on stderr |
| `--bmax B` | `gmom`, `progmom`: maximum branching factor, as without `--mod` |

## Validation

- `gcomom --mod` and `gmom --mod` (`--bmax 1` and `2`) print the same
  output as without `--mod` with `-e`, `-t` and `-q` on every non-singular
  model in `models/`, the fractional-multiplicity models included. `gmom`
  refuses R = 1.
- On the singular models (05, 07, 08, 11, 12, `test_singular*`),
  `gcomom --mod` matches `gcomom` everywhere. `gmom --mod` is exact where
  `gmom` perturbs: on `test_singular4` it gives `ca`'s X = 1 where `gmom`
  prints 0.9999999999999999.
- The four marginal solvers print the same `-P` and `-q` with and without
  `--mod`.
- All six are in the regression suite (`run_unit_tests.sh`): `gcomom --mod`
  and `gmom --mod` in the closed and fractional lists, the marginal ones in
  the `-P` group against `camarg`. `gmom --mod` is skipped there on the
  models `gmom -X` refuses (singular under every class order).

## Limits

- Closed, load-independent models only. The marginal solvers also need
  integer multiplicities, as their rational versions do.
- Each prime repeats the rational solver's whole run, setup and convolution
  sub-models included. How the cost compares with the rational solver
  depends on how much of that solver's time goes into big-number arithmetic.
- `gmom --mod` on a model that is singular under every class order goes to
  exact interpolation, a CRT solve per perturbed model. That takes minutes
  on `12_expanded` and more than an hour on `10_diverse`.
