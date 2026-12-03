# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

**mp_pfqn** is a C library for exact analysis of Product-Form Queueing Networks using GMP (GNU Multiple Precision) arithmetic. It computes normalizing constants, throughputs, and queue lengths for closed multiclass models. All arithmetic is done in exact rational precision via `mpq_t`/`mpz_t` types.

## Build & Run

```bash
# First time: install dependencies (GMP, MPFR)
sudo make install-deps

# Build all solvers
source ./setup-env.sh
make

# Rebuild after changes
make clean && make
```

Binaries are placed in `bin/`: `ca`, `recal`, `mom`, `comom`, `gmom`, `gcomom`, `automom`, `rndmodel`. Models with open classes (a `LAMBDA` section) have no solver: the MVA solvers (`mva`, `mvamx`, `mvaldmx`, `lcfsmva`) were removed.

**`bool` in headers**: `util/util.h` includes `<stdbool.h>` unconditionally. It must
not go back to defining `bool` as `unsigned int`: sources differ in whether they
include `<stdbool.h>`, so that made the same global a 1-byte `_Bool` in one object
and a 4-byte `unsigned int` in another, and `mom` silently returned wrong results in
a few percent of runs. See `mommod/README.md`.

## Testing

```bash
# Run full regression suite (compares output parity across all solvers)
./run_unit_tests.sh

# Run one model with all options
./run_unit_tests.sh models/03_think.qn

# Run one model with a specific option
./run_unit_tests.sh models/03_think.qn -- -t

# Run multiple specific options
./run_unit_tests.sh models/02_bottleneck.qn -- -e -l
```

The test script runs the closed solvers (ca, recal, mom, comom, gcomom, `mom --mod`, `comom --mod`, `mom --safe`, `comom --safe`, `gmom --safe`, `gcomom --mod`, `gmom --mod`, automom, cross-checked by ca --ld) with options `-e`, `-l`, `-t`, `-q` on each `.qn` model file, then diffs outputs for parity. On closed models `-P` compares the marginal distributions of `ca --prob` (camarg) and `mom`, `comom`, `gmom`, `gcomom --prob`, each with and without `--mod`, and `mom --prob --safe` (a timeout there is a SKIP: `comom --prob` and the interpolation fallback take minutes on the larger models). `gmom --mod` is skipped on the models `gmom -X` refuses (singular under every class order: 05-07, 10, 12, 28, `test_singular3-8`), where its exact interpolation takes up to hours (over an hour on 10_diverse). Timeout is 300s per test. Errors are logged to `test_errors_*.log`.
Runs outside a solver's domain are counted as SKIP, not errors: a refusal recognised by its message (`gmom`
singular under every class order), `recal` when its table
`C(Ntot+Mz-1, Ntot)` exceeds `RECAL_MAX` (1M entries; 07, 09, 10), and an option no solver implements for the
model type, and a cross-check oracle over the timeout (`ca --ld` on 10), which used to be dropped from the comparison without a word. Closed LD models run on `ca --ld`, on `mom`, `comom`, `gmom`, `gcomom --lld` (each also with `--mod`) and on `automom`, diffed against it; mixed models (open classes) are skipped, as no solver takes them; `ca --ld -t`/`-q`
give X and Q from the same G table (`cald_table`, one station left out per Q row).
Models with a fractional multiplicity on a station line (`models/2[5-9]_frac_*.qn`) run on `mom`, `comom`,
`gcomom`, `gmom` (gmom only when R >= 2) and `automom` and are diffed against `ca --ld` on
the equivalent load-dependent model, MU rates `t/(t+e-1)`, which the script writes on the fly. `gmom -e`
refusing `28_frac_singular` is expected (a SKIP): its unflagged run refuses an exact G on a singular model.

## Architecture

### Solver Modules (each has its own `main.c` and `Makefile`)

Options instead of binaries: `--mod` (multi-modular, `modimg/`, `mommod/`, `comommod/`), `--safe` (always exact, `util/safe_tiers.h`) and `--prob` (marginal probabilities: `mom --prob` is `promom/`, `comom --prob` `procomom/`, `gmom --prob` `progmom/`, `gcomom --prob` `progcomom/`, `ca --prob` `camarg/`, `util/prob.h`) and `--bin` (binary splitting of each class's steps: `mom --bin` is `binmom/`, `comom --bin` `bincomom/`, `util/bin.h`) and `--lld` (limited load-dependent stations on `mom`, `comom`, `gmom`, `gcomom`, `util/lld.h`, no directory of its own) and `ca --ld` (`cald/`, automatic on a MU model). The directories behind them build no program: each links its objects into one relocatable object (`ld -r` plus `objcopy --keep-global-symbol`) that the base solver links. In a base `main()` the dispatch order is `--lld` (which takes `--mod`, solving each piece by the modular engine, and refuses the other three), then `--bin` (which refuses the other three), then `--prob`, then `--safe`, then `--mod`, so `mom --prob --mod` and `mom --prob --safe` reach the pro solver's own `--mod`/`--safe`.

| Directory | Algorithm | Notes |
|-----------|-----------|-------|
| `ca/` | Convolution Algorithm | With multi-server station expansion |
| `cald/` (`ca --ld`) | Convolution with load-dependent stations (was `gld`, then `bin/cald`) | No program of its own: linked into `bin/ca` as `cald_cli.o` (main renamed `cald_main`), run by `ca --ld` and by `ca` on any model with a MU section (`ld_dispatch` in `ca/main.c`, first in its `main()`, refuses `--prob`).  Buzen's station-by-station convolution generalised to load-dependent rates (MU section); a load-independent station takes `ca`'s in-place Buzen update. `mi` copies folded into one load-dependent station (`util/replicas.h`), think time as a delay station. `-t`/`-q` from one G table over all populations (`cald_table`, one station left out per Q row). Separate code from `ca`: the suite's exact oracle on load-dependent and fractional-multiplicity models |
| `recal/` | Recursion by Chain (RECAL) | Efficient chain-based recursion |
| `mom/` | Method of Moments (MoM) | Exact linear system solve; optional LinBox C++ backend. Every run first folds identical stations into `mi` and aggregates proportional classes (`sg_solve_reduced`, exact; `--no-reduce` skips it), which also lets `-X` solve such models. Singular models are solved exactly by the tiered fallback of `util/singular.h` instead of the old automatic perturbation; tier 4 runs on mommod's modular engine (`mommod/engine.c`, linked as `mom/mmengine.o` with every symbol but the `mmengine.h` API made local), `-j` threads |
| `comom/` | Class-Oriented MoM (CoMoM) | BTF decomposition for sparse systems. Same exact reduction before every solve as `mom` (`--no-reduce`). Singular models are solved exactly by the tiered fallback of `util/singular.h` (derived models re-solved through `comom_main` in capture mode); tier 4 runs on comommod's modular engine (`comommod/engine.c`, linked as `comom/ccengine.o` with every symbol but the `ccengine.h` API made local), `-j` threads; `-X` fails instead, `-p` keeps the approximate perturbation |
| `gmom/` | Generalized MoM (divide-and-conquer, MoM(Bmax)) | `--bmax B` (default 1, the prefix chain): a sub-model with d queues adds min(d,B) GCEs and carries basis level max(1, r-min(d,B)) (paper Sec. 4.1.2-4.2, `setupb.c`); B=M is up to 300x faster than B=1 at M=R. `A^T A` factored once per (sub-model, class); single-queue sub-models advanced by their own square system and classes carried over exactly, not by convolution (was 88% of the run). Overdetermined per-level system solved by exact normal equations; lower replica levels carried through the recursion give G(N)/X/Q; closed models with any multiplicity, integer or rational (the tree runs on copy vectors). `-j` runs sub-models of equal queue count in parallel (OpenMP; `nck` table warmed first, not thread safe). `-p`/`-s` perturbation with analytic descaling, `-b` two-sided (+eps/-eps) bracket, `--force-perturb`, `-X`. See `gmom/README.md` |
| `comom --safe` (`comom/SAFE.md`) | CoMoM exact on singular models | Hybrid MVA/CoMoM (TSE'09 Appendix A): tiered orchestrator - plain CoMoM, then class-permuted CoMoM, then exact convolution (`ca`) for genuine loading degeneracies. Every tier exact. See `comom/SAFE.md` |
| `mom --safe` (`mom/SAFE.md`) | MoM exact on singular models | Same tiered construction on the MoM basis: plain `mom -X`, then class-permuted `mom -X`, then exact convolution (`ca`). Adds `-X`/`--no-perturb` to `mom` (fail instead of auto-perturbing). Tier driver shared with `comom --safe` (`util/safe_tiers.c`). See `mom/SAFE.md` |
| `gmom --safe` (`gmom/SAFE.md`) | Generalized MoM exact on singular models | Same tiers on gmom's b=1 basis: `gmom -X`, class-permuted `gmom -X`, then `ca`. Adds `-X`/`--no-perturb` to `gmom`. Tier 2 never fires (gmom picks the class order itself via its exact b=1 oracle); Tier 3 also absorbs gmom's domain limits (R=1, multiserver, load-dependent). Open/mixed reported as out of scope. See `gmom/SAFE.md` |
| `procomom/` (`comom --prob`) | ProCoMoM | Marginal queue-length probabilities on the CoMoM basis. Singular systems solved exactly by `util/singular_marg.h` (class orders, merged stations/classes, interpolation); `-p` keeps the old approximate perturbation, `-X` fails instead. Three defects fixed after parity testing against `promom`/`ca`: missing `mi` weights in the PC rows (was wrong at every station of any model with a replicated station); no basis column for the reference station's own replica (stride now `M+1` only when that station is replicated -- widening it unconditionally makes `A^T A` singular); and duplicated output rows on the perturbation retry. `-P` now matches `promom` bit-for-bit. See `procomom/README.md` `--progress` reports per-step timing on stderr; two cost regimes, large basis (AtA products, ~75% of a step, recomputed each step though almost nothing changes) and post-perturbation coefficient growth (LU 0.01s -> 143s on `05_sparse`, impractical -- use `camarg`). |
| `promom/` (`mom --prob`) | ProMoM | Marginal queue-length probabilities on the MoM basis (replica combinations x class decrements) instead of the CoMoM one. Same `A q(n) = B q_prev(n) + n[DC q(n-1) + DD q_prev(n-1)]` shape as procomom; the population constraint holds the reference copy out of the station sum. Singular systems solved exactly by `util/singular_marg.h` (`-X` fails instead, used by `mom --prob --safe`). `-q` matches exact `ca` to 5e-16; `-P` is bit-for-bit `procomom` on single-server models and CORRECT where procomom is wrong (any `mi>1`). See `promom/README.md` |
| `camarg/` (`ca --prob`) | Convolution marginals | Exact marginal queue-length distribution per station by Buzen convolution over the population lattice, `q_k(N,n) = sum_{|j|=n} (n!/prod j_r!) prod L_kr^{j_r} G_-k(N-j)`. No coefficient matrix, so never singular: the oracle for `promom`/`procomom` on degenerate models and `mom --prob --safe`'s Tier 3. Cost is exponential in R. See `camarg/README.md` |
| `mom --prob --safe` (`promom/SAFE.md`) | ProMoM exact on class-order singularities | Tier wrapper over `util/safe_tiers`: `promom -X`, then class-permuted `promom -X`. Tier 3 is `camarg` (exact convolution marginals), not `ca`, which returns means rather than distributions. Tier 2 recovers `08_multiclass` and `11_swapped`. See `promom/SAFE.md` |
| `binmom/` (`mom --bin`) | MoM by binary splitting | Same recursion and output as `mom` (byte-identical), but within each class the steps `n g(n) = (nP+Q) g(n-1)` (blocks fixed per class) are multiplied together by binary splitting over the integers: about `d^3 N polylog N` instead of `d^2 N^2 log N`. Splits a class only when `N_r >= 2 d^2` (`--cross`), else takes `mom`'s steps; `-j` threads the products. Up to 500x faster than every other solver at small basis and large population; matches `mom` elsewhere; `mommod` stays faster at moderate basis. Prototype: refuses mixed zero/non-zero think times and singular systems (use `mom`). See `binmom/README.md` |
| `bincomom/` (`comom --bin`) | CoMoM by binary splitting | `bin/comom` itself (its `main.c` compiled with `main` renamed, comom's objects and `ccengine.o` linked) plus one hook, `COMOM_ADVANCE`: once a class system is set up it moves the basis from `n_r = 0` to `N_r - (M+1)` by binary splitting (`util/binsplit.h`); the last `M+1` steps stay with comom. The step matrices are read off `comom_step()` (comom's step, moved unchanged into a function) at `n = 1, 2`, so every special path of comom is inside them; a guard checks them against a real step. Byte-identical to `comom`, every flag and the singular fallback included, no refusals of its own. Splits when `N_r - M - 1 >= 2 d^2` (`--cross`). 330x faster than comom at small basis and large population, the same elsewhere. See `bincomom/README.md` |
| `mommod/` (`mom --mod`) | Multi-modular MoM | No program of its own since the standalone `bin/mommod` was dropped: `bin/mom` links the engine (`mmengine.o`, `cli.o` = this `main.c` as `mommod_main`) and hands over to it on `--mod`. Whole recursion replayed in `Z/p` for many word-size primes, CRT plus rational reconstruction at the end, OpenMP over primes (`-j`). The modulus is sized in advance from proven bounds on every exported constant (`util/gbound.h`: denominator divides `prod N_r!` over classes with think time, `G <= F(x)/x^N`), so one bounded reconstruction is exact; about half the primes of the old adaptive schedule, which `--adaptive` keeps. `-B` halves the prime count via denominator-bounded reconstruction, verified against witness primes held out of the CRT (`-W`); off by default since it is probabilistic. Singular models are solved exactly by a tiered fallback: other class orders, merging identical stations or proportional classes, then interpolation of the exact limit of a perturbation (tiers 1-3 shared in `util/singular.h`, tier 4 per prime). See `mommod/README.md` |
| `comommod/` (`comom --mod`) | Multi-modular CoMoM | No program of its own since the standalone `bin/comommod` was dropped: `bin/comom` links the engine (`ccengine.o`, `cli.o` = this `main.c` as `comommod_main`) and hands over to it on `--mod`. The `comom` class-oriented recursion replayed in `Z/p` for many word-size primes, CRT plus rational reconstruction at the end, OpenMP over primes (`-j`). Modulus sized in advance from `util/gbound.h` as in `mommod` (`--adaptive` for the old schedule). Same flags as `mommod`, except that `-B`'s denominator bound defaults to a third of the modulus: CoMoM denominators grow with the population instead of staying a few dozen bits wide. Singular models are solved exactly by the same tiered fallback as `mommod`. See `comommod/README.md` |
| `gcomom/` | CoMoM with multi-branch queue removal | CoMoM's class recursion plus queue removal of **r-1 stations per level**, which brings the CoMoM decrement depth from M to 1 (b=1 removal, gmom's scheme, gives nothing on this basis: depth must stay m for r>=3). Sub-models are copy vectors `v <= mi` (native `mi`), closed under removing one copy of each of their top R-1 support stations; supports smaller than R-1 run at CoMoM depth `|support|`. Coefficient matrices are fixed per class: independent rows chosen mod p (exactly over Q if inconclusive), split into independent blocks, each LU-factored once; a step is a back-substitution per block. Singular sub-models (equal or proportional demand rows, zeros) are solved by integer Buzen convolution over the lattice when it fits (`CONV_MAX`), else `util/singular.h`; `-X` fails instead. `-j` runs setup for all sub-models and each step level by level (equal total copies) in parallel, byte-identical output. ~1500x faster than `comom` at M=16, R=3 (comom's dense per-class LU dominates). See `gcomom/README.md` |
| `progmom/` (`gmom --prob`) | ProgMoM | Marginal queue-length probabilities on `gmom`'s basis (MoM(Bmax), `--bmax`, `-j`). Per reference station k the recursion runs on `W'` (one copy of k removed) with every basis vector lifted to `X_n = n! [w^n] X` of think times `Z + w L_k` (`util/marglift.h`): `A^T A` is gmom's, and the think-time parts of `D`/`F` come from a second `setupb` call at `Z + L_k`. Lower replica levels always carried; base levels by lifted convolution; R=1 gains an empty class. `-P`/`-q` bit-for-bit `camarg` on all 16 non-singular models at every Bmax; inherits gmom's singularities on equal/proportional demand rows (45 of 80 random models via `util/singular_marg.h`). See `progmom/README.md` |
| `progcomom/` (`gcomom --prob`) | ProgCoMoM | Marginal queue-length probabilities on `gcomom`'s basis, by the same lift: gcomom's row selection and block LU on `W'`, one back-substitution per block and per n; a class idle in the support keeps its PC row when the reference station has demand in it. Singular sub-models by lifted lattice convolution (cap counts lattice x (Nt+1)), else `util/singular_marg.h`. Bit-for-bit `camarg` on 16 non-singular and 13 singular models and 80/80 random models (all direct); the fastest moment-basis marginal solver (4x promom on 09, 30x at M=8 R=3). `06_large`/`10_diverse` exceed the lifted cap and take >300 s (use `camarg`). See `progcomom/README.md` |
| `--lld` (`util/lld.h`) | Limited load-dependent stations on `mom`, `comom`, `gmom`, `gcomom` | Casale, Harrison, Ong, Perf. Eval. 2021 (IFIP Performance), Thm. 3: `H(N) = sum_{0<=d<=N, |d|<=V} G_sigma(N-d) E(d)`, `G_sigma` the fixed-rate model with demands `L_kr / mu_k(s_k)` (scaled to integers by the lcm D of the numerators, `G_sigma(n) = G'(n)/D^|n|`), `E(d)` eq. (14) as a product over copies of station polynomials on the lattice `|d| <= V = min(Nt, sum mi_k (s_k-1))`, `s_k` the rate limit. One host solve per `N-d` in the `util/singular.h` layout (reduction and singular fallback included, `-X` fails instead); `X_r = H(N-1_r)/H(N)`; `Q_kr H = sum_d [E(d) mi_k sigma_kr G^{+k}(N-d-1_r) + E_kr(d) G(N-d)]` (derivative of Thm. 3; the paper's App. A.1 route needs functional servers). `gmom` gets a rational in-memory solve (`gmom_sg_direct`, an empty class added when R=1). Output identical to `ca --ld` on 688/688 random comparisons. Pays off for small limits (m32 at 25 jobs/class: ca --ld 127 s, gcomom 0.35 s); with `V >= Nt` ca --ld is faster, and gmom's pieces singular for its basis go to exact interpolation over Q (slow: two 4-class models over 25 min). `--lld --mod`: each piece by the modular engine (`lld_cfg.mod`): `mommod_solve_direct`/`comommod_solve_direct` (exported from the engines with `*_apriori`) plus `*_interp` per prime, engine options `--primebits -B -W --denbits --adaptive --stats`; gmom/gcomom call `md_solve` (`modimg/moddrv.c`) with their own image (`-I../zpla -I../modimg` in their CFLAGS), `md_parse_opt` options. Identical to ca --ld on 1216/1216 comparisons; the two slow gmom models take 97 s and 58 s. Fractional `mi` refused |
| `automom/` | Solver selector | Runs the exact MoM-family solver predicted fastest by theoretical complexity only (no fitted constants): closed-form work W from each solver's basis sizes, times the cost of one operation, `n log2(n+1)^2` word operations for exact rationals on `n = b/64+1` limbs and 1 for the modular solvers (whose W counts every prime); candidates run in order until one succeeds (binmom/gmom refusals fall through; gmom always with `-X`). `gmomb` = `gmom --bmax R-1`. b and the modular prime count come from `util/gbound.h`. closed LD models ranked among ca --ld and `mom`/`comom`/`gcomom`/`gmom`/`gmomb --lld` (work = pieces x the solver's W on the fixed-rate model of the pieces; ca --ld = lattice convolution, last resort; gmom(b) with `-X`; the `--lld --mod` variants `*_lld_mod` only on `--solver`: predicted 20-30x cheaper, measured slower in 6 of 7 timings), models with open classes are refused; fractional multiplicities only to mom/comom/gcomom/gmom(b), gmom/gcomom costed on copy vectors. `--explain`, `--dry-run`, `--solver`, `--race` (top two at once when within 3x). `-P` ranks the marginal solvers instead (camarg, promom, progmom, progmomb = `progmom --bmax R-1`, progcomom; work = the G recursion x M stations x (Nt+1)); promom/progmom run with `-X` so a singular model falls through, camarg is the never-singular last resort. Update the W formula after changing a solver's algorithm. See `automom/README.md` |
| `modimg/` (`--mod` of `gmom`, `gcomom` and of the `--prob` mode of `mom`, `comom`, `gmom`, `gcomom`) | Multi-modular mode built from the rational sources | Each of the six solvers compiles its own sources a second time with `-DMODIMAGE -include modimg/zq_shim.h`: `mpq_t` becomes one Montgomery residue mod p (`zpla/`), every `mpq_*` call its Z/p counterpart, so the solver's recursion runs as its image mod p. The solver adds an image entry point (`gcomom_image`, ...) that runs the callback `util/singular.h`/`singular_marg.h` already uses; the image objects are `ld -r` + `objcopy --keep-global-symbol`'d and linked into the solver's own binary (`modimg/mod.mk`, `$(MODOBJS)`), and its `main()` hands over to `<solver>_modmain` when `--mod` is given. Driver `modimg/moddrv.c` (`gdrv.c`, `mdrv.c`): modulus sized from `util/gbound.h` (denominator bound `mden^|n| prod n_r!` for rational multiplicities; marginals bounded by `G(N)`), probe prime then one batch, `-j` = forked worker processes over primes under `--mod` (images keep the solvers' globals, never threaded), CRT and bounded reconstruction, `--adaptive`, `-W` witnesses, `--primebits`; `md_solve` has the fallback callback contract, so singular models go through `sg_solve_tiered`/`sgm_solve_tiered` with every derived model solved by CRT. Solver code must not write an mpq's numerator/denominator directly: use `q_set_zmul_si`/`q_set_zmul_z`/`q_div_si` (`util/util.h`); integer convolutions use `Z_RED`/`z_addmul_red` in images. `gmom --mod` never perturbs (exact tiers instead). Output identical to the rational mode on all non-singular models; all six are in the regression suite. See `modimg/README.md` |

### Shared Libraries

- **`gmpla/`** — GMP linear algebra: dense matrices (`mpq_mat_t`), sparse matrices (`mpq_msp_t`), LU decomposition (`mpq_ludcmp`/`mpq_lubksb`), LinBox interface
- **`zpla/`** — the same API over `Z/p` in machine words (`zp_*`), Montgomery arithmetic, CRT and rational reconstruction
- **`util/`** — Model I/O (`readmodel`), population enumeration (`nextpop`, `popindex`), combinatorics (`nck`),
  the shared b=1 level builder and singularity oracle (`setup1`, `pfqn_recursion_singular`,
  `pfqn_nonsingular_recclass` in `pfqn_sing.{c,h}`), the tiered exact-wrapper driver
  (`safe_tiers.{c,h}`, used by `comom --safe`, `mom --safe`, `gmom --safe` and `mom --prob --safe`); header-only
  `lvtab.h` (replica-level tables of the full MoM basis, `mom_mixed_think`), `singular.h` (tiered exact
  fallback for singular MoM/CoMoM systems, shared by `mom`, `comom` and their `--mod` engines) and
  `gbound.h` (a-priori bounds on G and its denominator that size the modulus of `mom --mod`/`comom --mod` and automom's bit estimate),
  `singular_marg.h` (the same tiers for per-station marginal distributions, interpolating the unnormalized
  marginals; used by `promom` and `procomom`), `binsplit.h` (exact products of a class's population steps by
  binary splitting, shared by `binmom` and `bincomom`), `marglift.h` (marginals from any exact G recursion
  run on `W'` with think times `Z + w L_k`: lifted convolution, per-station driver and output, shared by
  `progmom` and `progcomom`) and `replicas.h` (the copies meaning of `mi` for the
  load-dependent solvers: `qn_replica_mu` folds `mi` copies into one load-dependent station, exactly;
  `qn_expand_replicas` writes one station per copy)

### Core Data Structure (`util/util.h`)

```c
typedef struct {
    int M;           // number of queues
    int R;           // number of classes
    int *N;          // job populations per class
    mpz_t *Z;        // think times (GMP integers)
    mpz_t **L;       // service demands (GMP integers)
    int *mi;         // multiplicity: number of identical copies of the station (see below)
} qnmodel;
```

### Model File Format (`.qn`)

All values must be integers. Rationals are encoded via GMP's `num/den` syntax.

```
R                    # number of job classes
N1 N2 ... NR         # population per class
Z1 Z2 ... ZR         # think times per class
M                    # number of stations
m1 L11 L12 ... L1R   # station 1: multiplicity, demands per class
...
```

**Multiplicity `mi`** means `mi` identical copies of the station, each a single-server queue with the
station's demands (and rates, with a MU section), every job visiting each copy; queue lengths are reported as
the total over the copies. Every solver reads it this way. A queue with `c` servers sharing one line is
written with a MU section, rates `1 2 ... c c c`. `cald` (now `ca --ld`) and the former `comomld` used to read `mi` as `c`
servers (rates `min(n, mi)`), a different model, and disagreed with `ca` by 1% to 80% on models with `mi > 1`;
they now fold the copies into one load-dependent station of rates `c(t-1)/c(t)`, `c` the `mi`-fold convolution
of `1/(mu(1)...mu(t))` (`t/(t+mi-1)` for plain queues) (`util/replicas.h`), and
match `ca` exactly.

**Fractional multiplicities** (`3/2 L1 ... LR`): `mom`, `comom`, `gcomom` and `gmom` accept a positive rational `mi = e`,
the station whose generating function is `(1 - sum_r L_r x_r)^(-e)`, i.e. a load-dependent station with rates
`mu(t) = t/(t+e-1)` (integer `e` is `e` copies). It is the only load-dependent family that keeps the MoM basis:
the population constraints just take the coefficient `e + replicas`. Stored as numerators over a common
denominator (`qnmodel.mden`, `qn_mult()` in `util/util.h`); `readmodel` accepts it only where the program sets
`qn_allow_rational_mi`, so every other solver refuses the file. Singular fractional models use the exact
interpolation tier over Q (`sg_interp_exact`), not the modular engines; `gcomom` splits `e` into a never-removed
base `frac(e)` plus removable copies and skips its convolution fallback for sub-models with a fractional base.
`gmom` (which before took unit multiplicities only) now builds its model tree on copy vectors the same way:
GCEs remove one copy of the last `min(Bmax, #removable)` stations, level `max(1, r - B)`, a child keeping the
station reads the same replica table; unit multiplicities give the original tree. Verified exactly against
`ca --ld` with MU rates `t/(t+e-1)`.

Test models in `models/`: 01_single through 12_expanded (closed), 13-14 and 30-32 load-dependent (30-32 limited, for `--lld`), 16-17 mixed, 25-29 fractional multiplicities.

### Solver CLI Options

All solvers share: `-l` (log NC), `-e` (exact NC num/den), `-g` (NC as double), `-t` (throughputs), `-q` (queue lengths), `-d` (all metrics exact rational).

MoM/CoMoM additionally support: `-p digit` (perturbation), `-s seed` (perturbation seed).

Letters keep one meaning across solvers: `-b` bounds (`mom`, `gmom`), `-P` marginal/state probabilities
(`promom`, `procomom`, `progmom`, `progcomom`, `camarg`), `-q` mean queue lengths, `-W` witness primes (`mom --mod`,
`comom --mod`). Renamed to get there, the old letter now failing with a pointer to the new name: prime bit size
`-b` -> `--primebits` (`mom --mod`, `comom --mod`).
`mom`, `comom`, `gmom`, `promom` and `procomom` also support `-X`/`--no-perturb`: fail on a singular system instead of running the exact fallback (or, for `gmom`, auto-perturbing).

## Build System Details

- Top-level `Makefile` orchestrates builds of all subdirectories sequentially
- Each subdirectory has its own `Makefile` that compiles `.c` files and links against shared `util/` and `gmpla/` objects
- `mom/` links with `g++` (for LinBox C++ integration); all others use `gcc`
- `mom/` also links `mmengine.o`, built by its Makefile from `mommod/` objects (`make -C ../mommod <objs>`) plus `zpla.o` via `ld -r` and `objcopy --keep-global-symbol` (only the `mommod/mmengine.h` API stays global, since both solvers define `setupls`, `blocksolve`, `mdecrease`, ...); plain C, no extra C++ compile
- `comom/` likewise links `ccengine.o` from `comommod/` objects (`engine.o globals.o image.o setupls.o combs.o btf_*.o`) plus `zpla.o`, keeping only the `comommod/ccengine.h` API global (both solvers define `setupls`, `hash`, `btf_*`, `qnm`, ...), and links with `-fopenmp` for the engine's threads
- Compiler flags: `-g -Wall -O4` plus GMP/MPFR include/link paths
- Dependencies can live in `deps/local/` (manual build) or system paths

## Commit Convention

Use conventional commits: `feat:`, `fix:`, `chore:`, etc.

## Development-only solvers

`oimom` (MoM with order-independent stations, `.qnoi` format) and `oica` (its exact OI convolution oracle) live on the `oi-dev` branch only, the same way: `oi-dev` follows `dev` by merging `dev` into it, and the commit that removed them from `dev` is recorded there as merged (`git merge -s ours`).
