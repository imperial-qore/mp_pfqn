# Multiprecision Product-Form Queueing Networks Solvers

The mp_pfqn library offers fast C solvers for product-form queueing networks using the GNU Multiple Precision Arithmetic Library (GMP). Exact arithmetic in GMP allows to compute normalizing constants for the equilibrium state probabilities on large closed multiclass models. 

- Closed network solvers:
  - Convolution Algorithm (CA) [2]
  - Recursion by Chain Algorithm (RECAL) [3]
  - Method of Moments (MoM) [4]
  - Class-Oriented Method of Moments (CoMoM) [5]
  - Generalized Method of Moments (gmom, divide-and-conquer, b=1) [9]
  - CoMoM with exact hybrid MVA/CoMoM fallback for singular models [5]
- Load-dependent solvers:
  - Convolution with load-dependent stations (`ca --ld`, automatic on a model with a MU section; formerly `cald`, GLD) [6]
  - Limited load-dependent stations on the fixed-rate solvers (`mom`, `comom`, `gmom`, `gcomom --lld`):
    the load-dependent normalizing constant as a short sum of fixed-rate ones [11]

Mixed open/closed networks (a `LAMBDA` section) are not supported: the MVA solvers that handled them
(`mva`, `mvamx`, `mvaldmx`, `lcfsmva`) were removed.

## Quick Start
Run the following commands from the project root folder:
```bash
# Install all dependencies automatically (requires sudo)
sudo make install-deps

# Build the project
source ./setup-env.sh
make

# Run a solver
./bin/ca models/02_bottleneck_study.qn
./bin/recal models/02_bottleneck_study.qn
./bin/mom models/02_bottleneck_study.qn
./bin/comom models/02_bottleneck_study.qn
```
If you wish to recompile after changes, run 
```
make clean
make
```

## Usage

### Model File Format

Models are specified in `.qn` text files with the following format:

```
R                   # Number of job classes
N1 N2 ... NR        # Population per class
Z1 Z2 ... ZR        # Think times per class
M                   # Number of queueing stations
m1 L11 L12 ... L1R  # Queue 1: multiplicity, demands at station 1 per class
m2 L21 L22 ... L2R  # Queue 2: multiplicity, demands at station 2 per class
...
mM LM1 LM2 ... LMR  # Queue M: multiplicity, demands at station M per class
```
The multiplicity mi is the number of identical copies of station i: mi single-server queues, each with the demands Li1..LiR, every job visiting each of them; the queue lengths reported for the station are totals over its copies. All solvers read mi this way. A station with c servers sharing one waiting line is written with a MU section instead, rates `1 2 ... c c c`.

The demand Lir=Sir*Vir is the product of the mean service time Sir and mean number of visits Vir, both for class-r jobs at station i.

Optional keyword sections can follow the station lines:
```
LAMBDA               # Open-class arrival rates (use N=-1 for open classes)
l1 l2 ... lR         # Arrival rates per class (rational values allowed)
MU                   # Load-dependent service rates
mu_11 mu_12 ... mu_1Nt   # Station 1: rates for 1..Nt jobs
...
mu_M1 mu_M2 ... mu_MNt   # Station M: rates for 1..Nt jobs
```

*IMPORTANT*: All values must be passed as integers or rationals (e.g., `1/10`).

Examples are available under the models/ folder.

### Running Solvers

```bash
# Generate a random model
./bin/rndmodel M R N seed > model.qn
# Where: M = number of queues, R = number of classes, 
#        N = total population, seed = random seed

# Run different solvers (closed networks)
./bin/ca model.qn       # Convolution Algorithm
./bin/recal model.qn    # Recursion by Chain Algorithm
./bin/mom model.qn      # Method of Moments
./bin/mom --mod model.qn # Multi-modular Method of Moments (Z/p images, CRT, OpenMP -j)
./bin/comom model.qn    # Class-Oriented Method of Moments
./bin/comom --mod model.qn # Multi-modular Class-Oriented Method of Moments
./bin/gmom model.qn     # Generalized (divide-and-conquer) Method of Moments
./bin/comom --safe model.qn # CoMoM, exact even on singular (degenerate) models

# Load-dependent solvers (closed networks with MU section)
./bin/ca model.qn       # a MU model: convolution with load-dependent stations (ca --ld forces it)
./bin/gcomom --lld model.qn # Limited load-dependent stations as a sum of fixed-rate models (also mom, comom, gmom)
```

### Solver Options

All solvers support various command-line options to control their output format and behavior.

#### Common Solver Options

```bash
./bin/ca [options] models/02_bottleneck_study.qn
```

| Option | Long Form | Description |
|--------|-----------|-------------|
| `-l` | `--log` | Print only log of normalizing constant as double |
| `-e` | `--ex` | Print exact normalizing constant numerator and denominator |
| `-g` | `--nc` | Print normalizing constant as double |
| `-t` | `--tput` | Print only throughputs, one per row |
| `-q` | `--qlen` | Print only queue lengths, one per row |
| `-d` | `--exact` | Print all performance metrics in full exact precision (integer or rational) |
| `-h` | `--help` | Print help message |


#### CA Solver Options

```bash
./bin/ca [options] models/02_bottleneck_study.qn
```

CA takes the options in the table above.


#### RECAL Solver Options

```bash
./bin/recal [options] models/02_bottleneck_study.qn
```

RECAL supports the same command-line options as CA (see table above).


#### MoM Solver Options

```bash
./bin/mom [options] models/02_bottleneck_study.qn
```

| Option | Long Form | Description |
|--------|-----------|-------------|
| `-l` | `--log` | Print only log of normalizing constant as double |
| `-e` | `--ex` | Print exact normalizing constant numerator and denominator |
| `-g` | `--nc` | Print normalizing constant as double |
| `-t` | `--tput` | Print only throughputs, one per row |
| `-q` | `--qlen` | Print only queue lengths, one per row |
| `-d` | `--exact` | Print all performance metrics in full exact precision (integer or rational) |
| `-p digit` | | Apply perturbation at the specified digit (e.g., `-p 5`) |
| `-s seed` | `--seed` | Random seed for perturbation (default: 23000) |
| `-j n` | | Threads for the modular interpolation of singular models (default 1) |
| `--linbox` | | Use the LinBox Dixon p-adic lifting solver |
| `-h` | `--help` | Print help message |

When the MoM system is singular, `mom` solves the model exactly through other class orders, merged identical stations, merged proportional classes, or interpolation of the exact limit of a perturbation, the last on `mommod`'s modular engine; the route is noted on stderr. See `mommod/README.md`, **Singular models**.

#### CoMoM Solver Options

```bash
./bin/comom [options] models/02_bottleneck_study.qn
```

CoMoM supports the same command-line options as MoM (see table above), except `-j` and `--linbox`. The Class-Oriented Method of Moments provides an efficient algorithm specifically designed for multiclass models with large population sizes.

#### Multi-modular mode (`--mod`)

```bash
./bin/mom   --mod [ -e | -g | -l | -t | -q ] [-j n] [--primebits bits] [-B] [-W n] models/08_multiclass.qn
./bin/comom --mod [ -e | -g | -l | -t | -q | -d ] [-j n] [--primebits bits] [-B] [-W n] models/08_multiclass.qn
```

`mom --mod` and `comom --mod` replay the MoM and CoMoM recursions in `Z/p` for many word-size primes and recover the exact rationals by CRT, with `-j` primes solved concurrently (the engines in `mommod/` and `comommod/`). Both solve singular models through the shared tiered fallback. See `mommod/README.md` and `comommod/README.md`. `gmom`, `gcomom`, `promom`, `procomom`, `progmom` and `progcomom` take `--mod` too, built from their own sources (`modimg/README.md`).

#### gmom Solver Options

```bash
./bin/gmom [ -e | -g | -l | -t | -q | --validate ] models/02_bottleneck.qn
```

`gmom` implements the generalized (divide-and-conquer, b=1) Method of Moments. It supports the same options as MoM, plus `--validate` to check the whole moment basis against exact convolution. It requires at least two classes and closed, distinct single-server stations. See `gmom/README.md`.

#### --safe (always exact): mom, comom, gmom, promom

```bash
./bin/comom --safe [ -e | -g | -l | -t | -q ] models/08_multiclass.qn
```

`comom --safe` returns the exact `G(N)`, `X` and `Q` also for degenerate models whose CoMoM coefficient matrix is singular, where `bin/comom` errors out. It applies the hybrid MVA/CoMoM of [5], Appendix A, as a tiered exact orchestrator. See `comom/SAFE.md`. `mom --safe`, `gmom --safe` and `mom --prob --safe` (Tier 3 `camarg`) do the same on their own bases; see `mom/SAFE.md`, `comom/SAFE.md`, `gmom/SAFE.md` and `promom/SAFE.md`.

`mom --lld`, `comom --lld`, `gmom --lld` and `gcomom --lld` solve closed models with limited load-dependent stations (a MU section whose rates of station k stay constant from `s_k` jobs on, e.g. a multi-server queue) exactly on the fixed-rate solver: by Theorem 3 of [11], `H(N) = sum_{|d| <= V} G_sigma(N-d) E(d)`, `G_sigma` the fixed-rate model with demands `L_kr / mu_k(s_k)` and `E(d)` a small load-dependent constant over `d < s`, `V = sum_k mi_k (s_k - 1)`. One fixed-rate solve per population `N-d`; `X` from the same solves and `Q` from the derivative of the sum, each term again a fixed-rate constant (`util/lld.h`). It pays off when the limits are small: on `models/32_lld_replicas.qn` raised to 25 jobs per class, `ca --ld` takes 127 s and `gcomom --lld` 0.35 s, the same output. When the limits cover the population (`V >= N`) every population is solved and `ca --ld` is faster. `--lld --mod` solves each piece by the solver's multi-modular engine instead (CRT per piece, the singular fallback interpolating per prime), with the engine's options (`--primebits`, `-W`, `--adaptive`, `--stats`, ...); it is the fast route for `gmom` on degenerate models.

#### Examples

```bash
# Get only throughputs
./bin/mom -t models/02_bottleneck_study.qn

# Get only queue lengths  
./bin/mom -q models/02_bottleneck_study.qn

# Get exact normalizing constant (numerator and denominator)
./bin/mom -e models/02_bottleneck_study.qn

# Get all performance metrics in exact rational form
./bin/mom -d models/02_bottleneck_study.qn

# Apply perturbation for approximate solution (MoM/CoMoM)
./bin/mom -p 5 models/02_bottleneck_study.qn
./bin/comom -p 5 models/02_bottleneck_study.qn

# Apply perturbation with specific random seed (MoM/CoMoM)
./bin/mom -p 5 -s 12345 models/02_bottleneck_study.qn
./bin/comom -p 5 -s 12345 models/02_bottleneck_study.qn
```
**Notes**: 
- The `-d`/`--exact` option is available in all solvers and prints performance metrics (throughputs, queue lengths, normalizing constants) in full exact precision as rational numbers (e.g., `1/3` instead of `0.333333`). This is useful for verification and when exact values are required.
- `mom`, `comom` and their `--mod` modes solve models with a singular MoM/CoMoM system exactly, through other class orders, merged stations or classes, or interpolation of the exact limit of a perturbation (`util/singular.h`); the route is noted on stderr. The perturbation option (`-p`) remains available in the MoM and CoMoM solvers for an approximate solution. It introduces small randomized numerical perturbations to enable approximate solutions. When perturbation is applied, model parameters are displayed as original integer values with separate perturbation annotations (e.g., `50 eps=1.0e-05`). The `-s` option allows you to specify a random seed for reproducible perturbations.

## References

[1]: Reiser & Lavenberg (1980), *Mean-Value Analysis of Closed Multichain Queuing Networks,* Journal of the ACM 27(2).

[2]: Reiser, M. and Kobayashi, H. (1974), *Queuing Networks with Multiple Closed Chains: Theory and Computational Algorithms,* IBM Research Report RC-4919, July, 1974.

[3]: Conway, A. E. and Georganas, N. D. (1986), *RECAL—a new efficient algorithm for the exact analysis of multiple-chain closed queuing networks,* J. ACM 33, 4 (Oct. 1986), 768–791.

[4]: Casale (2006), *An efficient algorithm for the exact analysis of multiclass queueing networks with large population sizes,* Proc. of ACM SIGMETRICS 2006.

[5]: Casale, G. (2009), *CoMoM: Efficient Class-Oriented Evaluation of Multiclass Performance Models,* IEEE Trans. Softw. Eng. 35, 2 (March 2009), 162–177.

[10]: Casale, G., Gao, Y., Niu, Z., and Zhu, L. (2024), *LN: A Flexible Algorithmic Framework for Layered Queueing Network Analysis,* ACM Trans. Model. Comput. Simul. 34, 3 (July 2024), Article 17.

[11]: Casale, G., Harrison, P. G., and Ong, W. H. (2021), *Facilitating Load-Dependent Queueing Analysis Through Factorization,* Performance Evaluation (IFIP Performance 2021).

## License

This software is provided as-is for academic and research purposes and released as BSD-3.
