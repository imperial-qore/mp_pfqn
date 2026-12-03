# comom --safe - CoMoM that always returns an exact answer

`bin/comom` errors out on degenerate models whose coefficient matrix is
singular (equal-loading / demand relations). `comom --safe` returns the
exact `G(N)`, `X`, `Q` for those models too, using the hybrid MVA/CoMoM
idea of Casale, "CoMoM" (IEEE TSE 2009), Appendix A: when CoMoM is
singular, interleave convolution so the degenerate directions are handled
by an MVA/convolution-style recursion.

```bash
source ./setup-env.sh
make -C comom          # builds bin/comom, --safe included
./bin/comom --safe models/08_multiclass.qn -e
```

Options are those of `comom`: `-e` (exact `G` num/den), `-g`, `-l`, `-t`,
`-q`, `-d`, or none for the full report. At most one may be given (comom
prints only one, so several would be misread when un-permuting).

## Tiers

`comom --safe` orchestrates the exact solvers already in the tree; every
tier is exact, so the result is always the exact answer.  The tier driver
is shared with `bin/mom --safe` and lives in `util/safe_tiers.{c,h}`.

| tier | method | handles |
|---|---|---|
| 1 | plain CoMoM (`bin/comom -X`) | non-singular models |
| 2 | CoMoM with a different recursion class (O(R) search) | singularities that depend only on which class is processed last |
| 3 | exact convolution (`bin/ca`) | genuine loading degeneracies no class order removes |

- **Tier 2** is the cheap case of the appendix: a singularity removed by
  processing a non-degenerate class last. Since the recursion class's
  loadings do not enter the coefficient matrix, only the choice of last
  class matters, so comom --safe tries each class as the recursion class --
  O(R) orders, not O(R!). Each is probed with the fast `comom -e -X` path
  (which errors instantly on a singular system; `-X` skips comom's own
  exact fallback of `util/singular.h`, so the tiers here decide, as
  `mom --safe` does with `mom -X`); only the winning order is solved with the
  requested flag. `G(N)` is invariant to
  class order, so `-e`/`-g`/`-l` need no remapping; `-t`, `-q`, `-d` and
  the default report are mapped back to the original class order (in the
  report, the `X[r]` lines, the `Q[k]` values and the model echo; only the
  transient progress lines still show the permuted populations).
- **Tier 3** is the fully-peeled limit of the appendix's MVA-like
  recursion: every degenerate class swept by convolution. Always exact.

## Validation

Bit-for-bit against the reference solver on every closed model in
`models/` (comom --safe == `comom` when non-singular, == `ca` when
singular):

```
non-singular (Tier 1):  01 02 03 04 09 13 lcfs_2class lcfs_3class
recursion-class (Tier 2): 08_multiclass
genuine degeneracy (Tier 3): 05 07 test_singular test_singular2..5
```

Open/mixed models (`LAMBDA` or `N_r<0`) are out of CoMoM's domain and are
reported with exit status 1, not mis-solved by falling to convolution.
comom refuses load-dependent models (`MU`) itself, so Tier 1 never accepts
an answer that ignored `MU`; the class search is skipped and they go to
`ca`, which handles load-dependent stations exactly.

## Relation to the appendix, and what is left

This is the exact-but-tiered realisation. The appendix's efficiency
refinement is to peel only the **minimal** set of degenerate classes by
convolution while keeping CoMoM for the rest (reduce the basis by the `d`
linearly dependent constants, add recursion directions `R'`, recover the
dropped constants from `Lambda'(N-1_r)`), rather than falling all the way
back to convolution in Tier 3. That minimal-peel version is a further
optimisation over this one; it requires modifying comom's BTF recursion to
carry a reduced basis and multiple recursion directions, and is left as
future work. The tiered version here already guarantees the exact answer
on every model.
