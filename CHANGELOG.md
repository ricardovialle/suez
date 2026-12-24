# Changelog

## Fix: local-ancestry terms that are not estimable (rare ancestries)

- Which terms of a SNP's models are estimable is now decided from the rank of its whole design (1, C, LA_a, G_a,
  LA_a x C, G_a x C; `suez_la_rank`, src/lmm.cpp), at 1 - R^2 < 1e-8 by orthogonalisation, not one term x condition column
  at a time. With few carriers of an ancestry its columns are jointly collinear; whether the fit noticed depended on
  rounding, so `p_interact_<anc>` was NA or a value by chance, and the df of `p_interact` were too large (conservative
  p-values: null lambda 0.25-0.48 at such pairs, now 0.99). Present since local-ancestry mode was added.
- An ancestry whose genotype x condition terms are not all estimable has NA `beta_interact_*`, `se_interact_*`,
  `p_interact_*` and `beta_curve_*`; `df_interact`, `p_interact` and `p_interact_het` count the estimable terms only. The
  same gap existed, more rarely, with a linear condition and in the main model (e.g. every carrier homozygous for the
  ancestry and heterozygous for the allele): `beta_*`, `se_*`, `p_*` are then NA and `df_geno`, `df_het` smaller.
- The covariates are not part of the check: same df and NAs with `project_covariates` TRUE or FALSE. Pairs with a
  full-rank design are unchanged. Cost (4 ancestries, 900 samples): 0.01-0.04 ms per SNP,
  up to ~0.5 ms at SNPs that need the exact step with ns(3).

## Condition and covariates projected out by default (ML -> REML with respect to them)

- `map_interaction_qtl(project_covariates = TRUE)`, the new default in standard and local-ancestry mode: the null design
  X0 (condition terms and `covariates`) is removed once, by working on the contrasts orthogonal to the intercept and
  X0, so the per-SNP fits have no covariate columns. **Results change slightly**: the variance components are REML
  with respect to X0 instead of maximum likelihood, which underestimates them when there are many covariates. The
  kernel share h and sigma2 (and so SEs of `beta_geno`, which had no residual-df scaling) go up; p-values move where h
  does, and are the same for ordinary regression. Log-likelihoods are on fewer contrasts: only their differences
  compare with earlier versions. The residual df of the F reference are unchanged. A tested term in the span of X0 is
  an absent term (p_geno 1, effect NA; in local-ancestry mode it leaves the df).
- `project_covariates = FALSE` reproduces 661ccda exactly (identical() outputs).
- New exported `kernel_eigen(K, X0, curve_cols)`: the projected eigenbasis, for pipelines that call
  `suez_fit_gene` / `la_gene` themselves (with a zero-column `UX0`). `la_gene` has new last arguments `eig` and `y`,
  needed only for `curve_at` with a projected basis: `mu_curve_*` then come from the GLS effects of the condition
  terms recovered from that basis. The default kernel keeps its sparse basis (only the few directions that hold X0
  are rotated).
- Null simulation (401 samples, 92 covariates, 4 ancestries, GRM, 3000 tests): lambda of `p_geno` 1.02 (was 1.07),
  `p_interact` 0.99 (was 1.03).
- Time per SNP (Apple silicon, 1 core, setup included): 401 samples, 92 covariates, GRM: 4.39 -> 0.60 ms with local
  ancestry, 0.72 -> 0.045 ms without; 1000 samples, default kernel: 0.030 ms with no covariates (unchanged),
  0.26 -> 0.046 ms with 60; 1000 samples, GRM, 10 covariates: 0.19 -> 0.15 ms.
- tests/projection_checks.R: every model, effect, SE and curve against an independent REML reference.

## suez_fit_gene: G x C effects without refits (documentation and test)

- The interaction model's G x C effects and SEs were already returned by `suez_fit_gene` when its last argument (`cov`)
  is TRUE, as `gx`: columns 1..k1 (k1 = 1 + ncol(C)) are the per-allele effects of G and G x C_1..C_q, the next k1^2
  their covariance (column-major), NA for a column left out at that SNP. With one C column, b_gi = `gx[, 2]` and its
  SE = `sqrt(gx[, 6])`. No change to the fits. tests/model_checks.R compares them with per-SNP refits.

## Fix: likelihood-ratio p-values use an F reference (calibrated at small n)

- `p_geno` and `p_interact`, and in local-ancestry mode `p_geno`, `p_het`, `p_interact` and `p_interact_het`, refer
  the ML likelihood ratio to F = (exp(LR / n) - 1) (n - p) / df on (df, n - p) df (`lrt_p`, R/lmm.R), n the number of
  contrasts and p the fixed effects of the larger model, instead of chi-square(df). The ML statistic is about
  n / (n - p) times too large under the null: PARDoS (574 donors, about 40 covariates, chr22 with age permuted) gave
  the same inflation under the null as in the observed scan, lambda 1.13 (4 ancestries x age) and 1.29 (x ns(age, 3)),
  and false gene-level hits. In a null simulation like it (n = 574, 28 covariates, 4 ancestries) lambda of
  p_interact goes from 1.15-1.18 to 0.96-0.98 (linear condition) and from 1.52-1.53 to 1.01-1.02 (ns(age, 3)).
  Likelihoods, Wald columns and the bootstrap draws are unchanged; p-values at large n barely move.
- tests/model_checks.R: with one sample per individual and the default kernel, `p_geno` and `p_interact` equal
  lm()'s nested F tests. tests/local_ancestry_checks.R: the null calibration band is now 0.8-1.2, for p_geno too.

## Fix: local-ancestry interaction tests with a spline condition (or any condition)

- `la_gene` leaves out, per SNP, every term x condition column (LA_a x C_j, G_a x C_j, G_sum x C_j) in the span of
  1, C, the term and its earlier x C columns (1 - R^2 < 1e-8). An ancestry carried by one or two individuals made
  LA_a x C_j a copy of LA_a; the C++ fit relied on its pivot tolerance (1e-14) to drop it, which rounding in the
  moments / rotation chunks exceeded in some SNP blocks, and the interaction likelihood was lost (PARDoS chr22, one
  EAS haplotype in 574 donors: l_interact 1090 vs 138 exact, joint p_interact = 0 at SNPs without effect, depending
  on the SNP's position in the gene's window). The LRT df now counts only the estimable G x C terms, and the joint
  per-ancestry test and curve of an ancestry with a left-out G x C column are NA. The genotype (M0 / M1) tests
  are unchanged.
- `la_gene` with a single cis SNP and a condition basis no longer fails (curve scale matrix shape).
- tests/local_ancestry_checks.R: regression check of both, and a null calibration check (LA + ns(age, 3)).

## Unreleased (round 12: structured default kernel, faster engine, lower memory)

Step 2 vs round 11, 1 core, median of 3 serial interleaved runs (every run faster): 1.12-2.5x on N <= 1000 and GRM
kernels (R_real-like GRM + covariates + missing data 1.6x, 30 covariates 2.3x), 5x at N = 2000 and 25x at N = 4000
with the default kernel; peak RAM -3..-78% (bench/results/r12_final_summary.tsv, bench/EXPERIMENT_LOG.md round 12).
- Explicit kernels (`sample_kernel`): genes run in position-sorted blocks and each SNP's standardized genotype and
  interaction columns are rotated once per block (on all cores) instead of once per gene whose cis window holds it
  (cis windows overlap ~4x at 100 kb and ~26x at 1 Mb on R_real). `options(suez.rotate_once = "auto")` (default)
  uses it when it avoids >= 2 GFLOP of rotation per doMC worker (its setup is serial: M_eqtl, 200 samples, 8 cores
  was 5% slower with it); `TRUE` / `FALSE` force it. Block memory: `options(suez.rotate_mem)` (default 2e9 bytes),
  a hard limit in auto mode; with several doMC workers a block needs >= 16 genes per worker (each block is one
  round of the workers), or rotate-once is not used. The work saved is counted over the blocks actually formed: when
  the cap is below one gene's window (N = 1,000 and +-1 Mb windows at a 5e7 cap) each block holds one gene, saves
  nothing, and auto mode keeps the per-gene path. Imputation and sample columns are built per 256-SNP chunk in
  C++, and the rotation's per-thread scratch is held 240 contrasts at a time (results bit-identical).
  1 core: 1.18-1.27x on XL_grm / R_real. Human-cohort shape (bench REAL: 500 x 2, GRM, +-1 Mb windows, ~10x
  overlap), Linux: 1 core 313 -> 160 s, 8 cores 83 -> 45 s at 2e9 vs 5e7, peak memory ~0.65 -> 2.1-2.4 GB. Data log-likelihoods within 4.5e-13, beta within
  3.5e-8 (relative to max(|beta|, se)); same output order; works under doMC and doParallel. Not used for the
  default kernel, local ancestry, Tabix genotypes or `permute`.
- Missing genotypes are set to the SNP's mean count over its calls (mean dosage, as tensorQTL, FastQTL / QTLtools
  and GEMMA) instead of a per-gene SVD reconstruction rounded to 0/1/2. **Results change on data with missing
  calls.** On R_real with 2% of the observed calls masked, the SVD matched the true call 62% of the time against
  61% for the rounded mean, and its RMSE (0.64) was worse than the mean dosage's (0.58): with 95% of the variance
  kept it is nearly full rank. Imputed values no longer depend on the gene, and the per-window Gram matrix,
  eigen-decomposition and reconstruction (45% of R_real's run time on reference BLAS) are gone. `easy_impute`
  removed (internal).
- GRM-like kernels: the per-SNP weights over h use K skeleton eigenvalues (interpolative decomposition, exact to
  1e-13 at every h) instead of one row per eigenvalue (K = 16-27 vs 199-999 rows). 1 core: R_real 1.88x,
  L_grm / M_grm 1.33x, XL_grm 1.15x; data log-likelihoods within 3e-12, default kernels bit-identical.
- Default kernel (`sample_kernel = NULL`, same-individual Z Z'): its contrast eigenbasis is built analytically
  (sparse Haar-like basis, exact eigenvalues) instead of an O(N^3) eigen-decomposition, and U'G uses it sparsely.
  Data fits equal to 1.2e-10; **bootstrap draws for a given seed change** (different basis inside tied eigenvalues;
  same distribution, checked by KS tests over several seeds).
- Fitting engine: Newton steps on fewer, vectorised products, the covariate block solved once per SNP block and
  grid point and shared by all models and the bootstrap grid, bootstrap reuse of y-free moments. Log-likelihoods
  within 1.7e-10 of round 11; boundary optima (h = 0 / 1) still evaluated exactly.
- Memory: genotypes standardised and rotated per 256-column chunk (one 4000-SNP gene at N = 2000: 809 -> 371 MB);
  explicit kernels decomposed in place in one `.Call` (K + KH + U instead of ~7 N x N copies, arithmetic as R's under
  any BLAS); dplyr / readr no longer loaded by step 2.
- `options(suez.threads = n)` (or `SUEZ_THREADS`): opt-in threads over each gene's SNP blocks, identical results at
  any thread count; ~1/4 of the RAM of the same number of forked workers at 50-75% of their speed. Default 1.
- An exactly collinear SNP can get a finite estimate where round 11 gave NA (both are within rounding of the
  degenerate case: round 11 flips the same way under a 2e-15 perturbation of y).
- `src/Makevars`: links `$(LAPACK_LIBS) $(BLAS_LIBS)` (no `$(FLIBS)`, so source installs work without gfortran).
- Documentation: README section comparing suez with standard eQTL pipelines (advantages and limitations of
  each), covariates and `suez.threads` documented, schematic and package description updated.
- Fix: with a single condition (eQTL-only mode) and no covariates, step 2 crashed on x86 (SIGFPE; forked workers
  returned no rows) for genes with more than ~50-80 cis-SNPs: `grid_values` multiplied a 0 x 0 triangular block,
  and Eigen's blocked product divided by the zero depth (Apple silicon does not trap it). Regression test in
  `tests/model_checks.R` (one condition, repeated and single samples, GRM and default kernels, 100-SNP gene).
- Benchmark against tensorQTL 1.0.10 (CPU and GPU) on the same simulated data: `bench/tensorqtl/`, report
  `doc/suez_vs_tensorqtl.html`, linked from the README.
- Varying-coefficient (smooth) condition effects: `anno$condition` may be a numeric basis matrix, e.g.
  `splines::ns(age, df = 3)`. The condition trajectory mu(age) and the genotype effect beta(age) are then both
  smooth in age, and `p_interact` is the joint LRT of all genotype x basis terms (`df_interact` = number of
  columns). A one-column matrix gives the same results as the numeric vector. Test in `tests/model_checks.R`.
- `curve_at` argument: returns the fitted curves at chosen condition values, `beta_curve_*` / `se_beta_curve_*`
  (genotype effect beta(condition), interaction model) and `mu_curve_*` / `se_mu_curve_*` (expression trajectory
  of the no-genotype model), with GLS SEs from the full covariance of the terms (the engine now returns it on
  request). Checked against an independent GLS fit in `tests/model_checks.R`.
- Local-ancestry mode with several condition columns: per-ancestry `p_interact_*` is now reported as a joint Wald F
  test (it was only reported for one column), and `curve_at` gives per-ancestry `beta_curve_<ancestry>_*` and
  `mu_curve_*`. Checks in `tests/local_ancestry_checks.R` (spline condition, exact likelihoods; curves equal the
  one-column Wald terms; mu equal to standard mode's).
- Documentation site in `doc/`: `index.html` (overview), `usage.html` (every study design, inference and scaling,
  with code), `performance.html` (suez vs tensorQTL speed, calibration and power; speed-up since 0.4) and
  `age_varying_eqtl.html` (spline vs linear age x genotype models, simulated by `bench/age_varying/sim_age.R`).
  Built by `python3 doc/src/build.py` from page fragments, benchmark result files and `doc/src/examples.R`, whose
  examples all run (`Rscript doc/src/examples.R`). Each usage scenario has figures of what is measured and what
  suez reports (expression by genotype and condition, regional p-values, fitted curves, kernels, per-ancestry effects,
  gene-level calls, QQ plots), drawn from the examples' own results (`Rscript doc/src/usage_data.R`).

## Round 11: BLAS/LAPACK and large-N review

- `kernel_contrast_eigen` picks its eigen solver from the BLAS/LAPACK R links to (`options(suez.eigen_solver =
  "auto" | "eigen" | "lapack")`): 0.5 always used Eigen's solver, measured only against R's reference LAPACK
  (where it is 2x faster). With OpenBLAS, LAPACK is 4.4x faster at N = 2000 and 6.6x at N = 5000 (one thread;
  38 -> 6 s). Data fits identical; **bootstrap draws for a given seed change** where LAPACK is now used.
- `suez_fit_gene` / `suez_fit_models` rotate all SNPs of a gene at once (256-column chunks) instead of per
  moment block: at large N the blocks are 16 SNPs wide and each re-read the N x N-1 eigenvector matrix (200 MB at
  N = 5000), which made 0.5 slower than 0.3 there. Same results to rounding (<= 3e-11).
- Non-finite genotype or term values are refused in C++ (they broke `std::sort`'s ordering: undefined
  behaviour, a possible crash with GCC's libstdc++). `map_interaction_qtl` already imputes; direct callers of
  `suez_fit_gene` (e.g. eqtl_smk) are protected now.
- `bench/linux/run_checks.sh`: build + tests (also with libstdc++ assertions) + eigen and fit timings vs 0.3/0.5.

## 0.5

Performance: step 2 is 1.9-7.4x faster on one core and uses 22-41% less peak RAM; step 1 is 1.6-2.0x faster
with 11-32% less RAM. Same models, grid, peak refinement and Newton steps; log-likelihoods, p-values,
effect sizes and SEs agree with 0.4 to 1e-9 or better (18 benchmark datasets, `bench/`). Two documented
differences: the parametric bootstrap draws for a given seed differ (same distribution), and step 1 converges
along a slightly different path (~1e-4 relative in `cov_suez`).

#### `map_interaction_qtl` (step 2)

- The profile likelihood is evaluated from moments of contrasts grouped by kernel eigenvalue: tied non-null
  eigenvalues (within 1e-12 relative) share a weight; the null eigenvalues are kept exact by a Taylor
  expansion in their rounding-level deviation, checked at every h, with a per-contrast fallback. The grid over
  h is one matrix product for all grid points and SNPs; Newton uses the same moments and switches to direct
  residuals where they would cancel. SNPs are processed in blocks of ~4 MB of moments (memory does not grow
  with covariates x SNPs), and repeated sample rows are rotated once. Local-ancestry models use the same
  engine (~5x faster).
- `kernel_contrast_eigen`: the contrast basis is applied as a Householder reflection (O(N^2) instead of dense
  O(N^3) products) and the eigen-decomposition uses Eigen's symmetric solver: 23 -> 2.5 s at N = 2000. Inside
  tied eigenvalues the basis differs from `eigen()`'s, so **bootstrap draws (`l_boot_*`) for a given
  `set.seed()` differ from 0.4**; their distribution is the same (KS tests on 17 datasets) and results remain
  identical across numbers of cores.
- Wald estimates (`beta_*`, `se_*`) are computed on the identified columns: a design column that is a
  combination of the others (1 - R^2 < 1e-14, e.g. local-ancestry counts when an ancestry is absent at the
  locus) is dropped and its estimate is NA. 0.4 inverted the singular matrix (NaN SEs for identified terms).
- `easy_impute` reconstructs missing genotypes from the eigen-decomposition of the smaller Gram matrix (2.2x
  faster, identical imputed genotypes).
- `U` is passed to C++ without a copy per gene; the default kernel is built as Z Z' and freed after the
  eigen-decomposition; `quantile_normalize` works row by row (input + 1 copy instead of ~6).

#### `learn_covariance` (step 1)

- The Stan model sums the fixed components as one matrix-vector product and the latent factors as one
  `tcrossprod`: fewer autodiff nodes, 32-60% less peak RAM at N = 400-1000 and 1.6-2.0x faster. Same
  objective; the optimiser path differs (`cov_suez` ~1e-4 relative, step-2 -log10 p within 0.003).

#### Package

- rstan is no longer attached at load time (`learn_covariance` calls `rstan::optimizing`): `library(suez)`
  takes ~130 MB less RAM and ~0.6 s less, and each forked worker ~70 MB less.

#### Tests and benchmarks

- New tests: likelihoods invariant to the kernel scale (x1e6, x1e-6), and an absent third ancestry gives the
  two-ancestry estimates.
- `bench/`: simulated workloads, benchmark harness, specialist prototypes, experiment log and results
  (`bench/REPORT.md`).

## 0.4

Local-ancestry (Tractor-style) eQTL and response-eQTL mapping for admixed samples.

#### `map_interaction_qtl` (step 2)

- **`local_ancestry`**: per-ancestry ALT dosages and haplotype counts (Tractor's `extract_tracts.py`
  output, read with the new `read_tractor()`) replace `genotype`. Each SNP is fitted with the models of
  Tractor (Atkinson et al. 2021) inside the suez mixed model: local ancestry plus one genotype term per
  ancestry, and their interactions with the condition. New tests: any ancestry-specific eQTL (`p_geno`, k
  df), eQTL effects differ between ancestries (`p_het`), any ancestry-specific response (`p_interact`, with
  local ancestry x condition in the null), responses differ (`p_interact_het`), and per-ancestry Wald
  estimates (`beta_<anc>`, `p_<anc>`, `beta_interact_<anc>`, ...). Works for any number of ancestries;
  an ancestry with fewer than 5 copies of either allele at a SNP is dropped for that SNP. Bootstrap under the
  no-response model.
- With one sample per individual and the default kernel, the per-ancestry betas, SEs and p-values equal
  Tractor's `run_tractor.R` linear model (Wald SEs on the residual degrees of freedom with a t reference),
  also on the Tractor tutorial data (61 ASW individuals, chr22, four linear phenotypes).
- **`covariates`**: fixed covariates (e.g. global ancestry, PCs, age, sex) added to every model, in both
  modes.
- A `condition` with a single value maps eQTLs without interaction tests (it was an error for a factor).
- `src/lmm.cpp`: a general fitter for any set of per-SNP terms (`suez_fit_models`), using the same
  batched grid and Newton search.

#### Tests and documentation

- `tests/local_ancestry_checks.R`: every local-ancestry likelihood against the exact profile-likelihood
  reference, equality with Tractor's linear model, three ancestries, dropped rare ancestries and
  `read_tractor()`.
- README: local-ancestry section (inputs, models, output columns, recommendations) and an updated
  schematic.
- Vignette section 8: local-ancestry mapping on a simulated admixed cohort (`inst/extdata/admixed`, Tractor
  file format, generated by `data-raw/make_example_data.R`).
- Simulations behind the recommendations (300 admixed individuals, 2 conditions, sibling pairs, LD that
  differs by ancestry): a GRM in step 1 does not absorb ancestry-specific effects (same estimates and
  power) and removes the inflation from relatives; a response present only in the minor ancestry is found
  far more often than by the pooled test; LD that differs by ancestry makes tag SNPs look ancestry-specific.

## 0.3

Faster and more accurate search over h in step 2; results equal 0.2 except where 0.2 missed the maximum.

#### `map_interaction_qtl` (step 2)

- `maf_threshold` filters on the minor allele frequency. It used the ALT allele frequency, so SNPs with a
  common ALT allele (e.g. ALT frequency 0.98) were kept whatever the threshold.

#### Performance

- Step 2 fits all cis-SNPs of a gene in one C++ call: the h grid is evaluated for every SNP together
  (condition terms once per grid point, genotype terms as matrix products across SNPs), then each SNP is
  refined with Brent's method; the grid is dense near h = 1 and the refinement there works in
  log10(1 - h), where a kernel with null directions can put the maximum within 1e-6 of the boundary.
  Results match the previous version (log-likelihoods within 1e-13); 4.7-5.6x faster per core
  (e.g. 731 -> 4,120 SNPs/s on one core, 400 genes x 50 SNPs, 200 samples, bootstrap).
- The search over h follows GEMMA / FaST-LMM: a grid uniform in log10(delta), delta = sigma2_k / sigma2
  (80 points on [-5, 5] plus h = 0 and h = 1), then safeguarded Newton steps with analytic first and second
  derivatives around every local maximum of the grid, keeping the best. A grid uniform in h missed narrow
  or second peaks when the kernel's eigenvalues span orders of magnitude (e.g. a learned `cov_suez`): on the
  vignette data 4 of 13,801 fits were up to 0.065 log-likelihood below the maximum. Checked against a
  1,000-point reference on seven datasets: no fit below it.
- cis-SNPs are found with a per-chromosome index of `snploc` sorted by position, built once (it was a scan
  of all of `snploc` per gene, ~20 ms per gene per million SNPs). SNPs in `snploc` missing from `genotype`
  are skipped (they made the gene fail).
- Genes without missing genotypes skip the SVD imputation, and results are combined once at the end
  instead of pairwise. With 1 million SNPs in `snploc`: 2,957 -> 4,719 tests/s on one core, 11,766 ->
  18,368 on 8 cores; results equal the previous version except where it missed the maximum.

#### Tests and documentation

- `model_checks.R`: a likelihood with two near-equal peaks in h (fails if only the best grid point is
  refined), and `maf_threshold` with the ALT allele coded either way.
- The vignette sets a seed before `learn_covariance` (rstan draws its seed from R's RNG), so it renders
  the same every time.

## 0.2 (fork: ricardovialle/suez)

Fixes found while validating suez against tensorQTL in simulations (repeated samples, relatedness,
within-individual G x condition). The models and function arguments are unchanged; output columns are added.

#### Build and packaging

- Stan files use the `array[]` syntax (the old syntax was removed in Stan 2.33); `src/Makevars*` ask for
  C++17 (current StanHeaders). Needs rstan / StanHeaders >= 2.26.
- All dependencies are declared (`foreach`, `readr`, `stats`, `utils`; Bioconductor `VariantAnnotation`,
  `GenomicRanges`, `IRanges` as Suggests, only needed for a `TabixFile` genotype) and imported explicitly,
  which also removes the `magrittr::extract` / `rstan::extract` clash warning at load time.
- License: GPL (>= 3), as in DESCRIPTION; `LICENSE` now holds the GPL v3 text (it held Apache 2.0, which
  conflicted with DESCRIPTION and with the GPL v3 code from rstanarm/rstantools in the package).
- `R CMD check --no-manual`: Status OK.

#### `learn_covariance` (step 1)

- A numeric `condition` is regressed out as a slope. It was converted to a factor, so a continuous
  condition (one level per value) absorbed all the expression and every variance came out as 0.
- Variances and latent factors are fitted on the N - rank(X) contrasts orthogonal to the condition design
  (REML). The residuals of the regression have no variance along the design, and were fitted as
  N-dimensional data (an ML-type downward bias of the variances, ~ (N - k) / N).
- The `same_condition` component is dropped: after removing the condition effects it is identically zero
  (it was already excluded from `cov_suez`). `optimized_fit$par$s` therefore has no `same_condition` entry.
- Warns when `rstan::optimizing` does not report convergence.
- The Stan model takes the sufficient statistic `sum_g y_g y_g'` (samples x samples) instead of looping over
  genes, so run time no longer grows with the number of genes (same likelihood; ~10-50x faster in tests).

#### `map_interaction_qtl` (step 2)

- **Intercept-free likelihood**: the model is fitted on the N-1 contrasts orthogonal to the intercept
  (REML for the intercept only; LRTs of the other effects are unchanged). A GRM built from centred
  genotypes (plink, GCTA) has K 1 = 0: on the full data the intercept fits that direction exactly, the
  likelihood is unbounded as sigma2 -> 0, and the reported log-likelihoods were arbitrary (p-values off by
  up to ~4 orders of magnitude in a test with a 150-individual GRM).
- **Exact fits**: each model is fitted in C++ (`src/lmm.cpp`) by maximising the likelihood over
  h = sigma2_k / (sigma2_k + sigma2), with the effects and total variance in closed form (grid plus a
  one-dimensional search, boundaries included; the search was changed in 0.3). This replaces `rstan::optimizing`, which ignored failed
  fits, and whose L-BFGS stopped short near sigma2 = 0 (LR = 0 when warm-started on the boundary; ~0.03
  log-likelihood short otherwise). A fit that is not finite gives NA.
- **Scaling**: covariate, genotype and interaction columns are standardized before fitting (invariant
  likelihood; L-BFGS stopped short on raw-scale conditions such as age).
- **Checks**: stops on a kernel that is not positive semi-definite, or when the condition design fits every
  null direction of the kernel (e.g. every within-individual contrast with the default kernel), where sigma2
  is not identifiable.
- **Outputs**: `p_geno`, `p_interact` with `df_interact` (1 for a numeric condition, levels - 1 for a
  factor), and the GLS genotype effect `beta_geno` / `se_geno` per ALT allele.
- **Bootstrap**: drawn in the rotated space from the fitted variances (no Cholesky of a possibly singular
  covariance), with a null fit on the bootstrap data.
- The `/dev/null` connection opened when `debug = FALSE` is closed on exit (it leaked one per call).
- `checkpoint_dir` files are written inside the directory (`dir/gene.txt.gz`; without a trailing slash they
  went next to it as `dirgene.txt.gz`).

#### Performance

- Genes run in parallel with the registered `foreach` backend (e.g. `doMC::registerDoMC(8)`); SNPs within a
  gene run in sequence. Each gene gets its own seed drawn from the caller's RNG, so with `set.seed()` the
  bootstrap draws are the same for any number of cores.
- Step 2 is ~3x faster on one core (C++ fits); 64 genes x 20 SNPs with bootstrap took 18 s on 1 core and
  1.2 s on 8 (Apple M5, 4 performance + 6 efficiency cores).
- Step 1 time no longer grows with the number of genes (see above).

#### Tests

`tests/` run with `R CMD check` (about 10 s):

- `model_checks.R`: every `map_interaction_qtl` LRT against an exact profile-likelihood reference, with
  repeated samples, a centred GRM and a condition varying within individuals (including fits on the
  variance boundaries), effect sizes, bootstrap columns, identical results on 1 and 2 cores,
  checkpoint files and the error paths.
- `learn_covariance_checks.R`: recovery of known noise, same-individual and latent-factor variances for a
  factor and a continuous condition.

#### Documentation

- README rewritten: installation with `pak` (`devtools::install_github()` is deprecated), a runnable example,
  input formats, output columns, checkpoint files, bootstrap calibration and parallel use. Change notes moved
  here.
- Vignette `vignettes/suez.Rmd` (rendered at https://ricardovialle.github.io/suez/doc/suez.html): raw counts and a VCF to eQTL calls, with
  simulated example data in `inst/extdata` (generated by `data-raw/make_example_data.R`).

## 0.1

- Original release by David A. Knowles (2017).
