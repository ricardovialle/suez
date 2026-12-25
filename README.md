# suez: response-eQTL mapping in R

This is a fork of [davidaknowles/suez](https://github.com/davidaknowles/suez) with bug fixes, faster model
fits, parallel processing, local-ancestry (Tractor-style) models for admixed samples and new documentation. All modifications are listed in [CHANGELOG.md](CHANGELOG.md).

`suez` maps expression QTLs, and genotype x condition (response) eQTLs, in studies where individuals are
measured more than once, for example before and after a treatment. It extends the PANAMA approach
([Fusi et al. 2012](https://doi.org/10.1371/journal.pcbi.1002330)) to handle:

- several conditions per individual, categorical (control / treated) or continuous (dose, time, age)
- hidden confounders, learned as latent factors
- repeated samples of the same individual, and known relatedness (a kinship matrix or GRM)
- known covariates (genotype PCs, sex, batch, ...) as fixed effects
- admixed individuals: ancestry-specific eQTL and response-eQTL effects from local ancestry, with the
  models of [Tractor](https://github.com/Atkinson-Lab/Tractor) inside the suez mixed model
  ([below](#local-ancestry-admixed-samples))

It works in two steps:

1. `learn_covariance()` learns a samples x samples covariance from all genes: latent factors, plus the
   same-individual and kinship components.
2. `map_interaction_qtl()` tests every cis-SNP of every gene with a linear mixed model that uses that
   covariance. Each SNP gets a test of the genotype effect and a test of the genotype x condition
   interaction.

![suez workflow: step 1 learns a sample covariance shared by all genes; step 2 tests every cis-SNP with nested linear mixed models that use it; optionally, local ancestry splits each genotype into ancestry-specific terms](man/figures/suez_schematic.svg)

A worked example from raw counts and a joint-called VCF to eQTL calls (filtering, TMM normalization,
genotype QC, both suez steps, multiple testing) is in the
[vignette](https://ricardovialle.github.io/suez/doc/suez.html) (source:
[vignettes/suez.Rmd](vignettes/suez.Rmd)).

The [documentation site](https://ricardovialle.github.io/suez/doc/index.html) has a
[usage guide](https://ricardovialle.github.io/suez/doc/usage.html) with runnable code for every study design
(one condition, two or more conditions, numeric and spline conditions with fitted curves, unbalanced and related
samples, covariates, local ancestry, multiple testing, calibration, scaling), the
[performance comparison](https://ricardovialle.github.io/suez/doc/performance.html) and the
[age-varying eQTL report](https://ricardovialle.github.io/suez/doc/age_varying_eqtl.html). Sources: [doc/src](doc/src).

## How suez compares with standard eQTL mapping

The usual eQTL pipeline (Matrix eQTL, FastQTL, QTLtools, tensorQTL) fits an ordinary linear regression of
expression on genotype for each gene x SNP, with hidden confounders removed beforehand as fixed covariates
(PEER factors or expression PCs) and samples assumed independent. Condition-dependent (response) effects
are then found in one of three ways: mapping each condition separately and comparing the results, mapping
the per-individual change between two conditions (e.g. log fold change), or adding a genotype x condition
term to the regression (e.g. tensorQTL's interaction mode). Mixed-model tools (LIMIX, GEMMA, EMMAX) add a
random effect for relatedness, usually with a kinship matrix computed from genotypes.

suez tests the genotype x condition term inside a linear mixed model fitted to all samples at once, with
a sample covariance learned from the expression data itself (repeated samples, kinship and latent
confounders together), and refits the variance components exactly for every SNP.

| | standard pipeline (linear regression) | suez |
|---|---|---|
| Unit of analysis | one sample per individual and condition, assumed independent | all samples jointly; repeated samples of an individual share a random effect |
| Response eQTL test | per-condition maps compared, change scores, or a G x E term in a regression | likelihood-ratio test of the G x E term in a mixed model; factor or continuous condition |
| Hidden confounders | PEER factors / PCs regressed out first, as fixed covariates | latent factors learned in step 1 as part of the random effect, shared by all genes |
| Relatedness | usually ignored, or a separate mixed-model tool | kinship / GRM in the same covariance |
| Variance components | none (OLS), or estimated once under the null (EMMAX-style) | re-estimated for each SNP and model by exact maximum likelihood (REML with respect to the condition and covariates) |
| Null calibration | permutations (FastQTL beta approximation for gene-level p) | LRT with an F reference (exact for OLS), optional parametric bootstrap per SNP |
| Speed | very fast: one vectorised regression per SNP (tensorQTL also runs on GPUs) | ~1,900-40,000 tests per second per core (see [timings](#parallel-processing-and-reproducibility)) |

A head-to-head benchmark on the same simulated data (tensorQTL on CPU and GPU, 200-4,000 samples, up to 1M cis
tests, calibration and power against the simulated truth) is in the
[suez vs tensorQTL report](https://ricardovialle.github.io/suez/doc/suez_vs_tensorqtl.html) (source and scripts:
[bench/tensorqtl](bench/tensorqtl)). In short: with the default kernel suez on 8 cores ranged from about as fast to
2.4x faster than the fastest tensorQTL run; with a dense GRM it was about equal at 400 samples and 2.4-5.5x slower at
1,000-2,000 samples, and 1.5x slower for eQTL-only mapping of 200 individuals with one sample each; and tensorQTL run on all
samples of a repeated-measures design was miscalibrated (eQTL test λ up to 1.46), while suez stayed at λ 0.98-1.06. The benchmark was run with a development version between 0.5 and 0.6.

**Advantages of suez**

- Uses every sample of a repeated-measures design in one model, instead of collapsing to change scores
  (which double the noise and allow only two conditions) or treating samples of one individual as independent
  (which inflates p-values).
- Tests response eQTLs directly, with any number of condition levels or a continuous condition (dose, time),
  rather than comparing p-values between per-condition maps, which is not a test of a difference.
- Hidden confounders, repeated samples and kinship are modelled together, so latent factors do not have to
  be removed beforehand at the cost of degrees of freedom, and the random effect keeps tests calibrated in
  related or repeatedly sampled cohorts.
- Exact per-SNP variance components: no approximation when a SNP explains a large share of the variance.
- Ancestry-specific eQTL and response effects in admixed cohorts (local ancestry, Tractor's models).

**Advantages of the standard pipeline**

- Much faster, so genome-wide cis and trans scans and many permutations are routine; suez maps cis only.
- Mature workflows around it: gene-level permutation p-values and eGene FDR, conditional / independent
  signals, fine-mapping and colocalisation inputs, GTEx-style summary statistics.
- Simple and transparent: with one sample per individual and unrelated donors, a linear regression on
  PEER/PC-adjusted expression is well calibrated and easy to reproduce.
- Per-condition maps give condition-specific covariates and normalisation for free, and combine with
  methods such as mashr to estimate effect sharing across many conditions or tissues.

**Limitations of suez to keep in mind**: one covariance is shared by all genes (gene-specific variance
structure is not modelled); expression is modelled as Gaussian after per-gene quantile normalisation (no
count model); p-values are per SNP (apply your own gene-level correction, e.g. Bonferroni within gene, then
FDR across genes); step 1's covariance is N x N, so memory grows with the square of the number of samples.

In simulations with repeated donors, these cases gave too many false positives at p < 0.05:

- **Related donors without a GRM.** The eQTL test gave about 8%. A GRM brought it back to 5%, either as
  `kinship_matrix` in step 1 or in the `sample_kernel`. A covariance learned without a kinship matrix does not correct it.
- **Residual variance that differs between conditions.** The interaction test gave about 6%, and a learned covariance did
  not correct it.
- **Single cells as samples when donors respond differently to the condition.** The interaction test gave about 10%.
  Use one pseudobulk value per donor and condition instead, which gave 5%.
- **Few donors with local ancestry.** With 20 to 40 donors and repeated samples, the per-ancestry eQTL p-values gave about
  6 to 7.5%. The interaction p-values stayed close to 5%.

[bench/mixed_models](bench/mixed_models) compares suez with mmQTL, SAIGE-QTL, GEMMA, FaST-LMM, QTLtools, tensorQTL and
Tractor on simulated data, and says where another tool is the better choice.

## Installation

```r
install.packages("pak")
pak::pak("ricardovialle/suez")
```

suez runs on macOS and Linux (on Windows, use WSL2). You need a C++17 compiler (Xcode command line tools on macOS,
g++ or clang on Linux).
If your `~/.R/Makevars` sets `CXX17FLAGS`, include `-O2` in it. That line replaces R's own flags, and without
optimisation suez runs many times slower (18x in one test).
The Stan model compiles during installation, which takes about a minute. Dependencies, including
rstan / StanHeaders >= 2.26, are installed automatically.

To read genotypes straight from a VCF, also install the Bioconductor packages:

```r
pak::pak(c("VariantAnnotation", "GenomicRanges", "IRanges"))
```

## Quick start

This example simulates a small study (50 individuals x 2 conditions, 20 genes) with one planted
response eQTL, then runs both steps. It runs in a few seconds.

```r
library(suez)
library(doMC)
registerDoMC(4)                    # genes are processed in parallel
set.seed(1)

## Toy data: 50 individuals, each measured in two conditions (100 samples)
n_ind = 50
individuals = sprintf("ind%02d", 1:n_ind)
anno = data.frame(individual = rep(individuals, each = 2),          # one row per sample,
                  condition  = rep(c("control", "treated"), n_ind)) # same order as expression columns

n_genes = 20; snps_per_gene = 10
genotype = matrix(rbinom(n_genes * snps_per_gene * n_ind, 2, 0.3),  # ALT allele counts 0/1/2
                  ncol = n_ind, dimnames = list(paste0("snp", 1:(n_genes * snps_per_gene)), individuals))
snploc  = data.frame(snpid = rownames(genotype), chr = "chr1",
                     pos = rep(1:n_genes * 1e6, each = snps_per_gene) + 1:snps_per_gene * 1000)
geneloc = data.frame(geneid = paste0("gene", 1:n_genes), chr = "chr1",
                     left = 1:n_genes * 1e6, right = 1:n_genes * 1e6 + 5000)

expression = matrix(rnorm(n_genes * 2 * n_ind), n_genes,
                    dimnames = list(geneloc$geneid, paste0(anno$individual, "_", anno$condition)))
# gene1: snp1 effect only in treated samples (a response eQTL)
g = genotype["snp1", anno$individual]
expression["gene1", ] = expression["gene1", ] + 1.5 * g * (anno$condition == "treated")

## Step 1: learn the sample covariance (latent factors + repeated individuals)
qq = t(apply(expression, 1, function(x) qnorm((rank(x) - 0.5) / length(x))))
step1 = learn_covariance(qq, anno, P = 5)

## Step 2: test every cis-SNP for a genotype effect and a genotype x condition effect
res = map_interaction_qtl(expression, genotype, geneloc, snploc, anno,
                          sample_kernel = step1$cov_suez, cisdist = 1e5,
                          checkpoint_dir = "suez_checkpoints")
head(res[order(res$p_interact), c("gene", "cis_snp", "p_geno", "p_interact", "beta_geno", "se_geno")], 3)
```

```
      gene cis_snp      p_geno   p_interact  beta_geno   se_geno
1    gene1    snp1 0.008998952 6.829655e-06 0.34407157 0.1272342
121 gene13  snp121 0.084700315 2.314799e-03 0.20469306 0.1168883
103 gene11  snp103 0.659233980 1.057095e-02 0.04836078 0.1087407
```

The planted response eQTL, `gene1` / `snp1`, has the smallest interaction p-value. The numbers are from macOS; the last digits differ on
other systems.

## Inputs

| Argument | Format |
|---|---|
| expression (`input`) | numeric matrix, genes x samples, log2 scale (e.g. log2 CPM). Row names are gene ids. No `NA`. Columns are samples, **in the same order as the rows of `anno`** (column names are not used for matching). |
| `anno` | data.frame, one row per sample, with columns `individual` (id matching the genotype column names) and `condition` (factor / character for categories, numeric for a continuous condition, or a numeric basis matrix such as `splines::ns(age, df = 3)` for effects that change smoothly with the condition). No `NA`. |
| `genotype` | numeric matrix, SNPs x individuals, with ALT allele counts 0/1/2 (`NA` allowed: set to the SNP's mean count over its calls). Values are rounded, so imputed dosages are tested as hard calls. Every individual of `anno` needs a column. Row names are SNP ids, column names individual ids. It can also be a `Rsamtools::TabixFile` of a bgzipped, indexed VCF (GT field). |
| `snploc` | data.frame with columns `snpid`, `chr`, `pos`. |
| `geneloc` | data.frame with columns `geneid`, `chr`, `left`, `right` (gene start and end). Genes in both `geneloc` and `rownames(input)` are tested. |
| `kinship_matrix` (step 1, optional) | individuals x individuals relatedness matrix (e.g. a GRM from plink or GCTA), with row and column names that match `anno$individual`. |

`chr` must use the same naming in `snploc` and `geneloc` (`"chr1"` vs `"1"`).

## Step 1: `learn_covariance()`

```r
step1 = learn_covariance(qq, anno, kinship_matrix = NULL, P = 20)
```

- `qq`: a normalized expression matrix (genes x samples), for example quantile-normalized per gene as in
  the example above. Use all expressed genes, not only the ones you will test.
- `P`: the number of latent factors. Factors that are not needed can shrink towards zero variance, so
  choosing a generous `P` is usually safe.
- The run time depends on the number of samples, not the number of genes.

It returns a list:

- `cov_suez`: the samples x samples covariance (latent factors + same individual + kinship). Pass it to
  `map_interaction_qtl()` as `sample_kernel`.
- `optimized_fit`: the `rstan::optimizing` result. `optimized_fit$par$s` holds the fitted variances of
  the noise, same-individual and kinship components; `optimized_fit$par$s_adjustable` holds those of the
  latent factors. Check `optimized_fit$return_code == 0` (a warning is printed otherwise).

## Step 2: `map_interaction_qtl()`

```r
res = map_interaction_qtl(input, genotype, geneloc, snploc, anno,
                          sample_kernel = step1$cov_suez,
                          normalization_approach = "qq",    # per-gene quantile normalization (default)
                          permutation_approach = "boot",    # one parametric bootstrap draw per SNP
                          cisdist = 1e5,                    # cis window: gene +/- 100 kb
                          maf_threshold = 0.05,
                          covariates = pcs,                 # optional: samples x q fixed covariates
                          checkpoint_dir = "suez_checkpoints")
```

- `input` is the log2 expression matrix. The default `normalization_approach = "qq"` quantile-normalizes
  each gene, so pass the log2 matrix, not `qq` from step 1. Other choices: `"log"` (centre and scale),
  `"linear"` (on 2^input) and `"none"`.
- Without a `sample_kernel`, the model only accounts for repeated samples of the same individual. This
  kernel's eigenvectors are built exactly (no eigen-decomposition), so it is fast even for thousands of samples.
- `covariates`: a samples x q numeric matrix or data.frame (e.g. genotype PCs, sex, batch, global ancestry),
  added as fixed effects to every model, in the same row order as `anno`. By default the condition and the
  covariates are projected out of the data and the kernel once, before the per-SNP fits
  (`project_covariates = TRUE`): the variance components are then REML with respect to them, and the time per SNP
  does not grow with the number of covariates. `project_covariates = FALSE` keeps them in every fit, by maximum
  likelihood, as suez 0.5 did; the covariates must then not be collinear. Pipelines that call the per-gene fits themselves get the projected basis from
  `kernel_eigen(K, X0)`.
- For each gene, SNPs with `snploc$chr == chr` and `left - cisdist < pos < right + cisdist` are tested.
  SNPs with fewer than 5 ALT alleles in total, or no variation, are always skipped. `maf_threshold` drops SNPs
  whose minor allele frequency is at or below the threshold. Counts, frequencies and mean counts use every column of
  `genotype`, so subset it to the individuals of `anno` first.
- `curve_at`: condition values at which to return the fitted curves (with a basis, the basis at those values, e.g.
  `predict(B, c(30, 50, 70))`).
- `permutation_approach = "permute"` shuffles the genotype labels per gene (a null run); `"none"` skips the
  bootstrap (about a third less time).
- With `debug = FALSE` (the default) output during the gene loop is suppressed, and a gene that fails with an error
  is left out of the results, with a warning at the end. Use `debug = TRUE` to see progress and stop at the
  first error.

### Results

A data.frame with one row per tested gene x SNP:

| Column | Meaning |
|---|---|
| `gene`, `cis_snp` | gene and SNP ids |
| `l0` | log-likelihood of the model without genotype (condition effects only) |
| `l_geno` | log-likelihood with the genotype added |
| `l_interact` | log-likelihood with the genotype and genotype x condition terms |
| `p_geno` | p-value of the genotype effect: likelihood-ratio test of `l_geno` vs `l0`, 1 df, F reference (see below) |
| `df_interact` | degrees of freedom of the interaction test: 1 for a numeric condition, (levels - 1) for a factor, the number of columns for a basis matrix; fewer at a SNP where some terms cannot be estimated (few carriers) |
| `p_interact` | p-value of the genotype x condition (response eQTL) effect: LRT of `l_interact` vs `l_geno` |
| `beta_geno`, `se_geno` | genotype effect per ALT allele, averaged over conditions, and its standard error (GLS, in normalized expression units) |
| `l_boot_geno`, `l_boot_interact` | `permutation_approach = "boot"` only: log-likelihoods of the genotype and interaction models on one dataset simulated under the genotype-only model |
| `beta_curve_<x>`, `se_beta_curve_<x>` | `curve_at` only: genotype effect per ALT allele at condition value x, and its SE |
| `mu_curve_<x>`, `se_mu_curve_<x>` | `curve_at` only: expression trajectory of the no-genotype model, relative to the condition whose row of `curve_at` is 0 |

Log-likelihoods leave out constants; only their differences are meaningful. A fit that fails gives `NA`.

Every likelihood-ratio p-value (`p_geno`, `p_interact`, and `p_het`, `p_interact_het` in local-ancestry mode) refers
the ratio to an F distribution, F = (exp(LR / n) - 1) (n - p) / df on (df, n - p) df, with n the number of contrasts
(samples - 1, less the condition and covariates projected out) and p the fixed effects of the larger model fitted on
them. It equals the nested-model F test for OLS. suez 0.5 and earlier used chi-square, which is anti-conservative at
small n. With repeated samples n counts samples, not individuals, so p-values are somewhat too small when there are few
individuals: for a condition that varies between individuals, null lambda was about 1.05-1.2 at 20 individuals and
1.2-1.4 at 10 in simulations.

`suez` does not write the results to disk; save them yourself, for example:

```r
readr::write_tsv(res, "suez_results.tsv.gz")
```

### Testing for an effect in any condition

`p_geno` tests the average effect, so it can miss an eQTL that is active in one condition only. The log-likelihoods also give
a test for an effect in any condition (standard mode, not local ancestry). It finds more condition-specific eQTLs and fewer shared ones.

```r
X0  = model.matrix(~ condition, anno)               # add the covariates here if you used any
m   = nrow(X0) - qr(X0)$rank
df  = 1 + res$df_interact
lr  = pmax(0, 2 * (res$l_interact - res$l0))
res$p_any = pf(expm1(lr / m) * (m - df) / df, df, m - df, lower.tail = FALSE)
```

### Calibrating interaction p-values with the bootstrap

`2 * (l_boot_interact - l_boot_geno)` is one draw of the interaction likelihood ratio under the null of
no interaction, for each SNP. Pooled over all tests, these draws give a null distribution for the observed
ratios, which you can use to check or replace the p-values:

```r
lr      = 2 * (res$l_interact - res$l_geno)
lr_null = 2 * (res$l_boot_interact - res$l_boot_geno)
res$p_interact_boot = sapply(lr, function(x) mean(c(lr_null, Inf) >= x, na.rm = TRUE))
```

When `df_interact` differs between SNPs, pool the draws within each value of it. The smallest possible empirical p-value is 1 / (number of tests + 1), so this works best on a full
genome-wide run.

### Checkpoint files

With `checkpoint_dir`, each gene's results are written as soon as that gene finishes:

```
suez_checkpoints/
  gene1.txt.gz
  gene10.txt.gz
  ...
```

Each file is a gzipped tab-separated table with the columns above, one row per SNP. If a run stops,
calling `map_interaction_qtl()` again with the same `checkpoint_dir` reads finished genes from these files
and only computes the rest. The files are reused as they are, so delete the directory (or use a new one)
after changing the data or the arguments. Gene names must be valid file names (no `/`). Genes with no testable SNP get no file.

## Local ancestry (admixed samples)

For admixed individuals, `map_interaction_qtl()` can estimate eQTL and response-eQTL effects separately for
each ancestry, using local ancestry as in [Tractor](https://github.com/Atkinson-Lab/Tractor) (Atkinson et
al. 2021). The input is Tractor's per-ancestry files: phase the genotypes, infer local ancestry (RFMix2 or
FLARE), and run Tractor's `extract_tracts.py` (or `extract_tracts_flare.py`). This writes, for each ancestry
`k`, `<prefix>.anck.dosage.txt` (ALT alleles carried on ancestry-`k` haplotypes) and `<prefix>.anck.hapcount.txt`
(number of ancestry-`k` haplotypes, 0/1/2). A worked example on a simulated admixed cohort is section 8 of
the [vignette](https://ricardovialle.github.io/suez/doc/suez.html).

```r
la = read_tractor("cohort/chr22.phased", ancestry_names = c("AFR", "EUR"))  # dosage, hapcount, snploc
global = sapply(la$hapcount, colMeans) / 2        # global ancestry per individual (or use RFMix .Q / PCs)

step1 = learn_covariance(qq, anno, kinship_matrix = grm, P = 10)   # keep the GRM: see below
res = map_interaction_qtl(input, NULL, geneloc, la$snploc, anno,
                          sample_kernel = step1$cov_suez,
                          local_ancestry = la,
                          covariates = cbind(AFR = global[anno$individual, "AFR"]),
                          cisdist = 1e5)
```

For each SNP, with LA the haplotype counts of the first k - 1 ancestries and G_a the ALT dosage on
ancestry-a haplotypes, six nested models are fitted (each also includes the condition and `covariates`):

| Model | Terms | Used for |
|---|---|---|
| M0 | LA | null of the eQTL test |
| M1 | LA + G_1 ... G_k | ancestry-specific eQTL effects (Tractor's model) |
| M1s | LA + (G_1 + ... + G_k) | one effect shared by all ancestries |
| M1c | M1 + LA x condition | null of the response test |
| M2 | M1c + G_1 ... G_k x condition | ancestry-specific response eQTL |
| M2s | M1c + (G_1 + ... + G_k) x condition | one response shared by all ancestries |

| Column | Meaning |
|---|---|
| `p_geno`, `df_geno` | any eQTL effect: M1 vs M0 (df = number of ancestry effects that can be estimated) |
| `p_het`, `df_het` | eQTL effects differ between ancestries: M1 vs M1s |
| `p_interact`, `df_interact` | any response eQTL: M2 vs M1c |
| `p_interact_het` | responses differ between ancestries: M2 vs M2s |
| `beta_<anc>`, `se_<anc>`, `p_<anc>` | eQTL effect per ALT allele on that ancestry's haplotypes (Wald, M1) |
| `beta_interact_<anc>`, `se_interact_<anc>`, `p_interact_<anc>` | response effect on that ancestry (Wald, M2). With several condition terms (a factor with more than 2 levels, a basis) only `p_interact_<anc>`, the joint F test of that ancestry's terms |
| `af_<anc>`, `laprop_<anc>` | ALT frequency on that ancestry's haplotypes, and its share of haplotypes at the SNP |
| `l0`, `l_geno`, `l_geno_shared`, `l_interact_null`, `l_interact`, `l_interact_shared` | log-likelihoods of M0 ... M2s |
| `l_boot_interact_null`, `l_boot_interact` | bootstrap under M1c (`permutation_approach = "boot"`): `2 * (l_boot_interact - l_boot_interact_null)` is a null draw of the response LR |

- **Same answers as Tractor**: with one sample per individual, no relatedness and the default kernel, the
  ancestry-specific betas, SEs and p-values equal Tractor's `run_tractor.R` linear model (tested to 1e-13,
  and on the [Tractor tutorial](https://atkinson-lab.github.io/Tractor-tutorial/) data: 61 ASW individuals,
  chr22, phased with Beagle and local ancestry from FLARE, same top AFR hit and p-values on every SNP).
  suez adds the random effect (repeated samples, kinship, hidden confounders), the response tests, the
  joint and heterogeneity tests, and more than one condition.
- **Use a GRM.** A GRM in step 1 (preferably leaving out the tested chromosome) does not absorb the
  ancestry-specific effects: in simulations the per-ancestry betas and power were the same with and without
  it. Without it, related individuals inflate the tests (λ 1.18 vs 1.04 for the eQTL test with sibling
  pairs). Add global ancestry as a fixed covariate as well.
- **One condition**: with a single value of `anno$condition` (e.g. `condition = 1`), suez maps eQTLs
  only (no interaction terms), as a Tractor GWAS with a random effect.
- **Rare ancestries**: an ancestry's terms are dropped for a SNP with fewer than 5 copies of either allele
  on that ancestry's haplotypes (its columns are `NA` and the degrees of freedom shrink). The same
  holds for terms that cannot be estimated because very few individuals carry the ancestry. Ancestry-specific tests need many
  haplotypes of that ancestry: in simulations with 300 individuals (33% of haplotypes from the minor
  ancestry), a response effect of 0.6 SD per allele present only in the minor ancestry was found 45% of
  the time at p < 1e-4, against 6% by the standard (pooled genotype) suez test.
- **LD caveat**: at a SNP that only tags the causal variant, LD that differs between ancestries makes the
  effects look different (`p_het` < 0.05 in 28% of simulated tag SNPs whose causal effect was shared).
  Treat ancestry differences at non-lead SNPs with care, and fine-map before interpreting them.
- Both pooled and local-ancestry analyses are worth running: when the response is the same in all
  ancestries, the standard test (1 df) has slightly more power than the k-df local-ancestry test.
- Local-ancestry matrices must be complete (no `NA`), and a `TabixFile` genotype is not supported in this
  mode. Each matrix is dense in memory: read one chromosome at a time.

## Parallel processing and reproducibility

Genes run in parallel on the registered `foreach` backend; register one before calling
`map_interaction_qtl()`:

```r
library(doMC); registerDoMC(8)                      # macOS / Linux (forked processes)
# or: library(doParallel); registerDoParallel(8)
```

Without a registered backend, genes run one at a time (with a `foreach` warning). Each gene draws its own
random seed from your R session, so with `set.seed()` before each call the results are the same for any number of cores
and either backend. `learn_covariance()` uses no random numbers and
gives the same result on the same machine. Another platform or number of BLAS threads (e.g. `OPENBLAS_NUM_THREADS`) changes
its rounding, and so the covariance and p-values slightly. It also changes the bootstrap columns for a given seed (same
distribution), so keep the number of BLAS threads fixed when results must be identical. For genome-wide runs on a cluster, you can also split genes across jobs (e.g. by
chromosome) by subsetting `geneloc`.

Each gene can also use several threads (not in local-ancestry mode), `options(suez.threads = n)` (or the environment variable
`SUEZ_THREADS`); results are identical at any thread count. Forked workers are faster, but threads use far
less memory: with a GRM at 2,000 samples, 1 process x 8 threads ran at about 75% of the speed of 8 workers
with a quarter of their RAM. Use threads when there are few genes, large N or little memory; total CPUs =
workers x threads.

With a `sample_kernel` (e.g. a GRM), genotype columns are transformed once and shared by genes with overlapping cis
windows. This uses up to `options(suez.rotate_mem)` bytes (default `2e9`, 2 GB); lower it on a machine with little
memory, e.g. `options(suez.rotate_mem = 5e8)`. suez decides by itself when the sharing pays off;
`options(suez.rotate_once = TRUE)` (which can exceed the memory cap) or `FALSE` forces it, and results agree to rounding.

Rough timings of suez 0.6.0 on an Apple M5 (one core, bootstrap on, R's reference BLAS/LAPACK). Step 2 runs about 40,000
tests per second with 400 samples and the default kernel, 5,200 with 4,000 samples, 12,500 with a GRM, 10 covariates and
850 samples, and 1,900 with a dense GRM at 2,000 samples. The time does not grow with the number of covariates. Step 1
depends on the number of samples and on the data (about 30 s at 400 and several minutes at 1,000 in one simulated
dataset), not on the number of genes. With 8 forked workers
expect about 4x on Apple silicon (its efficiency cores are slower). For an explicit `sample_kernel`, the eigen-decomposition
uses LAPACK through R when R links an optimised BLAS/LAPACK (OpenBLAS, MKL, Accelerate/vecLib, BLIS,
FlexiBLAS, ATLAS) and Eigen's solver otherwise; `options(suez.eigen_solver = "eigen")` or `"lapack"` forces
one. Data fits are the same either way; bootstrap draws for a given seed depend on the eigenbasis (same
distribution). Linux checks and timings: `bench/linux/run_checks.sh`.

## Tests

`tests/` run with `R CMD check` (about 20 s). They compare every likelihood-ratio test with an exact reference (including
a likelihood with two peaks and every local-ancestry model), the fits with projected covariates with an independent
REML reference, and the local-ancestry estimates with Tractor's linear model. They also check the recovery of known
variances in step 1, terms that cannot be estimated, wrong inputs, checkpoint files, and equal results on any number of
cores and threads.

## Authors

- David A. Knowles created the concept and wrote the original tool, [davidaknowles/suez](https://github.com/davidaknowles/suez).
- Ricardo A. Vialle is the author and maintainer of this fork and of its changes from the original
  ([CHANGELOG.md](CHANGELOG.md)).

## Citation

Knowles DA\*, Burrows CK\*, Blischak JD, Patterson KM, Serie DJ, Norton N, Ober C, Pritchard JK, Gilad Y
(2018). Determining the genetic basis of anthracycline-cardiotoxicity by molecular response QTL mapping in
induced cardiomyocytes. *eLife* 7:e33480. https://doi.org/10.7554/eLife.33480

## License

GPL (>= 3). See [LICENSE](LICENSE).
