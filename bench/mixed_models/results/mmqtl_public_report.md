# mmQTL, binaries of the public pipeline (RajLabMSSM/mmQTL-pipeline, commit 3ea1ee0)

**Main results** (all planned runs evaluated)

- As the same model (direct mode), mmQTL DAK and suez give the same estimates and nearly the same p-values.
- In native mode mmQTL has too many false positives. With 2 conditions the excess is small (lambda 1.00 to 1.09). With 4 to 6
  conditions it is clear (fixed effect: lambda 1.18 to 1.46, gene-level rate 0.10 to 0.23 at nominal 0.05).
- At matched false positives, no native mode showed a power difference from suez with the same
  covariates for shared effects; the intervals are wide.
- **mmQTL 1.5.0 is better than the eQTL test of suez for effects that differ between conditions**, at matched false positives, in
  G3, G3_hetvar and both G6 sizes. The DAK binary of the pipeline is not: its random-effect test is worse than suez for heterogeneous effects.
- 26a has the most false positives of the three binaries. We advise against it.
- Covariates: include them. Regressing them out or fitting them gives nearly the same tests; fitting avoids shrunken effects.

Paths are relative to /path/to/suez_bench on the server. All runs use the gene subset (`subset = 1`: 300 null genes plus
100 per effect type; 500 or 600 genes), because one gene took 2 to 5 s on one busy core. The tables are copied to
results/mmqtl_public/: summary.tsv (all metrics with 95% intervals), contrasts.tsv (paired differences between tools),
pairs.tsv, conditions.tsv, random.tsv and metrics/.

## 1. How it was run

`scripts/run_mmqtl_public.R` follows the Snakefile: one phenotype, genotype and GRM file per condition; GRM from plink2 and
gcta 1.94.1 (MAF 0.05) through the pipeline's own process_GRM.R; covariates removed per condition with
limma::removeBatchEffect; one process per gene with `-A random --Han`; p = 2 pnorm(-|z|) as in collate_mmQTL.R.
Differences from the pipeline: cis window 100 kb instead of 1 Mb (as for all tools here), no expression normalisation (the data
are normal scores already), and covariates enter as numeric columns. `--eQTL_number 1` as in config.yaml.

mmQTL has no genotype x condition test, so p_int is always NA. It gives no random-effect beta or se: files with the
random-effect p carry the fixed-effect beta and se, so bias and coverage always describe the fixed effect.

## 2. How the three binaries differ

Same input, 5 genes and 200 gene-SNP pairs per scenario, G3 (4 conditions) and G2_icc60 (2 conditions).
Files: out/mmqtl_public_checks/{G3,G2_icc60}_summary.tsv, logs/pub_checks.log (G3), logs/pub_checks_G2_icc60.log.

| | MMQTL26_DAK | MMQTL26a | 1.5.0 |
|---|---|---|---|
| per-condition beta, se, z | same | same | same |
| correlation between conditions | `cor` of z | `cov` of z, used as if it were a correlation | `cor` of z |
| fixed effect | same as 1.5.0 | differs, z by up to 0.44 (G3) and 0.15 (G2_icc60) | same as DAK |
| random effect | Wald test of the mean effect | different test | Han and Eskin likelihood ratio (source) |
| effect of `--Han` on Random_Z, G3 | none | up to 1.46 | up to 0.17 |
| sign of Random_Z, more than 2 conditions | signed | never negative | never negative |
| exit code | 139 (crash) in every run | 0 | not recorded |

- **`--Han` does nothing in the DAK build.** The output is identical with and without it.
- **DAK random effect.** beta has covariance C + tau^2 I, tau^2 is estimated by maximum likelihood, and z = estimate / se is
  tested as normal. Recomputing this from the per-condition output reproduces Random_Z to 1e-5 (one G3 gene, 40 SNPs; REML and
  DerSimonian-Laird do not fit). The 1.5.0 source describes a different test, so it does not describe this build.
- **With 2 conditions, Random_Z = fixed_z** for every pair: DAK in all G2, G5 and G7 runs, 26a in G2_icc60 (random.tsv), and
  1.5.0 has identical metrics for both. There is no separate random-effect result there.
- **26a random effect.** With 4 conditions it equals fixed_z for all but 816 of 23,990 pairs in G3 and 837 of 19,989 in G6_n20. Where
  it differs, its p is always below 5.2e-5, even when the fixed-effect p is as high as 0.06 (G3) or 0.12 (G6_n20) on null genes.
- **`-A fixed` changes nothing** in any of the three; both results are always written.
- **26a uses a covariance as a correlation.** For one G3 gene the diagonal of its matrix is 0.63 to 0.72 instead of 1, and the
  off-diagonal values are lower (0.32 against 0.45 for the first pair). This makes the fixed-effect se too small.
- **26a gives NaN for a few Random_Z**: 10 SNPs in G3 and 11 in G6_n20 (confirmed in the logs). They are kept as NA.
- **DAK ends with a segmentation fault in every run**, after its files are complete. The pipeline does not look at the exit
  code, so users do not see it. All expected SNPs were present in every run. Whether it also crashes on other machines is unknown.

### Shared donors, sample order, alleles

- Shared donors are taken into account **only through the correlation of z between conditions**, estimated from SNPs with
  |z| < 2 in every condition. Renaming the donors of one condition changes nothing.
- That cut-off under-estimates the correlation. In G2_icc60 the estimate is 0.516; over all null SNPs it is 0.612. The
  fixed-effect lambda is 1.071; recomputed with 0.612 it is 1.001 (my recomputation, not a tool result).
  File: out/mmqtl_public_checks/conditions.tsv.
- Phenotype columns are matched to genotypes by name. **The GRM has no names and is used by position**: a shuffled GRM is
  accepted without a message and changes z (by up to 0.27 in G3 and 0.33 in G2_icc60).
- beta is per copy of A1 (.bim column 5), which is also the reported allele. Swapping A1 and A2 in the .bim changes the label only.

## 3. Direct model comparison with suez

One phenotype file, every sample its own individual, ZZ' as the GRM, condition and cov_* as covariates; 20,000 pairs per scenario
(5,000 for Satterthwaite). File: pairs.tsv.

| DAK direct against | largest beta difference | median se ratio | largest difference in -log10 p, normal p | same, t p |
|---|---|---|---|---|
| G2_icc60, suez default | 5.5e-07 | 1.0025 | 0.372 | 0.167 |
| G2_icc60, exact reference | 5.5e-07 | 1.0000 | 0.393 | 0.189 |
| G2_icc60, Satterthwaite (lmerTest) | 5.5e-07 | 1.0000 | 0.393 | 0.189 |
| G4, suez default | 4.4e-04 | 1.0026 | 0.649 | 0.437 |
| G4, Satterthwaite (lmerTest) | 1.5e-06 | 1.0000 | 0.690 | 0.478 |

The estimates are the same (G4 against suez: beta within 0.0005, because REML and maximum likelihood weight unbalanced data slightly
differently). mmQTL uses REML, so its se matches lmerTest; the se of suez is about 0.25% smaller. The rest is the reference
distribution: mmQTL's z is read as normal, which gives slightly smaller p in the tail; the t version is closer. DAK and 1.5.0 agree
in this mode to 1.4e-5 in -log10 p. Calibration and power equal those of suez within the intervals.

## 4. Native mode, all scenarios

Same genes for all tools. suez = default kernel, except G5 (GRM). exact = exact F test; no such test exists for G4 and G5, where the
column is the independent likelihood (with GRM in G5), which equals suez by construction and is not an exact reference (lmerTest on 10 SNPs per gene in G4: lambda 0.97, FPR at 0.05 0.049). In G2, G5
and G7 random = fixed. DAK regresses covariates out, 1.5.0 fits them. Intervals are in summary.tsv.

### Null lambda

| scenario | DAK random | DAK fixed | 1.5.0 random | 1.5.0 fixed | suez | exact |
|---|---|---|---|---|---|---|
| G2_icc0 | 1.00 | 1.00 | 1.00 | 1.00 | 0.96 | 0.98 |
| G2_icc30 | 1.03 | 1.03 | 1.03 | 1.03 | 0.97 | 0.96 |
| G2_icc60 | 1.07 | 1.07 | 1.07 | 1.07 | 1.01 | 1.01 |
| G2_icc90 | 1.02 | 1.02 | 1.02 | 1.02 | 0.99 | 0.99 |
| G3 | 1.14 | 1.18 | 1.02 | 1.18 | 1.02 | 1.01 |
| G3_hetvar | 1.21 | 1.23 | 1.02 | 1.23 | 1.05 | 1.04 |
| G4 | 1.23 | 1.30 | 1.08 | 1.29 | 0.99 | 0.99 |
| G5 | 1.05 | 1.05 | 1.04 | 1.04 | 0.96 | 0.96 |
| G6_n20 | 1.40 | 1.46 | 1.18 | 1.46 | 1.06 | 1.00 |
| G6_n40 | 1.21 | 1.25 | 1.03 | 1.25 | 1.01 | 0.98 |
| G7 | 1.09 | 1.09 | 1.09 | 1.09 | 1.01 | 1.01 |

### False positive rate at 0.05

| scenario | DAK random | DAK fixed | 1.5.0 random | 1.5.0 fixed | suez | exact |
|---|---|---|---|---|---|---|
| G2_icc0 | 0.052 | 0.052 | 0.052 | 0.052 | 0.048 | 0.051 |
| G2_icc30 | 0.057 | 0.057 | 0.057 | 0.057 | 0.050 | 0.050 |
| G2_icc60 | 0.057 | 0.057 | 0.056 | 0.056 | 0.049 | 0.049 |
| G2_icc90 | 0.062 | 0.062 | 0.062 | 0.062 | 0.059 | 0.058 |
| G3 | 0.067 | 0.072 | 0.059 | 0.072 | 0.051 | 0.050 |
| G3_hetvar | 0.071 | 0.075 | 0.058 | 0.075 | 0.055 | 0.054 |
| G4 | 0.081 | 0.088 | 0.074 | 0.087 | 0.051 | 0.051 |
| G5 | 0.057 | 0.057 | 0.057 | 0.057 | 0.049 | 0.049 |
| G6_n20 | 0.095 | 0.105 | 0.088 | 0.105 | 0.054 | 0.048 |
| G6_n40 | 0.083 | 0.090 | 0.075 | 0.090 | 0.057 | 0.052 |
| G7 | 0.056 | 0.056 | 0.056 | 0.056 | 0.048 | 0.047 |

### False positive rate at 0.001, times 1,000 (nominal 1)

With 300 null genes these have wide intervals.

| scenario | DAK random | DAK fixed | 1.5.0 random | 1.5.0 fixed | suez | exact |
|---|---|---|---|---|---|---|
| G2_icc0 | 1.1 | 1.1 | 1.1 | 1.1 | 0.6 | 0.8 |
| G2_icc30 | 1.8 | 1.8 | 1.8 | 1.8 | 0.9 | 0.9 |
| G2_icc60 | 1.3 | 1.3 | 1.3 | 1.3 | 0.7 | 0.7 |
| G2_icc90 | 2.3 | 2.3 | 2.3 | 2.3 | 2.2 | 2.2 |
| G3 | 2.3 | 3.0 | 1.8 | 3.0 | 0.8 | 0.8 |
| G3_hetvar | 2.2 | 2.4 | 1.8 | 2.5 | 1.2 | 1.1 |
| G4 | 3.0 | 4.0 | 3.4 | 4.2 | 0.3 | 0.3 |
| G5 | 1.8 | 1.8 | 1.8 | 1.8 | 0.8 | 0.8 |
| G6_n20 | 6.3 | 8.5 | 6.3 | 8.4 | 1.1 | 0.8 |
| G6_n40 | 3.1 | 4.2 | 3.3 | 4.2 | 1.1 | 0.8 |
| G7 | 1.2 | 1.2 | 1.2 | 1.2 | 0.9 | 0.9 |

### Gene-level false positive rate (Bonferroni within gene, nominal 0.05)

| scenario | DAK random | DAK fixed | 1.5.0 random | 1.5.0 fixed | suez | exact |
|---|---|---|---|---|---|---|
| G2_icc0 | 0.047 | 0.047 | 0.050 | 0.050 | 0.030 | 0.037 |
| G2_icc30 | 0.047 | 0.047 | 0.047 | 0.047 | 0.033 | 0.033 |
| G2_icc60 | 0.057 | 0.057 | 0.057 | 0.057 | 0.030 | 0.030 |
| G2_icc90 | 0.060 | 0.060 | 0.060 | 0.060 | 0.057 | 0.057 |
| G3 | 0.097 | 0.113 | 0.087 | 0.113 | 0.037 | 0.033 |
| G3_hetvar | 0.090 | 0.100 | 0.070 | 0.100 | 0.053 | 0.050 |
| G4 | 0.127 | 0.143 | 0.113 | 0.150 | 0.033 | 0.033 |
| G5 | 0.057 | 0.057 | 0.067 | 0.067 | 0.027 | 0.027 |
| G6_n20 | 0.187 | 0.233 | 0.203 | 0.233 | 0.033 | 0.023 |
| G6_n40 | 0.113 | 0.137 | 0.107 | 0.133 | 0.050 | 0.040 |
| G7 | 0.053 | 0.053 | 0.050 | 0.050 | 0.033 | 0.033 |

In G5 without the GRM, suez default has lambda 1.25 and gene-level rate 0.117, worse than native mmQTL, which uses a GRM by default.

**Where the excess comes from** (DAK, null lambda, conditions.tsv; the last column is my recomputation, not a tool result):

| scenario | one condition at a time | fixed effect, as reported | fixed effect, correlation from all null SNPs |
|---|---|---|---|
| G2_icc0 | 0.991 | 0.998 | 0.980 |
| G2_icc30 | 0.996 | 1.029 | 0.977 |
| G2_icc60 | 1.009 | 1.071 | 1.001 |
| G2_icc90 | 0.987 | 1.022 | 1.009 |
| G3 | 0.992 | 1.181 | 1.035 |
| G3_hetvar | 1.048 | 1.234 | 1.099 |
| G4 | 0.991 | 1.296 | 1.042 |
| G5 | 0.997 | 1.055 | 1.008 |
| G6_n20 | 1.034 | 1.463 | 1.265 |
| G6_n40 | 1.022 | 1.250 | 1.084 |
| G7 | 0.998 | 1.089 | 1.032 |

The tests of single conditions are close to calibrated (up to 1.05). The excess arises in the meta-analysis. Most of it disappears when the
correlation between conditions is taken from all null SNPs instead of SNPs with |z| < 2. What remains is largest with 20 donors,
where the se of each condition are themselves poorly estimated (a likely explanation, not tested).

### Power at 5% gene-level false positives

The threshold of each tool is set on the 300 null genes, so an inflated tool gains nothing. Each value rests on 100 genes: intervals are
about +-0.1 or wider. The last column is the interaction test of suez, which answers a different question.

| scenario, effect | DAK random | DAK fixed | 1.5.0 random | 1.5.0 fixed | suez | exact | suez p_int |
|---|---|---|---|---|---|---|---|
| G2_icc0, shared | 0.67 | 0.67 | 0.66 | 0.66 | 0.66 | 0.69 | 0.08 |
| G2_icc0, response | 0.57 | 0.57 | 0.56 | 0.56 | 0.58 | 0.59 | 0.67 |
| G2_icc30, shared | 0.60 | 0.60 | 0.60 | 0.60 | 0.58 | 0.58 | 0.04 |
| G2_icc30, response | 0.29 | 0.29 | 0.29 | 0.29 | 0.25 | 0.25 | 0.57 |
| G2_icc60, shared | 0.42 | 0.42 | 0.42 | 0.42 | 0.45 | 0.45 | 0.05 |
| G2_icc60, response | 0.10 | 0.10 | 0.10 | 0.10 | 0.10 | 0.10 | 0.49 |
| G2_icc90, shared | 0.37 | 0.37 | 0.37 | 0.37 | 0.33 | 0.33 | 0.08 |
| G2_icc90, response | 0.04 | 0.04 | 0.04 | 0.04 | 0.03 | 0.03 | 0.55 |
| G3, shared | 0.53 | 0.54 | 0.55 | 0.54 | 0.54 | 0.54 | 0.09 |
| G3, specific | 0.04 | 0.06 | 0.18 | 0.06 | 0.03 | 0.03 | 0.46 |
| G3, hetero | 0.25 | 0.48 | 0.62 | 0.47 | 0.51 | 0.51 | 0.56 |
| G3_hetvar, shared | 0.47 | 0.47 | 0.44 | 0.47 | 0.38 | 0.38 | 0.05 |
| G3_hetvar, specific | 0.04 | 0.04 | 0.29 | 0.04 | 0.03 | 0.03 | 0.33 |
| G3_hetvar, hetero | 0.28 | 0.49 | 0.67 | 0.49 | 0.43 | 0.43 | 0.52 |
| G4, shared | 0.50 | 0.46 | 0.45 | 0.45 | 0.53 | 0.53 | 0.04 |
| G4, specific | 0.03 | 0.03 | 0.08 | 0.03 | 0.05 | 0.05 | 0.30 |
| G5, shared | 0.41 | 0.41 | 0.39 | 0.39 | 0.42 | 0.42 | 0.06 |
| G5, response | 0.11 | 0.11 | 0.10 | 0.10 | 0.12 | 0.12 | 0.54 |
| G6_n20, shared | 0.49 | 0.49 | 0.49 | 0.50 | 0.56 | 0.56 | 0.02 |
| G6_n20, specific | 0.11 | 0.16 | 0.26 | 0.17 | 0.09 | 0.09 | 0.41 |
| G6_n40, shared | 0.68 | 0.66 | 0.68 | 0.66 | 0.67 | 0.67 | 0.04 |
| G6_n40, specific | 0.09 | 0.15 | 0.37 | 0.15 | 0.10 | 0.10 | 0.61 |
| G7, shared | 0.57 | 0.57 | 0.57 | 0.57 | 0.60 | 0.60 | 0.07 |
| G7, response | 0.16 | 0.16 | 0.15 | 0.15 | 0.12 | 0.12 | 0.41 |

### Coverage of the 95% interval, fixed effect, shared eQTLs

| scenario | DAK random | DAK fixed | 1.5.0 random | 1.5.0 fixed | suez | exact |
|---|---|---|---|---|---|---|
| G2_icc0 | 0.97 | 0.97 | 0.97 | 0.97 | 0.97 | 0.97 |
| G2_icc30 | 0.93 | 0.93 | 0.93 | 0.93 | 0.94 | 0.94 |
| G2_icc60 | 0.95 | 0.95 | 0.95 | 0.95 | 0.94 | 0.94 |
| G2_icc90 | 0.95 | 0.95 | 0.95 | 0.95 | 0.95 | 0.95 |
| G3 | 0.92 | 0.92 | 0.92 | 0.92 | 0.93 | 0.93 |
| G3_hetvar | 0.90 | 0.90 | 0.90 | 0.90 | 0.92 | 0.92 |
| G4 | 0.95 | 0.95 | 0.94 | 0.94 | 0.97 | 0.97 |
| G5 | 0.93 | 0.93 | 0.93 | 0.93 | 0.95 | 0.95 |
| G6_n20 | 0.90 | 0.90 | 0.90 | 0.90 | 0.96 | 0.97 |
| G6_n40 | 0.88 | 0.88 | 0.88 | 0.88 | 0.91 | 0.92 |
| G7 | 0.95 | 0.95 | 0.95 | 0.95 | 0.95 | 0.95 |

Coverage of native mmQTL is 0.88 to 0.90 in G6 and G3_hetvar, against 0.91 to 0.97 for suez; elsewhere the tools are within 0.03 of
each other. With 100 genes each value has an interval of about +-0.05. mmQTL gives no interval for the random effect.

### Random-effect test with more than 2 conditions

- **DAK** has fewer false positives than its fixed effect (paired difference in lambda -0.03 to -0.07) but is still inflated (1.14 to 1.40).
  It loses power for heterogeneous effects: against its own fixed effect -0.23 (-0.32 to -0.13) in G3 and -0.21 (-0.28 to -0.10) in
  G3_hetvar; against suez -0.26 (-0.34 to -0.16) and -0.15 (-0.25 to -0.05). This is what a test of the mean effect does: variation between
  conditions makes its se larger.
- **1.5.0** uses a test that gains from heterogeneity. Its lambda looks good in G3, G3_hetvar and G6_n40 (1.02 to 1.03), but the tail does not:
  the gene-level rate is 0.07 to 0.20 (its interval includes 0.05 only in G3_hetvar, 0.042 to 0.102). At matched false positives it beats the suez eQTL test, except in G4:

| 1.5.0 random minus suez eQTL test | condition-specific | heterogeneous | gene-level FPR |
|---|---|---|---|
| G3 | +0.15 (+0.06 to +0.23) | +0.11 (+0.04 to +0.21) | +0.05 (+0.03 to +0.08) |
| G3_hetvar | +0.26 (+0.16 to +0.39) | +0.24 (+0.16 to +0.35) | +0.02 (+0.00 to +0.04) |
| G4 | +0.03 (-0.07 to +0.07) | - | +0.08 (+0.05 to +0.12) |
| G6_n20 | +0.17 (+0.06 to +0.25) | - | +0.17 (+0.13 to +0.21) |
| G6_n40 | +0.27 (+0.15 to +0.39) | - | +0.06 (+0.03 to +0.09) |

  `p_geno` tests the average effect, so this is not a comparison of like with like. The suez test for an effect in any condition (`l_interact`
  against `l0`) has more power than 1.5.0 random for condition-specific effects in G3, G4 and G6_n40, similar power for
  heterogeneous effects, and less for shared effects (../review/joint_test.R).
- **Against the interaction test of suez**, 1.5.0 random has less power for condition-specific effects in G3 -0.28 (-0.43 to -0.16),
  G4 -0.22 (-0.35 to -0.12) and G6, and no clear difference in G3_hetvar. For heterogeneous effects it is similar in G3
  +0.06 (-0.05 to +0.17) and better in G3_hetvar +0.15 (+0.04 to +0.28). The interaction test does not find shared effects;
  1.5.0 finds both kinds with one test. The interaction test of suez is itself inflated at gene level in G3_hetvar (0.10).

### DAK against 1.5.0

The fixed effects agree when covariates are handled the same way: -log10 p within 0.12 in all scenarios, although the GRMs were computed
differently. Regressing out against fitting explains the rest in G4 and G5. Only the random-effect test differs.

### 26a against DAK

| scenario, test | lambda, DAK / 26a | FPR 0.05 | FPR 0.001 | gene-level FPR | power, shared | coverage |
|---|---|---|---|---|---|---|
| G2_icc60, fixed = random | 1.07 / 1.17 | 0.057 / 0.069 | 0.0013 / 0.0020 | 0.057 / 0.087 | 0.42 / 0.41 | 0.95 / 0.92 |
| G3, fixed | 1.18 / 1.37 | 0.072 / 0.094 | 0.0030 / 0.0054 | 0.113 / 0.180 | 0.54 / 0.56 | 0.92 / 0.90 |
| G3, random | 1.14 / 1.37 | 0.067 / 0.094 | 0.0023 / 0.0118 | 0.097 / 0.290 | 0.53 / 0.52 | 0.92 / 0.90 |
| G6_n20, fixed | 1.46 / 1.62 | 0.105 / 0.124 | 0.0085 / 0.0107 | 0.233 / 0.300 | 0.49 / 0.57 | 0.90 / 0.93 |
| G6_n20, random | 1.40 / 1.62 | 0.095 / 0.124 | 0.0063 / 0.0198 | 0.187 / 0.420 | 0.49 / 0.61 | 0.90 / 0.93 |

The fixed-effect se of 26a is 4 to 7% smaller (covariance used as correlation, section 2), and its random-effect test adds more false
positives in the tail. For heterogeneous effects in G3 its random test has more power than DAK at matched false positives
(+0.31 (+0.21 to +0.40)), but not clearly more than suez (+0.05 (-0.01 to +0.13)).

## 5. Covariates: regressed out, fitted or left out

DAK. In G5 and G7 random = fixed.

G4 (sex and age; fixed effect)

| mode | lambda | FPR 0.05 | FPR 0.001 | gene-level FPR | power, shared | slope | coverage |
|---|---|---|---|---|---|---|---|
| regressed out | 1.296 | 0.088 | 0.0040 | 0.143 | 0.46 | 1.004 | 0.95 |
| fitted | 1.291 | 0.088 | 0.0043 | 0.147 | 0.44 | 1.025 | 0.94 |
| left out | 1.303 | 0.088 | 0.0042 | 0.153 | 0.45 | 1.046 | 0.93 |

G5 (2 genotype PCs)

| mode | lambda | FPR 0.05 | FPR 0.001 | gene-level FPR | power, shared | slope | coverage |
|---|---|---|---|---|---|---|---|
| regressed out | 1.055 | 0.057 | 0.0018 | 0.057 | 0.41 | 0.941 | 0.93 |
| fitted | 1.043 | 0.057 | 0.0018 | 0.067 | 0.39 | 0.961 | 0.93 |
| left out | 1.061 | 0.058 | 0.0017 | 0.077 | 0.36 | 0.958 | 0.93 |

G7 (hidden factors)

| mode | lambda | FPR 0.05 | FPR 0.001 | gene-level FPR | power, shared | slope | coverage |
|---|---|---|---|---|---|---|---|
| no factors | 1.089 | 0.056 | 0.0013 | 0.053 | 0.57 | 1.052 | 0.95 |
| 10 expression PCs regressed out | 1.084 | 0.060 | 0.0020 | 0.063 | 0.75 | 0.987 | 0.93 |
| 10 expression PCs fitted | 1.081 | 0.059 | 0.0018 | 0.067 | 0.75 | 1.038 | 0.95 |
| 10 PEER factors regressed out | 1.067 | 0.058 | 0.0014 | 0.050 | 0.75 | 0.993 | 0.93 |
| suez, 10 expression PCs | 1.026 | 0.050 | 0.0013 | 0.050 | 0.75 | 1.041 | 0.95 |
| suez, learned covariance | 1.012 | 0.049 | 0.0009 | 0.050 | 0.74 | 1.042 | 0.95 |

- **Regressed out or fitted: no meaningful difference in the tests.** -log10 p of the fixed effect differs by at most 0.37 and no power difference is
  distinguishable from zero. Regressing out shrinks beta and se together: the fitted se is 1.6% (G4), 1.8% (G5) and 5.1% (G7, 10 PCs) larger, and
  the effects shrink by similar amounts. Fitting (`-C`) is therefore preferable when effect sizes are used.
- **Left out:** calibration did not get clearly worse. Power for shared effects was lower, but not distinguishably so
  (against regressed out: G4 fixed effect 0.45 and 0.46; G4 random -0.07 (-0.17 to +0.02); G5 -0.05 (-0.13 to +0.08)).
- **Hidden factors matter more.** In G7, power for shared effects rises from 0.57 to 0.75 with 10 PCs or 10 PEER factors: fitted PCs
  +0.18 (+0.01 to +0.34), PEER +0.18 (+0.03 to +0.35). suez gains the same with PCs or the learned covariance.
- None of these choices removes the inflation of the native mode.

### Limits

- 300 null and 100 causal genes per type: small differences cannot be seen, and many comparisons were made without correction.
- One simulated data set per scenario. Expression was ranked over all conditions together, not within each condition.
- mmQTL's tests of single conditions were not scored for condition-specific effects.
- Not run: the full gene set, secondary signals (`--eQTL_number` above 1), 26a outside G2_icc60, G3 and G6_n20, and the Snakemake
  workflow itself (its steps were reproduced by the script).

To recompute the tables, on the server from /path/to/suez_bench (about 9 min): `Rscript scripts/compare_mmqtl_public.R`

## 6. Commands for the timing phase

Wall times in out/runs.tsv for these modes were taken on a shared, loaded server and are not final. From
/path/to/suez_bench; change `1` to `8` (both places) for 8 cores. The runs without `subset` have not been tried.

```bash
# all genes, G3 (4 conditions); use a mode name of its own so that no result is overwritten
OMP_NUM_THREADS=1 bash scripts/timed.sh G3 mmqtl public_dak_time1 1 \
  Rscript scripts/run_mmqtl_public.R G3 dak native 1 out/G3/mmqtl__public_dak_time1.tsv.gz
# the same model as suez
OMP_NUM_THREADS=1 bash scripts/timed.sh G2_icc60 mmqtl public_dak_direct_time1 1 \
  Rscript scripts/run_mmqtl_public.R G2_icc60 dak direct 1 out/G2_icc60/mmqtl__public_dak_direct_time1.tsv.gz
# one gene, without the preparation of the inputs (exit code 139 is expected); one gene is one process, so there is no 8-core version
Rscript scripts/run_mmqtl_public.R G3 dak native 1 x.tsv.gz prep > work/prep_G3.txt
D=$(head -1 work/prep_G3.txt | tr -d ' '); O=$(sed -n 2p work/prep_G3.txt)
( cd "$D" && OMP_NUM_THREADS=1 /usr/bin/time -v /path/to/suez_bench/tools/mmqtl/public_3ea1ee0/scripts/MMQTL26_DAK -Z Z1 -gene G00001 $O > one.log )
```

These times include the preparation of the inputs, except for one gene; the logs give the mmQTL part alone (`mmqtl_s`).
