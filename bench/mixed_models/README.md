<!--
Makes: the report of the mixed-model and local-ancestry benchmark of suez 0.6.0.
Inputs: the tables in results/ and the review runs in review/.
Outputs: none, this is the text to read first.
How to run: see "Reproduce" at the end.
-->
# Benchmark of suez 0.6.0 with repeated donors and with local ancestry

suez was compared with mmQTL, SAIGE-QTL (with CASTIE), GEMMA, FaST-LMM, QTLtools and tensorQTL on simulated data with several
samples per donor, and with Tractor on simulated admixed samples. All data are simulated. The runs used suez commit 65bb05f on a
Linux server with 8 virtual CPUs (4 physical cores) and no GPU. Two independent reviews repeated the main numbers, and their
corrections are included here.

## In short

- **The model is computed correctly.** suez equals an independently written likelihood, and it equals Tractor wherever both fit
  the same model.
- **Repeated donors are handled.** With 150 to 200 unrelated donors, false positives are at the nominal rate. Treating samples as
  independent gives up to 22% at p < 0.05.
- **Mixed models of the same kind have the same power.** suez, GEMMA, FaST-LMM and mmQTL in direct mode find the same eQTLs. suez is
  the fastest of the four, and how much faster depends on the number of SNPs per gene.
- **Other tools are better in some cases.** Donor contrasts are better for interactions when noise differs between conditions,
  CASTIE is better for genotype x condition in single cells, and linear models on donor means are enough for plain eQTLs.

## Which tool for which question

| Situation | Suggested | Why |
|---|---|---|
| eQTLs, unrelated donors, any number of samples each | suez, or QTLtools / tensorQTL on donor means | same calibration, power not clearly different |
| Genotype x condition, similar noise in all conditions | suez | calibrated, works with unbalanced donors |
| Genotype x condition, noise differs between conditions | linear model on donor contrasts | suez is inflated and has less power |
| Related donors | suez or another mixed model with a GRM | without it about 8% false positives |
| Fewer than about 50 donors | exact F test, or a linear model on donor means | likelihood-ratio and Wald tests are slightly too optimistic |
| Single cells, genotype x condition | CASTIE, or suez on pseudobulk | suez on cells is inflated with its default kernel |
| Admixed samples, one sample per donor | suez or Tractor | identical results |
| Admixed samples, repeated donors | suez, or Tractor on donor means | Tractor on all samples is inflated |

## False positives

Percent of null SNPs with p < 0.05 for the eQTL test (300 null genes, 40 SNPs each, the same genes for every tool). The target is 5.

| Tool | 2 conditions | 4 conditions | Unbalanced, 6 conditions | 20 donors | Related donors |
|---|---|---|---|---|---|
| suez, default | 4.9 | 5.1 | 5.1 | 5.4 | 8.2 |
| suez, with GRM | | | | | 4.9 |
| GEMMA, Wald | 5.0 | 5.1 | 5.2 | 5.9 | 8.2 |
| FaST-LMM | 4.9 | 5.0 | 5.1 | 4.5 | 8.0 |
| mmQTL 1.5.0, direct | 5.0 | 5.1 | 5.2 | 6.3 | 8.3 |
| mmQTL 1.5.0, native | 5.6 | 5.9 | 7.4 | 8.8 | 5.7 |
| mmQTL public pipeline (DAK) | 5.7 | 6.7 | 8.1 | 9.5 | 5.7 |
| SAIGE-QTL, quantitative | 4.9 | 4.7 | 5.0 | cannot run | 8.0 |
| QTLtools, donor means | 4.9 | 5.0 | 5.1 | 4.8 | 7.5 |
| tensorQTL, donor means | 4.9 | 5.0 | 5.1 | 4.8 | 8.1 |
| tensorQTL, all samples as independent | 12.1 | 20.9 | 22.4 | 21.5 | 16.8 |

Scenarios G2_icc60, G3, G4, G6_n20 and G5. In the last column every tool ran without a GRM except where stated and except mmQTL
native and DAK, which use one GRM per condition. "Direct" gives mmQTL the same model as suez, and "native" is its
usual meta-analysis over conditions.

Rates per gene (Bonferroni within gene, target 5% or a little less) show the differences more clearly.

| Tool | 2 conditions | 4 conditions | Unbalanced, 6 conditions | 20 donors |
|---|---|---|---|---|
| suez, default | 3.0 | 3.7 | 3.3 | 3.3 |
| mmQTL 1.5.0, native | 5.7 | 8.7 | 11.3 | 20.3 |
| mmQTL public pipeline (DAK) | 5.7 | 9.7 | 12.7 | 18.7 |

With two conditions there is at most weak evidence of inflation in native mmQTL. With four to six it is clear. The main cause is that the
correlation between conditions is estimated too low. The older public binary (26a) had the highest rates. Details are in
[mmqtl_public_report.md](results/mmqtl_public_report.md).

The suez interaction test gave 4.9 to 5.2% over 2,000 or more null genes in every scenario except the one where noise differs between
conditions (6.2% per SNP, 11.5% per gene). A learned covariance did not correct that.

## Power

Percent of causal genes found when every tool is held to 5% false positives per gene (100 genes per effect type, so differences below
about 10 points are not established).

| Test and effect | suez | mmQTL native | SAIGE-QTL | donor means or contrasts |
|---|---|---|---|---|
| eQTL, shared, 2 conditions | 45 | 42 | 44 | 45 |
| eQTL, shared, 4 conditions | 54 | 55 | 54 | 54 |
| eQTL, shared, unbalanced | 53 | 45 | 52 | 52 |
| Interaction, one condition, 4 conditions | 42 | | | 50 |
| Interaction, one condition, unequal noise | 33 | | | 62 |
| Interaction, heterogeneous, unequal noise | 52 | | | 57 |

GEMMA, FaST-LMM and mmQTL direct are within 1 point of suez throughout. With all 200 genes per type, donor contrasts beat suez clearly
when noise is unequal (28 points, 95% interval 19 to 35, for effects in one condition) and not when it is equal.

**Effects that differ between conditions.** The random-effect test of mmQTL 1.5.0 finds more of them than `p_geno` in suez (18% against 3% for
effects in one of four conditions). `p_geno` asks about the average effect, so that comparison is not like for like. The matching suez
test asks whether the genotype matters in any condition, and it can be computed from the returned log-likelihoods (see "Results" in the main README).

| Effect | suez, any-effect test | mmQTL 1.5.0, random effect |
|---|---|---|
| One of 4 conditions (G3) | 44 | 18 |
| Heterogeneous, 4 conditions (G3) | 69 | 62 |
| One condition, unbalanced (G4) | 28 | 8 |
| One condition, 40 donors (G6_n40) | 66 | 37 |
| Shared, 4 conditions (G3) | 28 | 55 |

No single test is best for every kind of effect. The any-effect test loses power for shared effects, and it is also inflated when
noise differs between conditions (9.3% per gene).

**Hidden confounders.** With 10 hidden factors, 10 expression PCs and a learned covariance raised suez's power for shared eQTLs from 60% to
about 75%. The two were not distinguishable, and the number of factors was known to every tool.

## Single cells

100 donors with about 30 cells each. Percent of null SNPs with p < 0.05, all 2,000 or more null genes.

| Test | suez, cells | suez, pseudobulk | SAIGE-QTL or CASTIE |
|---|---|---|---|
| eQTL, one condition (C1) | 5.1 | 4.9 | 4.6 |
| eQTL, two conditions (C2) | 5.4 | 5.2 | 5.1 |
| Interaction (C2) | 5.4 | 5.3 | 4.5 |
| Interaction, donors respond differently (C2_dxc) | **10.1** | 5.2 | 4.8 |

- CASTIE has more power than suez on pseudobulk for the interaction in C2_dxc (5.5 to 7 points) and for the eQTL test in C2 (6.5 to
  7.5 points). In C1 there is no clear difference.
- The inflation comes from the default kernel, which has no donor x condition part. On a subset, a `sample_kernel` with half its
  weight on "same donor and condition" removed it and made the test conservative (3.6%). The weight was not tuned.
- suez on 88,000 tests took 36 s on one core, and 8 s on pseudobulk. SAIGE-QTL would need about 2 hours, extrapolated from 16 genes.
- Up to 3,000 cells were tested. Real data sets with many thousands of cells were not.

## Local ancestry against Tractor

- **Same model, same result.** With one sample per donor, effects and standard errors agree with `run_tractor.R` 1.4.0 to the
  digits it prints, and p-values to 1e-13 in -log10.
- **SNPs that differ are explained.** suez leaves out an ancestry with fewer than 5 copies of either allele, and Tractor reports it.
  Those estimates are very imprecise, but their p-values were calibrated here, so the rule is a choice about precision.
- **Repeated donors.** Tractor on all samples gave 10 to 24% false positives. suez and Tractor on donor means gave about 5%.
- **Power.** With 1 to 6 samples per donor suez gained 3 to 4 points over donor means, at the limit of what 200 genes can show. With
  equal numbers there was no difference.
- **Few donors.** These results are for 200 donors. With 20 to 40 donors and repeated samples, the per-ancestry eQTL p-values gave 5.6
  to 7.5% at p < 0.05. The interaction p-values stayed between 4.4 and 6.6%.
- **Joint or per ancestry.** The joint test tends to be better for shared effects and is worse for effects found only in the
  major ancestry.

## Speed

Seconds for 24,000 tests on one core, start-up and files included, median of three runs. Values marked * are extrapolated from 4 to 16 genes.

| Tool | 400 samples | 1,000 samples | 2,000 samples |
|---|---|---|---|
| suez, default | 2.8 | 4.5 | 7.5 |
| suez, dense GRM | 4.4 | 11 | 33 |
| QTLtools, donor means | 3.2 | 6.2 | 11 |
| tensorQTL on CPU, donor means | 8.4 | 12 | 17 |
| FaST-LMM, faster of two ways | 16* | 125* | 736 |
| GEMMA | 75 | 209* | 565* |
| mmQTL 1.5.0, direct | 207* | 644* | 3,168* |

This design has 120 genes with 200 SNPs each. FaST-LMM and mmQTL spend most of their time per gene, so few SNPs per gene favours
suez. The same number of tests as 6 genes with 4,000 SNPs each, at 2,000 samples, gives a fairer view for dense genotypes (one run).

| Tool | 120 genes x 200 SNPs | 6 genes x 4,000 SNPs |
|---|---|---|
| suez, default | 7.5 | 7.7 |
| suez, dense GRM | 33 | 31 |
| FaST-LMM | 736 | 68 |
| mmQTL 1.5.0, direct | 3,168* | 318 |
| GEMMA | 565* | 387 |

- FaST-LMM tested the eQTL and the interaction in these times, GEMMA ran three tests per SNP, and mmQTL has no interaction test.
- **Learning the covariance is the slow part of suez.** It took 47 s with 400 samples and 363 s with 1,000 (one run).
- **Against Tractor**, suez took 9 s for 250 genes and Tractor about 660 s, extrapolated from 16 genes. `run_tractor.R` takes one phenotype per run,
  which explains most of it. For one phenotype and 10,000 SNPs suez was about 7 times faster.

## Limits

- The simulated noise is Gaussian, with one sample per donor and condition and equal correlation between conditions. This is
  the model of suez, GEMMA, FaST-LMM and mmQTL direct, so it favours them. Only G3_hetvar, C2_dxc, G5 and G7 break it on purpose.
- The local ancestry is simulated without errors, and common variants are over-represented.
- Most comparisons between tools use 300 null genes. That is too few to rank tools at p < 0.001.
- SAIGE-QTL's quantitative mode could not run with one sample per donor or with 20 donors. CASTIE's own tutorial was not checked.
- The mmQTL native inflation left with 20 donors after correcting the correlation is not explained.
- Another job used the server during part of the first timing round. The medians limit its effect.

## Files

| Path | Content |
|---|---|
| `results/metrics.tsv` | calibration, power, bias and coverage of every tool and scenario, with 95% intervals |
| `results/timings.tsv` | times and peak memory |
| `results/agreement.tsv`, `results/saigeqtl_compare.tsv` | differences between tools |
| `results/tractor_*.tsv` | local-ancestry validation |
| `results/mmqtl_public_report.md`, `results/mmqtl_public/` | the public mmQTL pipeline |
| `results/suez_before_after_fix.tsv` | suez before and after 65bb05f, which changed only learned-covariance and local-ancestry results |
| `results/linux_checks.txt`, `results/environment.txt` | tests on Linux, versions of all tools |
| `review/` | scripts of the independent review that are cited here |

Scenarios are described at the top of `simulate.R` and `simulate_la.R`.

## Reproduce

Replace `/path/to/suez_bench` in the scripts by an empty folder, copy this folder there as `scripts/`, and install the tools with
the `install_*.sh` scripts (mmQTL, SAIGE-QTL, CASTIE, Tractor and tensorQTL are installed by hand, with the versions in
`results/environment.txt`). Then run, from that folder

```bash
Rscript scripts/simulate.R && Rscript scripts/simulate_la.R
bash scripts/run_base.sh          # suez and the reference models
bash scripts/run_gemma_fastlmm.sh # likewise run_mmqtl_all.sh, run_saigeqtl_all.sh, run_lm_tools.sh and run_la.sh
bash scripts/run_timings.sh       # about 3 hours on an idle machine
```
