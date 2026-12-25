# ---- Mixed-model benchmark: suez ------------------------------------------------
# Makes: suez eQTL (p) and genotype x condition (p_int) tests of one simulated scenario.
# Inputs:  data/<scenario>/ (simulate.R); suez from lib/fix (commit 65bb05f; or SUEZ_LIB).
# Outputs: <out> (gene, snp, beta, se, p, p_int); beta and se are per ALT allele, averaged over conditions.
#   kernel: default = same donor (Z Z'); grm = GRM only; learned = learn_covariance(P = 10; + GRM if there is one)
#           learned_loose = the same with rstan's default stopping rule, as before commit 65bb05f (only for run_timings.sh)
#   extra:  epc = 10 expression PCs as covariates (G7); pb = pseudobulk per donor x condition (C*); for C* without pb
#           the model is fitted to the cells (standardised log1p CP10K)
# All cov_* columns of samples.tsv are fixed covariates. No bootstrap; values are used as they are ("none").
# How to run (on the server, from /path/to/suez_bench):
#   OMP_NUM_THREADS=1 bash scripts/timed.sh G2_icc60 suez default 4 \
#     Rscript scripts/run_suez.R G2_icc60 default 4 out/G2_icc60/suez__default.tsv.gz [epc|pb]
# ---------------------------------------------------------------------------------
a = commandArgs(TRUE); sc = a[1]; kernel = a[2]; cores = as.integer(a[3]); out = a[4]; extra = if (length(a) > 4) a[5] else ""
stopifnot(kernel %in% c("default", "grm", "learned", "learned_loose"), extra %in% c("", "epc", "pb"))
suppressPackageStartupMessages({ library(data.table); library(suez, lib.loc = Sys.getenv("SUEZ_LIB", "/path/to/suez_bench/lib/fix")); library(doMC) })
setDTthreads(cores); registerDoMC(cores); set.seed(1)
d = function(f) file.path("data", sc, f)
mat = function(f) { x = fread(d(f)); m = as.matrix(x[, -1]); rownames(m) = x[[1]]; m }
pre = if (extra == "pb") "pb_" else ""
s = fread(d(paste0(pre, "samples.tsv"))); Y = mat(paste0(pre, "expr.tsv.gz")); G = mat("geno.tsv.gz")
stopifnot(identical(colnames(Y), s$sample))
genes = fread(d("genes.tsv")); snps = fread(d("snps.tsv"))
anno = data.frame(individual = s$donor, condition = s$condition)
covs = as.data.frame(s)[, grep("^cov_", names(s)), drop = FALSE]
if (extra == "epc") { e = fread(d("epcs.tsv")); covs = cbind(covs, as.data.frame(e)[match(s$sample, e$sample), -1]) }
kin = if (file.exists(d("kinship.tsv"))) mat("kinship.tsv")
t0 = proc.time()[["elapsed"]]
K = switch(kernel, default = NULL, grm = kin[s$donor, s$donor], {
  st = do.call(learn_covariance, c(list(Y, anno, kinship_matrix = kin, P = 10), if (kernel == "learned_loose") list(tol_rel_obj = 1e4, tol_rel_grad = 1e7)))
  cat("step 1 return code", st$optimized_fit$return_code, "variances", st$optimized_fit$par$s, "\n"); st$cov_suez })
t1 = proc.time()[["elapsed"]]
r = map_interaction_qtl(Y, G, data.frame(geneid = genes$gene, chr = genes$chr, left = genes$start, right = genes$end),
                        data.frame(snpid = snps$snp, chr = snps$chr, pos = snps$pos), anno, sample_kernel = K,
                        normalization_approach = "none", permutation_approach = "none", cisdist = 1e5,
                        covariates = if (ncol(covs)) as.matrix(covs))
cat(sprintf("step1_s %.2f step2_s %.2f tests %d\n", t1 - t0, proc.time()[["elapsed"]] - t1, nrow(r)))
one = length(unique(s$condition)) == 1
fwrite(data.table(gene = r$gene, snp = r$cis_snp, beta = r$beta_geno, se = r$se_geno, p = r$p_geno,
                  p_int = if (one) NA_real_ else r$p_interact), out, sep = "\t", na = "NA", quote = FALSE)
