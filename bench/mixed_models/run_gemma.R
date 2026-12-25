# ---- Mixed-model benchmark: GEMMA -----------------------------------------------
# Makes: GEMMA univariate mixed-model tests of one scenario, one GEMMA process per gene (all its cis SNPs), every sample as
#   its own individual. One `-lmm 4` run gives the three tests, so a call writes three result files: <out> (Wald, F(1, n-c-1)
#   at the per-SNP REML ratio) and the same name with "wald" replaced by "lrt" (ML, chi-square(1)) and "score" (null ML ratio).
#   p_int = GEMMA -gxe (1 df, SNP and condition main effects in the null). GEMMA takes one environment column, so p_int is
#   given for 2 conditions only; for more, the test "last condition against the others" goes to the raw file.
#   kernel: default = same donor (Z Z', as suez); grm = kinship.tsv expanded to samples; gk = GEMMA's own `-gk 1` from the
#   sample-level genotypes of all SNPs; learned = suez learn_covariance (P = 10, + GRM if there is one)
#   extra:  epc = 10 expression PCs as covariates (G7); pb = pseudobulk (C*); none
# Inputs:  data/<scenario>/ (simulate.R); GEMMA 0.98.5 (bioconda) in tools/gemma_fastlmm/gemma; suez lib/fix for `learned`.
# Outputs: <out> and its lrt / score siblings (gene, snp, beta, se, p, p_int; beta per ALT allele);
#   out/<scenario>/raw/gemma__<kernel>[_<extra>].tsv.gz (per pair: l = sigma2_g / sigma2_e by REML and ML, ML log-likelihood,
#   the three p-values, the same for -gxe) and ..._null.tsv (per gene: null ratio and log-likelihoods).
# SNP filters are off (-maf 0 -miss 1 -r2 1): defaults are MAF 0.01, missingness 0.05, r2 with covariates 0.9999.
# The kernel's eigen-decomposition is computed once (-eigen) and reused by every gene (-d -u).
# How to run (on the server, from /path/to/suez_bench):
#   OMP_NUM_THREADS=1 bash scripts/timed.sh G2_icc60 gemma wald 2 \
#     Rscript scripts/run_gemma.R G2_icc60 2 out/G2_icc60/gemma__wald.tsv.gz [kernel] [extra] [all|subset|<n>]
#   grm, gk, learned: mode wald_grm etc.
# ---------------------------------------------------------------------------------
a = commandArgs(TRUE); sc = a[1]; cores = as.integer(a[2]); out = a[3]
opt = function(i, d) if (length(a) >= i) a[i] else d
kernel = opt(4, "default"); extra = opt(5, "none"); set = opt(6, "all")   # subset = the common subset of genes.tsv, <n> = the first n genes
stopifnot(kernel %in% c("default", "grm", "gk", "learned"), extra %in% c("none", "epc", "pb"), grepl("__wald", out))
suppressPackageStartupMessages({ library(data.table); library(parallel) }); setDTthreads(1)
B = "/path/to/suez_bench"; gemma = file.path(B, "tools/gemma_fastlmm/gemma/bin/gemma")
d = function(f) file.path("data", sc, f)
mat = function(f) { x = fread(d(f)); m = as.matrix(x[, -1]); rownames(m) = x[[1]]; m }
put = function(x, f) { fwrite(as.data.table(x), f, sep = "\t", col.names = FALSE, na = "NA", quote = FALSE); f }
pre = if (extra == "pb") "pb_" else ""
s = fread(d(paste0(pre, "samples.tsv"))); Y = mat(paste0(pre, "expr.tsv.gz")); G = mat("geno.tsv.gz")[, s$donor]
stopifnot(identical(colnames(Y), s$sample))
genes = fread(d("genes.tsv")); genes = switch(set, all = genes, subset = genes[subset == 1], head(genes, as.integer(set)))$gene; snps = fread(d("snps.tsv")); ids = split(snps$snp, snps$gene)
cond = factor(s$condition); K = nlevels(cond); C = if (K > 1) model.matrix(~ cond)[, -1, drop = FALSE]
covs = as.matrix(as.data.frame(s)[, grep("^cov_", names(s)), drop = FALSE])
if (extra == "epc") { e = fread(d("epcs.tsv")); covs = cbind(covs, as.matrix(e[match(s$sample, sample), -1])) }

tag = paste0(kernel, if (extra != "none") paste0("_", extra)); raw = file.path("out", sc, "raw"); dir.create(raw, FALSE, TRUE)
w = file.path(B, "work", paste("gemma", sc, tag, Sys.getpid(), sep = "_")); dir.create(w, FALSE, TRUE)
run = function(...) { o = suppressWarnings(system2(gemma, c(..., "-outdir", w), stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(o, "status"))) stop("gemma: ", paste(tail(o, 5), collapse = " | ")) }
# PLINK files, not BIMBAM: GEMMA 0.98.5 -gxe cannot read BIMBAM genotypes (lmm.cpp:2280 opens file_gene, not file_geno)
plink = function(i, y, f) {   # A1 = counted (ALT) allele, 2 bits per genotype, first sample in the lowest bits
  code = c(3L, 2L, 0L)[t(G[i, , drop = FALSE]) + 1L]; n = ncol(G); dim(code) = c(n, length(i)); code = rbind(code, matrix(0L, -n %% 4, length(i)))
  dim(code) = c(4, length(code) / 4); writeBin(as.raw(c(108, 27, 1, colSums(code * c(1L, 4L, 16L, 64L)))), paste0(f, ".bed"))
  put(data.table(1, i, 0, seq_along(i), "G", "A"), paste0(f, ".bim")); put(data.table(s$sample, s$sample, 0, 0, 0, y), paste0(f, ".fam")); f }
cv = put(cbind(1, C, covs), file.path(w, "covar.txt"))
if (K > 1) { env = put(C[, K - 1, drop = FALSE], file.path(w, "env.txt")); cvx = put(cbind(1, C[, -(K - 1), drop = FALSE], covs), file.path(w, "covar_gxe.txt")) }
g0 = plink(ids[[genes[1]]], Y[1, ], file.path(w, "g0"))
filters = c("-maf", 0, "-miss", 1, "-r2", 1)

kf = file.path(w, "K.txt"); now = function() proc.time()[["elapsed"]]; t0 = now()
if (kernel == "gk") { run("-bfile", plink(rownames(G), Y[1, ], file.path(w, "all")), "-gk", 1, "-o", "gk"); kf = file.path(w, "gk.cXX.txt") } else
  invisible(put(switch(kernel, default = outer(s$donor, s$donor, "==") * 1, grm = mat("kinship.tsv")[s$donor, s$donor], learned = {
    f = file.path(raw, "K_learned.tsv.gz")
    if (!file.exists(f)) { library(suez, lib.loc = file.path(B, "lib/fix")); set.seed(1)
      st = learn_covariance(Y, data.frame(individual = s$donor, condition = s$condition), kinship_matrix = if (file.exists(d("kinship.tsv"))) mat("kinship.tsv"), P = 10)
      put(st$cov_suez, f) }
    as.matrix(fread(f)) }), kf))
run("-bfile", g0, "-c", cv, "-k", kf, "-eigen", "-o", "eig", filters)
eig = c("-d", file.path(w, "eig.eigenD.txt"), "-u", file.path(w, "eig.eigenU.txt"))

null_lines = c(l0_vg = "vg estimate in the null", l0_ve = "ve estimate in the null", logl0_reml = "REMLE log-likelihood in the null", logl0_ml = "MLE log-likelihood in the null")
one_gene = function(g) {
  f = function(e) file.path(w, paste0(g, e)); b = plink(ids[[g]], Y[g, ], f(""))
  run("-bfile", b, "-c", cv, eig, "-lmm", 4, "-o", g, filters)
  r = fread(f(".assoc.txt")); lg = readLines(f(".log.txt"))
  nul = sapply(null_lines, function(k) as.numeric(sub(".*= *", "", grep(paste0("^## ", k), lg, value = TRUE)[1])))
  r = r[, .(gene = g, snp = rs, beta, se, l_remle, l_mle, logl_H1, p_wald, p_lrt, p_score)]
  if (K > 1) {
    run("-bfile", b, "-c", cvx, "-gxe", env, eig, "-lmm", 4, "-o", paste0(g, "_x"), filters)
    x = fread(f("_x.assoc.txt")); setnames(x, paste0("x_", names(x)))
    r = cbind(r, x[match(r$snp, x_rs), .(x_beta, x_se, x_l_remle, x_l_mle, x_logl_H1, x_p_wald, x_p_lrt, x_p_score)])
  }
  unlink(f(c(".bed", ".bim", ".fam", ".assoc.txt", ".log.txt", "_x.assoc.txt", "_x.log.txt")))
  list(r, data.table(gene = g, t(nul)))
}
t1 = now(); r = mclapply(genes, one_gene, mc.cores = cores); cat(sprintf("kernel_s %.2f genes_s %.2f\n", t1 - t0, now() - t1))
bad = sapply(r, inherits, "try-error"); if (any(bad)) stop(sum(bad), " genes failed: ", r[[which(bad)[1]]])
nul = rbindlist(lapply(r, `[[`, 2)); r = rbindlist(lapply(r, `[[`, 1))
stopifnot(nrow(r) == length(unlist(ids[genes])))                              # GEMMA drops filtered SNPs silently
fwrite(nul, file.path(raw, paste0("gemma__", tag, "_null.tsv")), sep = "\t")
fwrite(r, file.path(raw, paste0("gemma__", tag, ".tsv.gz")), sep = "\t", na = "NA", quote = FALSE)
# when the REML search fails (flat likelihood, e.g. K = I with one sample per donor) GEMMA writes l_remle = nan and p_wald = 0
r[is.na(l_remle), p_wald := NA]; if (K > 1) r[is.na(x_l_remle), x_p_wald := NA]; r[is.na(l_mle), p_lrt := NA]; if (K > 1) r[is.na(x_l_mle), x_p_lrt := NA]
cat("failed REML searches:", sum(is.na(r$l_remle)), "of", nrow(r), "\n")
for (t in c("lrt", "score", "wald")) {
  p_int = if (K == 2) r[[paste0("x_p_", t)]] else NA_real_
  fwrite(data.table(r[, .(gene, snp, beta, se)], p = r[[paste0("p_", t)]], p_int = p_int), sub("__wald", paste0("__", t), out), sep = "\t", na = "NA", quote = FALSE)
}
unlink(w, recursive = TRUE)
