# ---- Mixed-model benchmark: input files for the linear-model tools ----------------
# Makes: the phenotype, covariate and genotype files that QTLtools and tensorQTL both read, for one way (mode) of
#   handling repeated samples of a donor. Neither tool has a random effect for the donor. Modes:
#   one    one sample per donor (the first condition the donor has); eQTL only
#   naive  every sample as if it came from a different donor, genotypes repeated; condition dummies as covariates (eQTL)
#          or as interaction term (tensorQTL only)
#   mean   one value per donor: eQTL on the mean of the donor's samples; interaction on within-donor contrasts (2 conditions:
#          c2 - c1; more: each condition minus the mean of the others, one run each, Bonferroni over them). Unbalanced (G4):
#          means of the residuals on condition; no interaction. Not rank-normalised again, so effects keep the units of truth.
#   <mode>_pc   the same + 10 expression PCs as covariates (naive: epcs.tsv when it exists; mean: PCs of the means and
#               of each contrast)
#   pb_<mode>   C scenarios: the same on pseudobulk (pb_expr.tsv.gz)
#   Fixed covariates cov_* are always used, except for contrasts, where a donor-level covariate cancels out.
# Inputs:  data/<scenario>/ (simulate.R); bgzip and tabix in tools/qtltools_env.
# Outputs: in_lm/<scenario>/<mode>/: geno.vcf.gz (one column per sample or donor, ALT counts as GT), donors.tsv (column, donor),
#   eqtl.bed.gz + eqtl.cov, int<k>.bed.gz + int<k>.cov (mean), interaction.tsv + naive_int.cov (naive). A missing .cov = none.
# How to run (on the server, from /path/to/suez_bench; run_lm_tools.sh does it for every scenario):
#   Rscript scripts/prep_lm.R <scenario> <mode>
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table)); setDTthreads(1)
a = commandArgs(TRUE); sc = a[1]; mode = a[2]; design = sub("_pc$", "", sub("^pb_", "", mode)); npc = if (grepl("_pc$", mode)) 10 else 0
stopifnot(design %in% c("one", "naive", "mean"), grepl("^C", sc) == grepl("^pb_", mode))
D = file.path("data", sc); O = file.path("in_lm", sc, mode); unlink(O, recursive = TRUE); dir.create(O, recursive = TRUE)
bin = "tools/qtltools_env/bin/"; pb = if (grepl("^C", sc)) "pb_" else ""
mat = function(f) { x = fread(f); m = as.matrix(x[, -1]); rownames(m) = x[[1]]; m }
s = fread(sprintf("%s/%ssamples.tsv", D, pb)); Y = mat(sprintf("%s/%sexpr.tsv.gz", D, pb)); stopifnot(identical(colnames(Y), s$sample))
G = mat(file.path(D, "geno.tsv.gz")); snps = fread(file.path(D, "snps.tsv")); stopifnot(identical(rownames(G), snps$snp), s$donor %in% colnames(G))
genes = fread(file.path(D, "genes.tsv"))[match(rownames(Y), gene)]; stopifnot(!is.na(genes$gene))
covs = as.matrix(as.data.frame(s)[grep("^cov_", names(s))]); K = uniqueN(s$condition)
dummies = function(cond) { f = factor(cond); if (nlevels(f) < 2) matrix(0, length(cond), 0) else { m = model.matrix(~ f)[, -1, drop = FALSE]; colnames(m) = levels(f)[-1]; m } }
pcs = function(Y, X) { e = svd(t(lm.fit(cbind(1, X), t(Y))$residuals), nu = 0, nv = npc)$v * sqrt(ncol(Y)); colnames(e) = paste0("epc", 1:npc); e }
bgzip = function(f, type) stopifnot(system(paste0(bin, "bgzip -f ", f, " && ", bin, "tabix -f -p ", type, " ", f, ".gz")) == 0)
put = function(name, Y, X, ids) {                             # one phenotype matrix (genes x ids) with its covariates (ids x p)
  b = data.table(`#chr` = genes$chr, start = genes$start - 1L, end = genes$end, pid = genes$gene, gid = genes$gene, strand = "+")
  b = cbind(b, setnames(as.data.table(signif(Y, 9)), ids))[order(`#chr`, start)]
  fwrite(b, f <- file.path(O, paste0(name, ".bed")), sep = "\t"); bgzip(f, "bed"); put_cov(name, X, ids)
}
put_cov = function(name, X, ids) if (ncol(X)) {
  q = qr(cbind(1, X)); X = X[, sort(q$pivot[seq_len(q$rank)])[-1] - 1, drop = FALSE]                  # drop collinear columns
  fwrite(cbind(id = colnames(X), setnames(as.data.table(t(signif(X, 9))), ids)), file.path(O, paste0(name, ".cov")), sep = "\t")
}
none = function(n) matrix(0, n, 0)
if (design == "naive") {
  ids = s$sample; donors = s$donor; C = dummies(s$condition); stopifnot(K > 1)
  pc = if (!npc) none(length(ids)) else if (file.exists(f <- file.path(D, "epcs.tsv"))) { e = fread(f); stopifnot(identical(e$sample, ids)); as.matrix(e[, -1]) } else pcs(Y, C)
  put("eqtl", Y, cbind(C, covs, pc), ids); put_cov("naive_int", cbind(covs, pc), ids)
  fwrite(data.table(id = ids, C), file.path(O, "interaction.tsv"), sep = "\t")
} else {
  i = which(!duplicated(s$donor)); ids = donors = s$donor[i]; X = covs[i, , drop = FALSE]
  if (design == "one") { M = Y[, i]; X = cbind(dummies(s$condition[i]), X) } else {
    balanced = all(table(s$donor, s$condition) == 1)
    R = if (balanced || K == 1) Y else t(lm.fit(cbind(1, dummies(s$condition)), t(Y))$residuals)
    Z = sapply(ids, function(d) as.numeric(s$donor == d)); M = R %*% sweep(Z, 2, colSums(Z), "/")
    if (balanced && K > 1) {
      y = lapply(sort(unique(s$condition)), function(k) { j = which(s$condition == k); Y[, j[match(ids, s$donor[j])]] })
      d = if (K == 2) list(y[[2]] - y[[1]]) else lapply(y, function(v) (v * K - Reduce(`+`, y)) / (K - 1))
      for (k in seq_along(d)) put(paste0("int", k), d[[k]], if (npc) pcs(d[[k]], none(length(ids))) else none(length(ids)), ids)
    }
  }
  if (npc) X = cbind(X, pcs(M, X))
  put("eqtl", M, X, ids)
}
fwrite(data.table(id = ids, donor = donors), file.path(O, "donors.tsv"), sep = "\t")
v = data.table(`#CHROM` = snps$chr, POS = snps$pos, ID = snps$snp, REF = snps$ref, ALT = snps$alt, QUAL = ".", FILTER = "PASS", INFO = ".", FORMAT = "GT")
gt = c("0/0", "0/1", "1/1"); v = cbind(v, setnames(as.data.table(matrix(gt[G[, donors] + 1L], nrow(G))), ids)); stopifnot(!anyNA(v))
f = file.path(O, "geno.vcf")
writeLines(c("##fileformat=VCFv4.2", paste0("##contig=<ID=", unique(snps$chr), ">"), '##FILTER=<ID=PASS,Description="ok">', '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'), f)
fwrite(v[order(`#CHROM`, POS)], f, sep = "\t", append = TRUE, col.names = TRUE, quote = FALSE); bgzip(f, "vcf")
cat(sc, mode, "columns", length(ids), "genes", nrow(Y), "SNPs", nrow(G), "\n")
