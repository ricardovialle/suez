# ---- Mixed-model benchmark: mmQTL -----------------------------------------------
# Makes: mmQTL 1.5.0 eQTL tests of one simulated scenario, one process per gene, in one of three modes:
#   native      as documented: one phenotype file, GRM and covariate file per condition, then the meta-analysis
#               (-A random --Han, the options of the lab's run_mmQTL.R; -B stays at its default of 3 Mb)
#   direct      one phenotype file, every sample is an "individual", GRM = same donor (Z Z'): the model of suez default
#   direct_grm  the same with the donor GRM expanded to samples (G5): the model of suez grm
#   extra, comma-separated: epc = 10 expression PCs as covariates (G7); pb = pseudobulk (C*); subset = genes with
#   subset = 1; chrom = one genotype file per chromosome, as the README advises: use it for timing. The default is one
#   file per gene with the same SNPs mmQTL would use, which gives identical output with less reading
# Inputs:  data/<scenario>/ (simulate.R); tools/mmqtl/MMQTL26 (copy of the lab's binary).
# Outputs: <out> and a second file (gene, snp, beta, se, p, p_int; beta per ALT allele):
#   native: <out> = random-effect p (Random_Z); *_fixed = fixed-effect p. Both carry the fixed-effect beta and se, because
#           mmQTL gives no random-effect estimate. With 1 or 2 conditions mmQTL sets Random_Z = fixed_z: same p in both.
#   direct: <out> = normal p of z = beta / se, as the lab's collate_mmQTL.R does; *_t = t with n - c - 1 df, which is
#           GEMMA's own p_wald (mmQTL computes it and then drops it).
#   out/<scenario>/raw/<name of out>: mmQTL's own columns (native only: beta, sd, z of each condition).
#   p_int is always NA: mmQTL has no genotype x condition test.
# mmQTL does not match the GRM and the covariates by name, it only checks the number of rows: here both are written for
#   exactly the individuals of each phenotype file, in .fam order. Covariates: intercept, cov_*, (direct) condition.
# How to run (on the server, from /path/to/suez_bench):
#   OMP_NUM_THREADS=1 bash scripts/timed.sh G3 mmqtl native 2 Rscript scripts/run_mmqtl.R G3 native 2 out/G3/mmqtl__native.tsv.gz [extra]
# ---------------------------------------------------------------------------------
a = commandArgs(TRUE); sc = a[1]; mode = a[2]; cores = as.integer(a[3]); out = a[4]
extra = if (length(a) > 4) strsplit(a[5], ",")[[1]]
stopifnot(mode %in% c("native", "direct", "direct_grm"), extra %in% c("epc", "pb", "subset", "chrom"), grepl("\\.tsv\\.gz$", out))
suppressPackageStartupMessages({ library(data.table); library(parallel) }); setDTthreads(cores)
root = getwd(); bin = file.path(root, "tools/mmqtl/MMQTL26"); stopifnot(file.exists(bin))
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
d = function(f) file.path("data", sc, f)
mat = function(f) { x = fread(d(f)); m = as.matrix(x[, -1]); rownames(m) = x[[1]]; m }
pre = if ("pb" %in% extra) "pb_" else ""
s = fread(d(paste0(pre, "samples.tsv"))); Y = mat(paste0(pre, "expr.tsv.gz")); G = mat("geno.tsv.gz")
stopifnot(identical(colnames(Y), s$sample), !anyNA(G), !anyNA(Y))
genes = fread(d("genes.tsv")); snps = fread(d("snps.tsv")); stopifnot(identical(snps$snp, rownames(G)))
if ("subset" %in% extra) genes = genes[subset == 1]
X = cbind(rep(1, nrow(s)), as.matrix(as.data.frame(s)[, grep("^cov_", names(s)), drop = FALSE]))
if ("epc" %in% extra) { e = fread(d("epcs.tsv")); X = cbind(X, as.matrix(e[match(s$sample, e$sample), -1])) }
kin = if (mode != "direct") { if (file.exists(d("kinship.tsv"))) mat("kinship.tsv") else {   # else as gemma -gk 2
  Z = scale(t(G)); tcrossprod(Z) / ncol(Z) } }

# one data set = one condition (native) or everything (direct); id = individual in the .fam file
dir.create("work", FALSE); w = tempfile(sprintf("mmqtl_%s_%s_", sc, mode), file.path(root, "work")); dir.create(w)
direct = mode != "native"; conds = sort(unique(s$condition))
s[, id := if (direct) sample else donor]; ids = if (direct) s$id else colnames(G)
sets = if (direct) list(seq_len(nrow(s))) else lapply(conds, function(k) { i = which(s$condition == k); i[order(match(s$id[i], ids))] })
stopifnot(!anyNA(match(s$id, ids)), !sapply(sets, function(i) anyDuplicated(s$id[i])))
if (direct && length(conds) > 1) X = cbind(X, sapply(conds[-1], function(k) +(s$condition == k)))
tab = function(x, f, ...) fwrite(as.data.table(x), file.path(w, f), sep = "\t", quote = FALSE, scipen = 99, ...)
for (k in seq_along(sets)) {
  i = sets[[k]]; dn = s$donor[i]; y = Y[, i, drop = FALSE]; colnames(y) = s$id[i]
  tab(data.table(gene = rownames(y), y), paste0("phe", k)); tab(X[i, , drop = FALSE], paste0("cov", k), col.names = FALSE)
  K = if (mode == "direct") +outer(dn, dn, "==") else kin[dn, dn]
  if (mode != "direct" || anyDuplicated(dn)) tab(K, paste0("grm", k), col.names = FALSE)     # Z Z' = I needs no kernel
}
bed = function(g, f) {                                       # A1 = ALT; bits per genotype: 2 -> 00, 1 -> 10, 0 -> 11
  v = matrix(c(3L, 2L, 0L)[g + 1L], nrow(g)); v = cbind(v, matrix(0L, nrow(g), -ncol(g) %% 4))
  j = seq(1, ncol(v), 4); b = v[, j, drop = FALSE] + 4L * v[, j + 1, drop = FALSE] + 16L * v[, j + 2, drop = FALSE] + 64L * v[, j + 3, drop = FALSE]
  writeBin(c(as.raw(c(0x6c, 0x1b, 1)), as.raw(t(b))), file.path(w, paste0(f, ".bed")))
}
geno_file = function(j, f) { f = as.character(f)    # SNPs j as PLINK files f, and the list file G<f> for -Z
  bed(G[j, if (direct) s$donor else ids, drop = FALSE], f)
  tab(snps[j, .(chr, snp, 0, pos, alt, ref)], paste0(f, ".bim"), col.names = FALSE)
  tab(data.table(ids, ids, 0, 0, 0, -9), paste0(f, ".fam"), col.names = FALSE)
  writeLines(rep(f, length(sets)), file.path(w, paste0("G", f)))
}
chrom = "chrom" %in% extra; covwin = if (direct) 1e5 else 3e6
if (chrom) for (ch in unique(genes$chr)) geno_file(which(snps$chr == ch), ch)
kk = seq_along(sets); writeLines(paste0("phe", kk), file.path(w, "P")); writeLines(paste0("cov", kk), file.path(w, "C"))
writeLines(ifelse(file.exists(file.path(w, paste0("grm", kk))), paste0("grm", kk), "NA"), file.path(w, "R"))
tab(genes[, .(chr, start, end, gene)], "anno", col.names = FALSE)
rm(Y); invisible(gc())

setwd(w); t0 = proc.time()[["elapsed"]]
opt = c("-b", "-P", "P", "-C", "C", "-R", "R", "-a", "anno", "-A", "random", "--eQTL_number", 0, "-V", "100000", "--Han",
        if (direct) c("-B", "100000"))    # strings: atoi("1e+05") is 1; -B only matters for the meta-analysis
one = function(i) {
  g = genes$gene[i]; log = paste0(g, ".log")
  gf = if (chrom) genes$chr[i] else paste0("r", i)
  if (!chrom) geno_file(snps[, which(chr == genes$chr[i] & pos >= genes$start[i] - covwin & pos <= genes$end[i] + covwin)], gf)
  rc = system2(bin, c(opt, "-Z", paste0("G", gf), "-gene", g), stdout = log, stderr = log)
  if (!chrom) unlink(paste0(c("G", "", "", ""), gf, c("", ".bed", ".bim", ".fam")))
  f = file.path(g, "test_peak_1_statistical_signal")
  if (rc != 0 || !file.exists(f)) return(data.table(gene = g, failed = paste(rc, tail(readLines(log, warn = FALSE), 1))))
  r = fread(f, colClasses = list(character = "Allele")); unlink(c(g, log), recursive = TRUE); data.table(gene = g, r)
}
r = rbindlist(mclapply(seq_len(nrow(genes)), one, mc.cores = cores, mc.preschedule = FALSE), fill = TRUE)
setwd(root)
if ("failed" %in% names(r)) { print(head(r[!is.na(failed), .(gene, failed)], 20)); cat("failed genes", sum(!is.na(r$failed)), "\n"); r = r[is.na(failed)][, failed := NULL] }
cat(sprintf("mmqtl_s %.1f genes %d tests %d\n", proc.time()[["elapsed"]] - t0, uniqueN(r$gene), nrow(r)))
stopifnot(r$Allele == snps$alt[match(r$Variant, snps$snp)], snps$gene[match(r$Variant, snps$snp)] == r$gene)
r = r[order(match(gene, genes$gene), match(Variant, snps$snp))]
r[fixed_sd == 0, c("fixed_beta", "fixed_sd", "fixed_z", "Random_Z") := NA]    # mmQTL writes 0 when a SNP was not tested
write = function(p, f) fwrite(r[, .(gene, snp = Variant, beta = fixed_beta, se = fixed_sd, p = p, p_int = NA_real_)], f, sep = "\t", na = "NA", quote = FALSE)
second = function(x) sub("\\.tsv\\.gz$", paste0("_", x, ".tsv.gz"), out)
pz = function(z) 2 * pnorm(-abs(z))
if (direct) { write(pz(r$fixed_z), out); write(2 * pt(-abs(r$fixed_z), nrow(X) - ncol(X) - 1), second("t"))
} else {
  write(pz(r$Random_Z), out); write(pz(r$fixed_z), second("fixed"))
  dir.create(file.path("out", sc, "raw"), FALSE); fwrite(r, file.path("out", sc, "raw", basename(out)), sep = "\t")
}
unlink(w, recursive = TRUE)
