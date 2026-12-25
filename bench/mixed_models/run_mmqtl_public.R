# ---- Mixed-model benchmark: mmQTL, binaries of the public pipeline --------------
# Makes: eQTL tests of one simulated scenario with a binary of github.com/RajLabMSSM/mmQTL-pipeline (commit 3ea1ee0), run as
#   its Snakefile runs it, one process per gene. run_mmqtl.R is the adapter of the binary installed on the server; this one
#   differs in the binary, the GRM (gcta), the genotype files (one per condition) and the covariates (regressed out first).
#   bin    dak = scripts/MMQTL26_DAK (default of config.yaml); 26a = scripts/MMQTL26a; v1.5.0 = tools/mmqtl/MMQTL26
#   mode   native = one phenotype, genotype and GRM file per condition, then the meta-analysis (-A random --Han)
#          direct = one phenotype file, every sample is an "individual", GRM = same donor (Z Z'), intercept, condition and
#          cov_* given with -C: the model of suez default
#   extra, comma-separated: subset = genes with subset = 1; epc = the 10 shared expression PCs (G7) as covariates; peer = 10
#          PEER factors per condition (run_PEER_mmQTL.R); fitcov = covariates fitted (-C) instead of regressed out;
#          nocov = no covariates; nohan = without --Han; prep = only write the inputs, print their directory and keep it
# Inputs:  data/<scenario>/ (simulate.R); tools/mmqtl/public_3ea1ee0/scripts; plink2 and gcta 1.94.1 (native).
# Outputs: <out> and a second file (gene, snp, beta, se, p, p_int; beta per ALT allele):
#   native: <out> = random-effect p (Random_Z), *_fixed = fixed-effect p; both carry the fixed-effect beta and se, because
#           mmQTL writes no random-effect estimate. p = 2 pnorm(-|z|), as in collate_mmQTL.R.
#   direct: <out> = p from z = beta / se; *_t = t with n - c - 1 df, GEMMA's own Wald test.
#   out/<scenario>/raw/<name of out>: mmQTL's own columns, with beta, sd and z of each condition (native only).
#   p_int is always NA: mmQTL has no genotype x condition test.
# MMQTL26_DAK ends with a segmentation fault (exit code 139) after it has written its files; the pipeline does not look at
#   the exit code. Here a gene counts if its file is complete; the log gives the number of exit codes != 0 and missing SNPs.
# Differences from the pipeline: -V 100000 (the cis window of all tools here, the pipeline uses 1 Mb), no expression
#   normalisation (the data are normal scores already), covariates and sample files written by this script.
# How to run (on the server, from /path/to/suez_bench):
#   OMP_NUM_THREADS=1 bash scripts/timed.sh G3 mmqtl public_dak 1 \
#     Rscript scripts/run_mmqtl_public.R G3 dak native 1 out/G3/mmqtl__public_dak.tsv.gz [extra]
# ---------------------------------------------------------------------------------
a = commandArgs(TRUE); sc = a[1]; bin = a[2]; mode = a[3]; cores = as.integer(a[4]); out = a[5]
extra = if (length(a) > 5) strsplit(a[6], ",")[[1]]
stopifnot(mode %in% c("native", "direct"), extra %in% c("subset", "epc", "peer", "fitcov", "nocov", "nohan", "prep"), grepl("\\.tsv\\.gz$", out))
suppressPackageStartupMessages({ library(data.table); library(parallel) }); setDTthreads(1)
root = getwd(); pub = file.path(root, "tools/mmqtl/public_3ea1ee0/scripts")
exe = c(dak = file.path(pub, "MMQTL26_DAK"), "26a" = file.path(pub, "MMQTL26a"), v1.5.0 = file.path(root, "tools/mmqtl/MMQTL26"))[[bin]]
gcta = "/path/to/gcta-1.94.1"; stopifnot(file.exists(exe, gcta))
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1)
d = function(f) file.path(root, "data", sc, f)
s = fread(d("samples.tsv")); x = fread(d("expr.tsv.gz")); Y = as.matrix(x[, -1]); rownames(Y) = x[[1]]; stopifnot(identical(colnames(Y), s$sample))
genes = fread(d("genes.tsv")); snps = fread(d("snps.tsv")); if ("subset" %in% extra) genes = genes[subset == 1]
X = as.matrix(s[, grep("^cov_", names(s)), with = FALSE]); if (!ncol(X) || "nocov" %in% extra) X = matrix(0, nrow(s), 0)
if ("epc" %in% extra) { e = fread(d("epcs.tsv")); X = cbind(X, as.matrix(e[match(s$sample, e$sample), -1])) }
sh = function(cmd, args) if (system2(cmd, args, stdout = FALSE, stderr = FALSE) != 0) stop(paste(c(cmd, args), collapse = " "))

dir.create("work", FALSE); w = tempfile(sprintf("mmqtlpub_%s_%s_%s_", sc, bin, mode), file.path(root, "work")); dir.create(w); setwd(w)
tab = function(x, f, ...) fwrite(as.data.table(x), f, sep = "\t", quote = FALSE, ...)
direct = mode == "direct"; conds = sort(unique(s$condition)); chrs = unique(genes$chr); donors = fread(d("geno.fam"), header = FALSE)[[2]]
if (direct) {
  s[, id := sample]; sets = list(seq_len(nrow(s))); if (length(conds) > 1) X = cbind(X, sapply(conds[-1], function(k) +(s$condition == k)))
  x = fread(d("geno.tsv.gz")); G = as.matrix(x[, -1]); rownames(G) = x[[1]]
  for (ch in chrs) { j = which(snps$chr == ch); g = G[j, s$donor]; colnames(g) = s$sample
    genio::write_plink(paste0("geno1_chr", ch), g, bim = data.frame(chr = ch, id = snps$snp[j], posg = 0, pos = snps$pos[j], alt = snps$alt[j], ref = snps$ref[j]),
                       fam = data.frame(fam = s$sample, id = s$sample, pat = 0, mat = 0, sex = 0, pheno = -9), verbose = FALSE) }
  if (anyDuplicated(s$donor)) tab(+outer(s$donor, s$donor, "=="), "grm1", col.names = FALSE)
  rm(G)
} else {                                         # samples in the order of the donors in the .fam file
  s[, id := donor]; sets = lapply(conds, function(k) { i = which(s$condition == k); i[order(match(s$donor[i], donors))] })
  for (k in seq_along(sets)) {
    dn = s$donor[sets[[k]]]; stopifnot(!anyDuplicated(dn)); tab(data.table(dn, dn), "keep", col.names = FALSE); g = paste0("geno", k)
    sh("plink2", c("--bfile", d("geno"), "--keep", "keep", "--maf", .01, "--make-bed", "--keep-allele-order", "--threads", 1, "--out", g))
    sh("plink2", c("--bfile", g, "--maf", .05, "--make-bed", "--keep-allele-order", "--threads", 1, "--out", "gcta_in"))
    sh(gcta, c("--bfile", "gcta_in", "--autosome", "--maf", .05, "--make-grm", "--out", paste0("grm", k), "--thread-num", 1))
    sh("Rscript", c(file.path(pub, "process_GRM.R"), "--prefix", paste0("grm", k))); file.rename(paste0("grm", k, ".tsv"), paste0("grm", k))
    stopifnot(identical(fread(paste0(g, ".fam"), header = FALSE)[[2]], dn), identical(fread(paste0("grm", k, ".grm.id"), header = FALSE)[[2]], dn))
    for (ch in chrs) sh("plink2", c("--bfile", g, "--chr", ch, "--make-bed", "--keep-allele-order", "--threads", 1, "--out", paste0(g, "_chr", ch)))
  }
}
fit = direct || "fitcov" %in% extra
for (k in seq_along(sets)) {
  i = sets[[k]]; y = Y[, i, drop = FALSE]; x = X[i, , drop = FALSE]
  if ("peer" %in% extra) {                       # the model of run_PEER_mmQTL.R; factors without the intercept column
    m = peer::PEER(); peer::PEER_setNk(m, 10); peer::PEER_setPhenoMean(m, t(y)); peer::PEER_setPriorAlpha(m, .001, .01); peer::PEER_setPriorEps(m, .1, 10)
    peer::PEER_setNmax_iterations(m, 1000); invisible(capture.output(peer::PEER_update(m))); x = cbind(x, peer::PEER_getX(m)); stopifnot(!anyNA(x))
  }
  if (fit) tab(cbind(1, x), paste0("cov", k), col.names = FALSE) else if (ncol(x)) y = limma::removeBatchEffect(y, covariates = x)
  colnames(y) = s$id[i]; tab(data.table(Gene = rownames(y), y), paste0("phe", k))
}
K = seq_along(sets); path = function(x) file.path(w, x); writeLines(path(paste0("phe", K)), "P"); writeLines(if (file.exists("grm1")) path(paste0("grm", K)) else "NA", "R")
for (ch in chrs) writeLines(path(paste0("geno", K, "_chr", ch)), paste0("Z", ch))
if (fit) writeLines(path(paste0("cov", K)), "C")
tab(genes[, .(chr, start, end, gene)], "anno", col.names = FALSE)
rm(Y); invisible(gc())
opt = c("-b", "-P", "P", "-R", "R", "-a", "anno", "-A", "random", "--eQTL_number", 1, "-V", "100000", if (fit) c("-C", "C"),
        if (direct) c("-B", "100000"), if (!"nohan" %in% extra) "--Han")   # --Han last: it is read only if no value follows; -B: meta-analysis only
if ("prep" %in% extra) { cat(w, "\n", paste(opt, collapse = " "), "\n"); quit(save = "no") }

t0 = proc.time()[["elapsed"]]
one = function(i) {
  g = genes$gene[i]; log = paste0(g, ".log")
  rc = system2(exe, c("-Z", paste0("Z", genes$chr[i]), "-gene", g, opt), stdout = log, stderr = log); f = file.path(g, "test_peak_1_statistical_signal")
  if (!file.exists(f) || file.size(f) == 0) return(data.table(gene = g, failed = paste(rc, tail(readLines(log, warn = FALSE), 1))))
  r = fread(f, colClasses = list(character = "Allele")); unlink(c(g, log), recursive = TRUE); data.table(gene = g, rc = rc, r)
}
r = rbindlist(mclapply(seq_len(nrow(genes)), one, mc.cores = cores, mc.preschedule = FALSE), fill = TRUE)
setwd(root)
if ("failed" %in% names(r)) { print(head(r[!is.na(failed), .(gene, failed)], 20)); cat("failed genes", sum(!is.na(r$failed)), "\n"); r = r[is.na(failed)][, failed := NULL] }
cat(sprintf("mmqtl_s %.1f genes %d tests %d expected %d; genes with exit code != 0: %d\n", proc.time()[["elapsed"]] - t0, uniqueN(r$gene), nrow(r),
            sum(snps$gene %in% genes$gene), uniqueN(r[rc != 0, gene])))
cat("NaN in fixed_z:", sum(is.na(r$fixed_z)), "in Random_Z:", sum(is.na(r$Random_Z)), "\n"); r[, rc := NULL]   # kept as NA (n_na in metrics.R)
stopifnot(r$Allele == snps$alt[match(r$Variant, snps$snp)], snps$gene[match(r$Variant, snps$snp)] == r$gene)
r = r[order(match(gene, genes$gene), match(Variant, snps$snp))]
r[fixed_sd == 0, c("fixed_beta", "fixed_sd", "fixed_z", "Random_Z") := NA]    # mmQTL writes 0 when a SNP was not tested
write = function(p, f) fwrite(r[, .(gene, snp = Variant, beta = fixed_beta, se = fixed_sd, p = p, p_int = NA_real_)], f, sep = "\t", na = "NA", quote = FALSE)
second = function(x) sub("\\.tsv\\.gz$", paste0("_", x, ".tsv.gz"), out)
pz = function(z) 2 * pnorm(-abs(z))
if (direct) { write(pz(r$fixed_z), out); write(2 * pt(-abs(r$fixed_z), nrow(X) - ncol(X) - 2), second("t"))   # - 2: intercept and SNP
} else { write(pz(r$Random_Z), out); write(pz(r$fixed_z), second("fixed")) }
dir.create(file.path("out", sc, "raw"), FALSE); fwrite(r, file.path("out", sc, "raw", basename(out)), sep = "\t")
unlink(w, recursive = TRUE)
