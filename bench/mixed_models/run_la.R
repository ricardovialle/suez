# ---- Mixed-model benchmark: local-ancestry eQTL adapter (suez and Tractor) --------
# Makes: per-ancestry eQTL tests of one admixed scenario with one tool.
#   suez        default kernel (same donor), all samples, normalization_approach = "none"; files read by read_tractor()
#   tractor     the official run_tractor.R --method linear, unchanged, run once per gene on the gene's SNPs (it takes one
#               phenotype per run and has no cis window)
#   tractor_lm  Tractor's model, lm(y ~ LA + G + covariates), written here for the large calibration runs only;
#               tractor_validation.R checks that it equals the official output
#   design (Tractor only): all = every sample is a row (naive for repeated donors, condition as covariate);
#               mean = one row per donor, mean of its samples after centring each condition
# Inputs:  data/<scenario>/ (simulate_la.R); lib/fix (or SUEZ_LIB); tools/Tractor/scripts/run_tractor.R.
# Outputs: <out>, one row per gene x SNP x ancestry: the common columns gene, snp, beta, se, p, p_int, then anc, af, laprop;
#   suez adds p_joint, p_het, p_int_joint, df, l0, l_geno, beta_int, se_int; Tractor adds n, la_beta, la_p.
#   beta is per ALT allele on that ancestry's haplotypes. Tractor rounds beta (6 decimals) and se (4); p is not rounded.
# How to run (on the server, from /path/to/suez_bench):
#   Rscript scripts/run_la.R <scenario> <suez|tractor|tractor_lm> <all|mean> <cov|none> <cores> <out> [first n genes]
#   e.g. bash scripts/timed.sh LA2_one tractor all_cov 1 Rscript scripts/run_la.R LA2_one tractor all cov 1 out/LA2_one/tractor__all_cov.tsv.gz
# ---------------------------------------------------------------------------------
a = commandArgs(TRUE); sc = a[1]; tool = a[2]; design = a[3]; cv = a[4]; cores = as.integer(a[5]); out = a[6]
stopifnot(tool %in% c("suez", "tractor", "tractor_lm"), design %in% c("all", "mean"), cv %in% c("cov", "none"))
suppressPackageStartupMessages({ library(data.table); library(suez, lib.loc = Sys.getenv("SUEZ_LIB", "/path/to/suez_bench/lib/fix")); library(doMC) })
setDTthreads(1); options(readr.num_threads = 1); registerDoMC(cores); set.seed(1)
f = function(x) file.path("data", sc, x)
dir.create("out/tmp", FALSE); Sys.setenv(TMPDIR = normalizePath("out/tmp"))   # also for run_tractor.R's own R session
genes = fread(f("genes.tsv")); if (length(a) > 6) genes = genes[seq_len(as.integer(a[7]))]
s = fread(f("samples.tsv")); e = fread(f("expr.tsv.gz")); Y = as.matrix(e[, -1]); rownames(Y) = e$gene; Y = Y[genes$gene, , drop = FALSE]
stopifnot(identical(colnames(Y), s$sample)); snps = fread(f("snps.tsv"))
X = if (cv == "cov") as.matrix(s[, grep("^cov_", names(s)), with = FALSE])

t0 = proc.time()[["elapsed"]]
la = read_tractor(f("la")); anc = names(la$dosage); k = length(anc)
cat(sprintf("read_s %.2f\n", proc.time()[["elapsed"]] - t0)); t0 = proc.time()[["elapsed"]]

if (tool == "suez") {
  r = map_interaction_qtl(Y, NULL, data.frame(geneid = genes$gene, chr = genes$chr, left = genes$start, right = genes$end), la$snploc,
                          data.frame(individual = s$donor, condition = s$condition), normalization_approach = "none",
                          permutation_approach = "none", cisdist = 1e5, local_ancestry = la, covariates = X)
  two = !is.null(r[["beta_interact_anc0"]])
  res = rbindlist(lapply(anc, function(b) { v = function(x) r[[paste0(x, b)]]
    data.table(gene = r$gene, snp = r$cis_snp, beta = v("beta_"), se = v("se_"), p = v("p_"), p_int = if (two) v("p_interact_") else NA_real_,
               anc = b, af = v("af_"), laprop = v("laprop_"), p_joint = r$p_geno, p_het = r$p_het, p_int_joint = r$p_interact, df = r$df_geno,
               l0 = r$l0, l_geno = r$l_geno,
               beta_int = if (two) v("beta_interact_") else NA_real_, se_int = if (two) v("se_interact_") else NA_real_) }))
} else {
  if (design == "all") { id = s$sample; don = s$donor; two = length(unique(s$condition)) > 1; if (two) X = cbind(X, condition = s$condition)
  } else {
    Y = Y - t(apply(Y, 1, function(y) ave(y, s$condition)))
    don = id = unique(s$donor); Y = t(rowsum(t(Y), s$donor, reorder = FALSE) / as.vector(table(s$donor)[don])); X = X[match(don, s$donor), , drop = FALSE]
  }
  # donors without a phenotype stay in the files when there is one row per donor, as in a real Tractor run
  if (anyDuplicated(don) == 0) { extra = setdiff(colnames(la$dosage[[1]]), don); cols = c(don, extra); cid = c(id, extra)
    if (all(id != don)) cid = cols } else { cols = don; cid = id }
  pid = cid[seq_along(don)]
  one = function(g) {
    j = which(snps$gene == genes$gene[g]); y = Y[g, ]
    if (tool == "tractor") {
      td = tempfile("tractor_", "out/tmp"); dir.create(td); on.exit(unlink(td, recursive = TRUE))
      meta = data.table(CHROM = snps$chr[j], POS = snps$pos[j], ID = snps$snp[j], REF = "A", ALT = "G")
      for (b in anc) for (type in c("dosage", "hapcount")) {
        m = la[[type]][[b]][j, cols, drop = FALSE]; colnames(m) = cid
        fwrite(cbind(meta, m), sprintf("%s/g.%s.%s.txt.gz", td, b, type), sep = "\t")
      }
      fwrite(data.table(IID = pid, y = y, X), file.path(td, "pheno.tsv"), sep = "\t")
      o = file.path(td, "out.tsv"); t1 = proc.time()[["elapsed"]]
      log = system2("Rscript", c("tools/Tractor/scripts/run_tractor.R", "--hapdose", file.path(td, "g"), "--phenofile", file.path(td, "pheno.tsv"),
        "--covarcollist", if (is.null(X)) "none" else paste(colnames(X), collapse = ","), "--method linear --nthreads 1 --output", o), stdout = TRUE, stderr = TRUE); secs = proc.time()[["elapsed"]] - t1
      if (!file.exists(o)) stop("run_tractor.R failed for ", genes$gene[g], ": ", paste(tail(log, 5), collapse = " | "))
      z = as.data.frame(fread(o)); stopifnot(z$ID == snps$snp[j])
      v = function(x, b) { q = z[[paste0(x, "_", b)]]; if (is.null(q)) NA_real_ else as.numeric(q) }
      rbindlist(lapply(anc, function(b) data.table(gene = genes$gene[g], snp = z$ID, beta = v("beta", b), se = v("se", b), p = v("pval", b), p_int = NA_real_,
        anc = b, af = v("AF", b), laprop = v("LAprop", b), n = z$N, la_beta = v("LAeff", b), la_p = v("LApval", b), tool_s = secs)))
    } else rbindlist(lapply(j, function(i) {
      h = sapply(la$hapcount, function(m) m[i, don]); d = sapply(la$dosage, function(m) m[i, don]); M = cbind(1, h[, -k], d, X)
      q = .lm.fit(M, y); r = q$rank; co = se = rep(NA_real_, ncol(M)); o = seq_len(r); pv = q$pivot[o]; df = length(y) - r
      co[pv] = q$coefficients[o]; se[pv] = sqrt(diag(chol2inv(q$qr[o, o, drop = FALSE])) * sum(q$residuals^2) / df)
      p = 2 * pt(-abs(co / se), df); G = k + 1:k; H = c(2:k, NA)
      data.table(gene = genes$gene[g], snp = snps$snp[i], beta = co[G], se = se[G], p = p[G], p_int = NA_real_, anc = anc,
                 af = colSums(d) / colSums(h), laprop = colSums(h) / sum(h), n = length(y), la_beta = co[H], la_p = p[H])
    }))
  }
  l = parallel::mclapply(seq_len(nrow(genes)), one, mc.cores = cores, mc.preschedule = tool != "tractor")
  bad = vapply(l, inherits, NA, "try-error"); if (any(bad)) stop(sum(bad), " genes failed: ", l[[which(bad)[1]]])
  res = rbindlist(l)
  if (tool == "tractor") { cat(sprintf("time inside run_tractor.R, all genes: %.1f s\n", sum(unique(res[, .(gene, tool_s)])$tool_s))); res[, tool_s := NULL] }
}
cat(sprintf("test_s %.2f tests %d\n", proc.time()[["elapsed"]] - t0, uniqueN(res, by = c("gene", "snp"))))
fwrite(res, out, sep = "\t", na = "NA", quote = FALSE)
