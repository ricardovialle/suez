# ---- Mixed-model benchmark: check of QTLtools and tensorQTL ------------------------
# Makes: (1) agreement of the two tools with each other on every pair and with R's lm() on random pairs, where lm() starts from
#   data/ with its own formula and so also checks prep_lm.R; (2) gene-level false positives and power of the permutation passes.
# Inputs:  data/<scenario>/, out/<scenario>/{qtltools,tensorqtl}__<mode>.tsv.gz, out/<scenario>/perm/, G7 PCs from in_lm/.
# Outputs: out/lm_tools_check.tsv: scenario, mode, a, b, quantity (p, p_int: |difference| of -log10 p; beta, se: relative to se),
#            n, max_diff, median_diff. b = lm_two_step: what QTLtools cis computes with covariates (its source,
#            cis_initilization.cpp:61 and cis_nominal_pass.cpp:85): the phenotype is residualised on the covariates, the genotype
#            is not, and the test uses n - 2 degrees of freedom; the same as lm when there are no covariates
#          out/lm_tools_perm.tsv: scenario, tool, mode, set, type, metric (gene_fpr, power_nominal: p_beta < 0.05;
#            power_matched: 5% quantile of the null genes; r and max |diff| of -log10 p_beta between the tools), value, n_genes
# How to run (on the server, from /path/to/suez_bench; no scenario = all with results):
#   Rscript scripts/check_lm_tools.R [scenario ...]
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table)); setDTthreads(1); NPAIR = 200
mat = function(f) { x = fread(f); m = as.matrix(x[, -1]); rownames(m) = x[[1]]; m }
nl = function(p) -log10(pmax(p, 1e-300))
cmp = function(x, y, a, b) rbindlist(lapply(c("p", "p_int", "beta", "se"), function(k) {
  u = as.numeric(x[[k]]); v = as.numeric(y[[k]]); d = if (k %in% c("beta", "se")) abs(u - v) / as.numeric(y$se) else abs(nl(u) - nl(v))
  if (all(is.na(d))) return(NULL)
  data.table(a, b, quantity = k, n = sum(!is.na(d)), max_diff = signif(max(d, na.rm = TRUE), 3), median_diff = signif(median(d, na.rm = TRUE), 3)) }))
lm_ref = function(sc, mode, pairs, two_step = FALSE) {                          # p, beta, se, p_int per pair from the raw files
  D = file.path("data", sc); pb = if (grepl("^C", sc)) "pb_" else ""; pc = grepl("_pc$", mode); design = sub("_pc$", "", sub("^pb_", "", mode))
  s = as.data.frame(fread(sprintf("%s/%ssamples.tsv", D, pb))); Y = mat(sprintf("%s/%sexpr.tsv.gz", D, pb)); G = mat(file.path(D, "geno.tsv.gz"))
  covs = grep("^cov_", names(s), value = TRUE); K = length(unique(s$condition)); bal = all(table(s$donor, s$condition) == 1)
  getpc = function(name) { x = mat(sprintf("in_lm/%s/%s/%s.cov", sc, mode, name)); t(x[grep("^epc", rownames(x)), , drop = FALSE]) }
  form = function(y, rhs) as.formula(paste(y, "~", paste(c("1", rhs), collapse = " + ")))
  tt = function(y, covs, d) { if (two_step) { d[[y]] = residuals(lm(form(y, covs), d)); covs = NULL }
    summary(lm(form(y, c("g", covs)), d))$coefficients["g", ] }
  rbindlist(lapply(seq_len(nrow(pairs)), function(j) {
    s$y = Y[pairs$gene[j], ]; s$g = G[pairs$snp[j], s$donor]; s$cond = factor(s$condition); pi = NA; X = NULL
    if (design == "naive") {
      d = s; if (pc) { X = getpc("eqtl")[d$sample, ]; d = cbind(d, X) }
      e = tt("y", c("cond", covs, colnames(X)), d); m = summary(lm(form("y", c("g * cond", covs, colnames(X))), d))$coefficients
      pi = min(1, min(m[grep("^g:", rownames(m)), 4]) * (K - 1))
    } else {
      if (design == "one") { d = s[!duplicated(s$donor), ]; d$cond = factor(d$condition) }
      else { if (!bal && K > 1) s$y = residuals(lm(y ~ cond, s)); d = s[!duplicated(s$donor), ]; d$y = tapply(s$y, s$donor, mean)[d$donor] }
      if (pc) { X = getpc("eqtl")[d$donor, ]; d = cbind(d, X) }
      e = tt("y", c(if (design == "one" && nlevels(d$cond) > 1) "cond", covs, colnames(X)), d)
      if (design == "mean" && bal && K > 1) { ks = if (K == 2) "c2" else levels(s$cond)
        ps = sapply(seq_along(ks), function(k) { a = s$cond == ks[k]; d$z = (tapply(s$y[a], s$donor[a], mean) - tapply(s$y[!a], s$donor[!a], mean))[d$donor]
          if (pc) d[colnames(X)] = getpc(paste0("int", k))[d$donor, ]
          tt("z", colnames(X), d)[4] }); pi = min(1, min(ps) * length(ps)) }
    }
    data.table(beta = e[1], se = e[2], p = e[4], p_int = pi) }))
}
which = commandArgs(TRUE); if (!length(which)) which = basename(dirname(Sys.glob("out/*/perm"))); chk = perm = list()
for (sc in which) for (f in Sys.glob(sprintf("out/%s/qtltools__*.tsv.gz", sc))) {
  mode = sub(".*__(.*)\\.tsv\\.gz", "\\1", f); q = fread(f); t = fread(sub("qtltools", "tensorqtl", f)); set.seed(1)
  n0 = nrow(fread(file.path("data", sc, "snps.tsv"))); if (nrow(q) != n0 || nrow(t) != n0) cat("rows differ", sc, mode, n0, nrow(q), nrow(t), "\n")
  m = merge(q, t, by = c("gene", "snp"), suffixes = c("", ".t")); T = m[, .(gene, snp, beta = beta.t, se = se.t, p = p.t, p_int = p_int.t)]
  i = c(sample.int(nrow(m), NPAIR), order(m$p)[1:10]); r = lm_ref(sc, mode, m[i])         # random pairs + the 10 strongest
  chk[[f]] = cbind(scenario = sc, mode, rbind(cmp(m, T, "qtltools", "tensorqtl"), cmp(m[i], r, "qtltools", "lm"), cmp(T[i], r, "tensorqtl", "lm"),
                                            cmp(m[i], lm_ref(sc, mode, m[i], TRUE), "qtltools", "lm_two_step")))
  info = merge(unique(fread(file.path("data", sc, "truth.tsv"))[, .(gene, type)]), fread(file.path("data", sc, "genes.tsv"))[, .(gene, subset)], by = "gene")
  P = lapply(c(qtltools = "qtltools", tensorqtl = "tensorqtl"), function(k) { x = fread(sprintf("out/%s/perm/%s__%s.tsv.gz", sc, k, mode)); x[, p := as.numeric(p_beta)]; merge(info, x, by = "gene") })
  for (k in names(P)) for (st in c("all", "subset")) { x = P[[k]][st == "all" | subset == 1]; thr = quantile(x[type == "null", p], .05, type = 1, na.rm = TRUE)
    perm[[paste(f, k, st)]] = cbind(scenario = sc, tool = k, mode, set = st, rbind(x[type == "null", .(type = "null", metric = "gene_fpr", value = mean(p < .05, na.rm = TRUE), n_genes = sum(!is.na(p)))],
      x[type != "null", .(metric = c("power_nominal", "power_matched"), value = c(mean(p < .05, na.rm = TRUE), mean(p <= thr, na.rm = TRUE)), n_genes = sum(!is.na(p))), by = type])) }
  j = merge(P[[1]], P[[2]], by = "gene")[!is.na(p.x) & !is.na(p.y)]
  perm[[paste(f, "cmp")]] = data.table(scenario = sc, tool = "both", mode, set = "all", type = "all", metric = c("r", "max_diff"), value = j[, c(cor(nl(p.x), nl(p.y)), max(abs(nl(p.x) - nl(p.y))))], n_genes = nrow(j))
}
chk = rbindlist(chk); perm = rbindlist(perm); perm[, value := signif(value, 4)]
fwrite(chk, "out/lm_tools_check.tsv", sep = "\t"); fwrite(perm, "out/lm_tools_perm.tsv", sep = "\t")
print(chk[, .(max_diff = max(max_diff), worst = paste(scenario, mode)[which.max(max_diff)]), by = .(a, b, quantity)])
