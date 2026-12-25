# ---- Mixed-model benchmark: mmQTL against suez and the references, pair by pair --
# Makes: a check that mmQTL's direct mode fits the same model as suez, and the size and cause of what is left.
#   satt   beta and se against lmerTest REML (same model, independent code): should agree to the printed digits
#   suez   beta, se, and -log10 p of both p-values against suez with the same kernel
#   F      -log10 p of suez against mmQTL's Wald statistic turned into the LRT it implies in a balanced design; if this
#          closes the gap, the difference is only the test (Wald at REML vs likelihood ratio), not the model
#   native the null calibration of the meta-analysis, and of the same fixed-effect formula with one between-condition
#          correlation of z pooled over all null genes, instead of mmQTL's own: per gene and only from SNPs with |z| < 2 in
#          every condition, which shrinks the correlation. If the pooled one is calibrated, that estimate is the cause.
#          (The null genes are known here, so this is a diagnosis, not a mode a user could run.)
# Inputs:  out/<scenario>/raw/mmqtl__native.tsv.gz, data/<scenario>/truth.tsv, out/<scenario>/{mmqtl__direct,mmqtl__direct_t,mmqtl__direct_grm,suez__default,suez__grm,reference__satt}.tsv.gz,
#          data/<scenario>/samples.tsv
# Outputs: out/metrics/mmqtl_check.tsv (scenario, against, n, quantity, value) and the same table on the console.
# How to run (on the server, from /path/to/suez_bench): Rscript scripts/check_mmqtl.R G2_icc60 [scenario ...]
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table)); setDTthreads(1)
get = function(sc, f) { f = file.path("out", sc, paste0(f, ".tsv.gz")); if (file.exists(f)) fread(f) }
l = function(p) -log10(p); med = function(x) median(abs(x))
cmp = function(sc, m, mt, r, against) {
  x = merge(m, r, by = c("gene", "snp"), suffixes = c("", ".r"))[!is.na(p) & !is.na(p.r)]
  x[mt, p_t := i.p, on = c("gene", "snp")]; d = l(x$p) - l(x$p.r); dt = l(x$p_t) - l(x$p.r); top = l(x$p.r) > 6
  v = c(max_abs_dbeta = max(abs(x$beta - x$beta.r)), median_se_ratio = median(x$se / x$se.r), max_rel_dse = max(abs(x$se / x$se.r - 1)),
        r_log10p = cor(l(x$p), l(x$p.r)), median_abs_d_normal = med(d), median_abs_d_t = med(dt), max_abs_d_t = max(abs(dt)),
        n_p_below_1e6 = sum(top), median_d_t_below_1e6 = if (any(top)) median(dt[top]) else NA)
  s = fread(file.path("data", sc, "samples.tsv")); n = nrow(s); nd = uniqueN(s$donor); k = uniqueN(s$condition)
  if (against == "suez" && !any(grepl("^cov_", names(s))) && n == nd * k && k > 1) {
    # balanced: z^2 is the between-donor F on nd - 2 df while the donor variance is > 0; the LR is then nd-1 contrasts' worth
    N = n - k; F = (exp((nd - 1) / N * log1p((x$beta / x$se)^2 / (nd - 2))) - 1) * (N - 1); q = l(pf(F, 1, N - 1, lower.tail = FALSE)) - l(x$p.r)
    v = c(v, median_abs_d_as_LRT = med(q), q99_abs_d_as_LRT = unname(quantile(abs(q), .99)))
  }
  data.table(scenario = sc, against = against, n = nrow(x), quantity = names(v), value = signif(v, 4))
}
native = function(sc) {
  f = file.path("out", sc, "raw/mmqtl__native.tsv.gz"); if (!file.exists(f)) return(NULL)
  tr = fread(file.path("data", sc, "truth.tsv")); x = fread(f)[gene %in% tr[type == "null", gene] & !is.na(fixed_z)]
  B = as.matrix(x[, grep("^beta_t", names(x)), with = FALSE]); S = as.matrix(x[, grep("^sd_t", names(x)), with = FALSE]); if (ncol(B) < 2) return(NULL)
  R = cor(B / S); z = sapply(seq_len(nrow(B)), function(i) { w = solve(R * tcrossprod(S[i, ]), rep(1, ncol(B))); sum(w * B[i, ]) / sqrt(sum(w)) })
  k = function(z) c(median(z^2) / qchisq(.5, 1), mean(2 * pnorm(-abs(z)) < .001))
  v = c(mean(R[lower.tri(R)]), mean(apply(B / S, 2, function(z) k(z)[1])), k(x$fixed_z), k(x$Random_Z), k(z))
  data.table(scenario = sc, against = "native", n = nrow(x), quantity = c("pooled_cor_z", "lambda_per_condition", "lambda_fixed", "fpr001_fixed",
    "lambda_random", "fpr001_random", "lambda_fixed_pooled_cor", "fpr001_fixed_pooled_cor"), value = signif(v, 4))
}
o = rbindlist(lapply(commandArgs(TRUE), function(sc) {
  m = get(sc, "mmqtl__direct"); mt = get(sc, "mmqtl__direct_t"); g = get(sc, "mmqtl__direct_grm"); gt = get(sc, "mmqtl__direct_grm_t")
  sa = get(sc, "reference__satt")
  rbind(if (!is.null(sa)) cmp(sc, m, mt, sa, "satt"), cmp(sc, m, mt, get(sc, "suez__default"), "suez"),
        if (!is.null(g)) cmp(sc, g, gt, get(sc, "suez__grm"), "suez grm"), native(sc))
}))
fwrite(o, "out/metrics/mmqtl_check.tsv", sep = "\t")
options(width = 250); print(dcast(o, against + factor(quantity, unique(quantity)) ~ scenario, value.var = "value"), nrows = 200)
