# ---- Mixed-model benchmark: public mmQTL binaries, comparisons and metrics ------
# Makes: the numbers of results/mmqtl_public_report.md that metrics.R does not give, and a metrics.R run restricted to
#   mmqtl__* (public binaries and 1.5.0), suez__* and reference__* in its own directory, so that out/metrics/ is not touched.
# Inputs:  out/<scenario>/ (mmqtl__*, raw/mmqtl__public_*, suez__*, reference__*), data/<scenario>/.
# Outputs: out/mmqtl_public_checks/
#   pairs.tsv       gene-SNP pairs of two result files: ratio of se, difference of beta, r and largest difference of -log10 p
#   conditions.tsv  native runs, null genes: lambda of the per-condition tests (normal and t p-values); correlation of z
#                   between conditions, as estimated by mmQTL (est_cor, 2 conditions, not 26a) and over all null SNPs (emp_cor); lambda of the
#                   fixed effect as reported, and recomputed here with emp_cor instead of mmQTL's estimate (not a tool result)
#   random.tsv      share of SNPs with Random_Z = fixed_z, and correlation of the two
#   summary.tsv     eQTL test, gene subset: one line per scenario, tool and mode, "value (95% interval)" of each metric
#   contrasts.tsv   x minus y on the same genes, 95% interval from 1,000 paired draws of genes: lambda, false positive rates at
#                   0.05 and 0.001, gene-level rate (null genes only), power at 5% gene-level false positives for each effect type;
#                   ":p_int" = the interaction test of suez (its false positives are counted on null genes only)
#   metrics/<scenario>.tsv  output of metrics.R (set = subset is the comparison of all tools on the same genes)
# How to run (on the server, from /path/to/suez_bench): Rscript scripts/compare_mmqtl_public.R
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table)); setDTthreads(1)
root = getwd(); od = file.path(root, "out/mmqtl_public_checks"); m = file.path(root, "work/pubmetrics"); dir.create(file.path(m, "out"), FALSE, recursive = TRUE)
SC = c("G2_icc0", "G2_icc30", "G2_icc60", "G2_icc90", "G3", "G3_hetvar", "G4", "G5", "G6_n20", "G6_n40", "G7")
SC = SC[sapply(SC, function(sc) length(list.files(file.path("out", sc), "^mmqtl__public_.*gz$")) > 0)]

if (!file.exists(file.path(m, "data"))) file.symlink(file.path(root, "data"), file.path(m, "data"))
for (sc in SC) {
  f = list.files(file.path(root, "out", sc), "^(mmqtl__|suez__|reference__).*tsv\\.gz$", full.names = TRUE); o = file.path(m, "out", sc)
  dir.create(o, FALSE); file.remove(list.files(o, full.names = TRUE)); file.symlink(f, file.path(o, basename(f)))
}
setwd(m); stopifnot(system2("Rscript", c(file.path(root, "scripts/metrics.R"), SC)) == 0); setwd(root)
dir.create(file.path(od, "metrics"), FALSE); file.copy(list.files(file.path(m, "out/metrics"), full.names = TRUE), file.path(od, "metrics"), overwrite = TRUE)

read = function(sc, f) { p = sprintf("out/%s/%s.tsv.gz", sc, f); if (file.exists(p)) fread(p) }
pair = function(sc, x, y) {
  a = read(sc, x); b = read(sc, y); if (is.null(a) || is.null(b)) return(NULL)
  j = merge(a, b, by = c("gene", "snp"), suffixes = c("", ".r")); u = -log10(j$p); v = -log10(j$p.r); q = quantile(j$se / j$se.r, c(.025, .5, .975), na.rm = TRUE)
  data.table(scenario = sc, x = x, y = y, n = nrow(j), se_ratio = q[2], se_ratio_lo = q[1], se_ratio_hi = q[3], max_abs_dbeta = max(abs(j$beta - j$beta.r), na.rm = TRUE), r_beta = cor(j$beta, j$beta.r, use = "c"),
             median_dbeta_in_se = median(abs(j$beta - j$beta.r) / j$se.r, na.rm = TRUE), r_logp = cor(u, v, use = "c"), slope_logp = coef(lm(u ~ v))[[2]], max_dlogp = max(abs(u - v), na.rm = TRUE))
}
P = rbindlist(c(
  lapply(SC, function(sc) rbindlist(lapply(c("mmqtl__public_dak", "mmqtl__public_dak_fixed", "mmqtl__public_dak_direct", "mmqtl__public_dak_direct_t"), function(x)
    rbindlist(lapply(c("suez__default", "reference__exact", "reference__gls", "reference__satt", "reference__lme4"), function(y) pair(sc, x, y)))))),
  lapply(SC, function(sc) rbind(pair(sc, "mmqtl__public_26a", "mmqtl__public_dak"), pair(sc, "mmqtl__public_26a_fixed", "mmqtl__public_dak_fixed"),
    pair(sc, "mmqtl__public_dak_fitcov_fixed", "mmqtl__public_dak_fixed"), pair(sc, "mmqtl__public_dak_epc_fitcov_fixed", "mmqtl__public_dak_epc_fixed"),
    pair(sc, "mmqtl__public_dak_nocov_fixed", "mmqtl__public_dak_fixed"), pair(sc, "mmqtl__public_dak", "mmqtl__native"),
    pair(sc, "mmqtl__public_dak_fixed", "mmqtl__native_fixed"), pair(sc, "mmqtl__public_dak_fitcov_fixed", "mmqtl__native_fixed"),
    pair(sc, "mmqtl__public_dak_epc_fitcov_fixed", "mmqtl__native_epc_fixed"), pair(sc, "mmqtl__public_dak_direct", "mmqtl__direct"),
    pair(sc, "suez__default", "reference__satt")))))
fwrite(P, file.path(od, "pairs.tsv"), sep = "\t")

lam = function(p) qchisq(median(p, na.rm = TRUE), 1, lower.tail = FALSE) / qchisq(.5, 1); C = list(); R = list()
for (sc in SC) for (f in list.files(file.path("out", sc, "raw"), "^mmqtl__public_.*gz$")) {
  r = fread(file.path("out", sc, "raw", f)); mode = sub("mmqtl__public_(.*)\\.tsv\\.gz", "\\1", f); if (grepl("direct", mode)) next
  s = fread(file.path("data", sc, "samples.tsv")); n = s[, .N, by = condition][order(condition), N]; r = r[!is.na(fixed_z)]
  R[[length(R) + 1]] = data.table(scenario = sc, mode, n = nrow(r), same = r[, mean(abs(abs(Random_Z) - abs(fixed_z)) < 1e-4, na.rm = TRUE)], negative = r[, mean(Random_Z < 0, na.rm = TRUE)], r_abs = r[, cor(abs(Random_Z), abs(fixed_z), use = "c")], n_na = r[, sum(is.na(Random_Z))])
  t0 = fread(file.path("data", sc, "truth.tsv")); r = r[gene %in% t0[type == "null", gene]]; z = as.matrix(r[, .SD, .SDcols = patterns("^z_tissue")]); se = as.matrix(r[, .SD, .SDcols = patterns("^sd_tissue")]); k = ncol(z)
  z[se == 0] = NA; E = cor(z, use = "p"); ok = complete.cases(z)
  fx = sapply(which(ok), function(i) { V = solve(E * outer(se[i, ], se[i, ])); sum(V %*% (z[i, ] * se[i, ])) / sqrt(sum(V)) })
  est = if (k == 2 && mode != "26a") r[ok, { v = fixed_sd^2; a = sd_tissue_0; b = sd_tissue_1; mean((v - sqrt(pmax(0, (a^2 - v) * (b^2 - v)))) / (a * b)) }] else NA_real_
  nc = function(k) if (grepl("epc|peer", mode)) 10 else if (sc %in% c("G4", "G5") && mode != "dak_nocov") 2 else 0
  C[[length(C) + 1]] = data.table(scenario = sc, mode, conditions = k, lambda_cond_normal = mean(sapply(1:k, function(j) lam(2 * pnorm(-abs(z[, j]))))),
    lambda_cond_t = mean(sapply(1:k, function(j) lam(2 * pt(-abs(z[, j]), n[j] - 2 - nc(j))))), est_cor = est, emp_cor = mean(E[upper.tri(E)]),
    complete = mean(ok), lambda_fixed = lam(2 * pnorm(-abs(r$fixed_z[ok]))), lambda_fixed_emp_cor = lam(2 * pnorm(-abs(fx))))
}
fwrite(rbindlist(C), file.path(od, "conditions.tsv"), sep = "\t"); fwrite(rbindlist(R), file.path(od, "random.tsv"), sep = "\t"); print(rbindlist(C)); print(rbindlist(R))

S = rbindlist(lapply(SC, function(sc) fread(file.path(od, "metrics", paste0(sc, ".tsv")))))[set == "subset" & test == "eqtl" & metric != "n_na" & metric != "power_nominal"]
S[, `:=`(m = fifelse(metric == "power_matched", paste0("power_", type), metric), v = sprintf("%.4g (%.4g-%.4g)", value, lo, hi))]
fwrite(dcast(S, scenario + tool + mode ~ factor(m, unique(m)), value.var = "v"), file.path(od, "summary.tsv"), sep = "\t", na = "NA", quote = FALSE)

nb = 1000
gene_stats = function(sc, f, info) {              # f = file or file:column; one line per gene, p kept for lambda
  f = strsplit(f, ":")[[1]]; r = read(sc, f[1]); if (is.null(r)) return(NULL)
  r[, p := as.numeric(get(c(f, "p")[2]))]; r = r[gene %in% info$gene & !is.na(p)]
  list(p = r[, .(gene, p)], g = r[, .(stat = min(p) * .N, m = .N, h2 = sum(p < .05), h3 = sum(p < .001)), by = gene][match(info$gene, gene)])
}
wq = function(x, w, q) { o = order(x); cs = cumsum(w[o]); x[o][which(cs >= q * cs[length(cs)])[1]] }   # weighted quantile, type 1
contrast = function(sc, x, y) {
  info = fread(file.path("data", sc, "truth.tsv"))[gene %in% fread(file.path("data", sc, "genes.tsv"))[subset == 1, gene]]
  a = gene_stats(sc, x, info); b = gene_stats(sc, y, info); if (is.null(a) || is.null(b)) return(NULL)
  stopifnot(!anyNA(a$g$stat), !anyNA(b$g$stat)); nul = info$type == "null"; ty = setdiff(unique(info$type), "null")
  est = function(s, w) { g = s$g; n = w * nul; thr = wq(g$stat[nul], w[nul], .05); i = match(s$p$gene, info$gene)
    c(lambda = lam(wq(s$p$p, n[i], .5)), fpr_0.05 = sum(n * g$h2) / sum(n * g$m), fpr_0.001 = sum(n * g$h3) / sum(n * g$m), gene_fpr = sum(n * (g$stat < .05)) / sum(n),
      sapply(setNames(ty, paste0("power_", ty)), function(k) { j = info$type == k; sum(w[j] * (g$stat[j] <= thr)) / sum(w[j]) })) }
  one = rep(1, nrow(info)); u = est(a, one); v = est(b, one); set.seed(1)
  d = replicate(nb, { w = numeric(nrow(info)); for (k in split(seq_along(w), info$type)) w[k] = tabulate(sample.int(length(k), replace = TRUE), length(k)); est(a, w) - est(b, w) })
  data.table(scenario = sc, x = x, y = y, metric = names(u), x_value = u, y_value = v, diff = u - v, lo = apply(d, 1, quantile, .025), hi = apply(d, 1, quantile, .975))
}
M = function(x) paste0("mmqtl__", x)
CT = rbind(CJ(x = M(c("public_dak", "public_dak_fixed", "native", "native_fixed")), y = c("suez__default", "reference__exact"), sorted = FALSE),
  data.table(x = M(c("public_dak", "public_dak", "native", "public_dak", "public_dak", "public_26a", "public_26a_fixed", "public_dak_fitcov", "public_dak_nocov", "public_dak_nocov")),
             y = c(M(c("public_dak_fixed", "native", "native_fixed")), "suez__default:p_int", "suez__learned", M(c("public_dak", "public_dak_fixed", "public_dak", "public_dak", "public_dak_fitcov")))),
  data.table(x = M(c("public_dak_epc", "public_dak_epc_fitcov", "public_dak_epc_fitcov", "public_dak_peer", "public_dak_peer", "public_dak_epc", "public_dak_epc", "public_dak_epc_fitcov")),
             y = c(M(c("public_dak", "public_dak", "public_dak_epc", "public_dak", "public_dak_epc")), "suez__default_epc", "suez__learned", "suez__default_epc")),
  data.table(x = M(c("public_dak", "public_dak_fitcov", "native")), y = "suez__grm"),
  data.table(x = M(c("native", "public_26a")), y = c("suez__default:p_int", "suez__default")))
K = rbindlist(lapply(SC, function(sc) rbindlist(Map(function(x, y) contrast(sc, x, y), CT$x, CT$y))))
chk = merge(K[, .(scenario, id = sub("__", "/", x), metric, x_value)], S[, .(scenario, id = paste(tool, mode, sep = "/"), metric = m, value)], by = c("scenario", "id", "metric"))
stopifnot(nrow(chk) > 0, chk[, max(abs(x_value - value))] < .01)   # same numbers as metrics.R
fwrite(K, file.path(od, "contrasts.tsv"), sep = "\t"); cat("contrasts:", nrow(K), "lines; largest difference from metrics.R", chk[, max(abs(x_value - value))], "\n")
