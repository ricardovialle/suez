# ---- Mixed-model benchmark: GEMMA and FaST-LMM against suez, pair by pair -------
# Makes: agreement of every GEMMA and FaST-LMM result file with suez for the same kernel and covariates: p, beta and se.
# Inputs:  out/<scenario>/{gemma,fastlmm,suez}__*.tsv.gz; out/<scenario>/raw/gemma__*.tsv.gz for the 1 df interaction test with
#   more than 2 conditions. The gk (GEMMA) and loco (FaST-LMM) kernels are compared with suez default.
# Outputs: out/metrics/lmm_vs_suez.tsv: scenario, tool, mode, test, suez_mode, n; r and largest difference of -log10 p, and its
#   95% quantile; slope of -log10 p on that of suez; lambda of both on the null genes; largest |beta difference| / se, range of se ratio.
# How to run (on the server, from /path/to/suez_bench): Rscript scripts/summarise_lmm.R
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table)); setDTthreads(1)
rd = function(f) { r = fread(f); for (k in c("beta", "se", "p", "p_int")) set(r, j = k, value = as.numeric(r[[k]])); r }
lambda = function(p) qchisq(median(p, na.rm = TRUE), 1, lower.tail = FALSE) / qchisq(.5, 1)
res = rbindlist(lapply(Sys.glob(c("out/*/gemma__*.tsv.gz", "out/*/fastlmm__*.tsv.gz")), function(f) {
  sc = basename(dirname(f)); id = sub("\\.tsv\\.gz$", "", basename(f)); tool = sub("__.*", "", id); mode = sub(".*__", "", id)
  k = c(grm = "grm", learned = "learned", epc = "default_epc", pb = "pb")[sub("^[^_]*_?", "", mode)]; if (is.na(k)) k = "default"
  sf = sprintf("out/%s/suez__%s.tsv.gz", sc, k); if (!file.exists(sf)) { message("no suez file for ", f); return(NULL) }
  j = merge(rd(f), rd(sf), by = c("gene", "snp"), suffixes = c("", ".s")); tr = fread(sprintf("data/%s/truth.tsv", sc)); j[, type := tr$type[match(gene, tr$gene)]]
  rbindlist(lapply(c(eqtl = "p", int = "p_int"), function(v) { q = paste0(v, ".s"); u = j[!is.na(get(v)) & !is.na(get(q))]; if (!nrow(u)) return(NULL)
    a = -log10(u[[v]]); b = -log10(u[[q]]); nul = u$type %in% c("null", if (v == "p_int") "shared"); e = v == "p"
    data.table(scenario = sc, tool, mode, suez_mode = sub(".*suez__(.*)\\.tsv\\.gz", "\\1", sf), n = nrow(u), r = cor(a, b), maxdiff = max(abs(a - b)), q95diff = quantile(abs(a - b), .95), slope = sum(a * b) / sum(b * b),
      lambda = lambda(u[[v]][nul]), lambda_suez = lambda(u[[q]][nul]), max_dbeta_se = if (e) max(abs(u$beta - u$beta.s) / u$se.s) else NA, se_ratio_min = if (e && !all(is.na(u$se))) min(u$se / u$se.s) else NA,
      se_ratio_max = if (e && !all(is.na(u$se))) max(u$se / u$se.s) else NA) }), idcol = "test")
}))
# more than 2 conditions: last condition against the others (GEMMA -gxe) against the same 1 df test in suez (compare_lmm.R)
gx = rbindlist(lapply(Sys.glob("out/*/raw/suez_gxe_default.tsv.gz"), function(f) { sc = basename(dirname(dirname(f))); z = fread(f)
  gm = fread(sub("suez_gxe_", "gemma__", f)); if (is.null(gm$x_p_wald)) return(NULL)
  j = merge(gm, z, by.x = c("gene", "snp"), by.y = c("gene", "cis_snp")); tr = fread(sprintf("data/%s/truth.tsv", sc)); nul = tr$type[match(j$gene, tr$gene)] %in% c("null", "shared")
  rbindlist(lapply(c("wald", "lrt", "score"), function(t) { a = -log10(j[[paste0("x_p_", t)]]); b = -log10(j$p_interact)
    data.table(test = "int_last", scenario = sc, tool = "gemma", mode = t, suez_mode = "default", n = nrow(j), r = cor(a, b), maxdiff = max(abs(a - b)), q95diff = quantile(abs(a - b), .95),
      slope = sum(a * b) / sum(b * b), lambda = lambda(10^-a[nul]), lambda_suez = lambda(10^-b[nul])) })) }))
res = rbind(res, gx, fill = TRUE)
num = names(res)[sapply(res, is.numeric)]; res[, (num) := lapply(.SD, signif, 5), .SDcols = num]
fwrite(res, "out/metrics/lmm_vs_suez.tsv", sep = "\t", na = "NA"); print(res[, .(scenario, tool, mode, test, n, r, maxdiff, slope, lambda, lambda_suez)], nrows = 200)
