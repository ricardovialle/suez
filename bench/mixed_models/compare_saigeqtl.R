# ---- Mixed-model benchmark: SAIGE-QTL and CASTIE against suez --------------------
# Makes: paired comparison on the same genes and SNPs (metrics.R gives each tool on its own): calibration, gene-level false
#   positives and power (Bonferroni and ACAT), power differences with paired intervals, agreement of p-values and effect signs.
# Inputs:  data/<scenario>/{truth,genes}.tsv; out/<scenario>/{saigeqtl,suez}__*.tsv.gz.
# Outputs: out/metrics/saigeqtl_compare.tsv (scenario, set, test, mode_a, mode_b, level, metric, value, lo, hi, n_genes); set =
#   genes shared by the two files. acat = Cauchy combination over the SNPs of a gene (step 3 of SAIGE-QTL), used for every tool.
#   power_* at p < 0.05 per gene; matched_* at the threshold with 5% false positives among the null genes of that tool.
# How to run (on the server, from /path/to/suez_bench): Rscript scripts/compare_saigeqtl.R [scenario ...]
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table)); setDTthreads(1); set.seed(1); B = 1000
acat = function(p) .5 - atan(mean(tan((.5 - pmin(pmax(p, 1e-300), 1 - 1e-15)) * pi))) / pi
stopifnot(abs(acat(rep(.03, 5)) - .03) < 1e-12)
ci = function(x) quantile(x, c(.025, .975), na.rm = TRUE, names = FALSE)
scs = commandArgs(TRUE); if (!length(scs)) scs = basename(dirname(Sys.glob("out/*/saigeqtl__*.tsv.gz"))); scs = unique(scs)
res = rbindlist(lapply(scs, function(sc) {
  info = merge(fread(sprintf("data/%s/truth.tsv", sc)), fread(sprintf("data/%s/genes.tsv", sc)), by = "gene"); if (is.null(info$level)) info$level = "all"
  f = Sys.glob(sprintf("out/%s/%s__*.tsv.gz", sc, c("saigeqtl", "suez"))); names(f) = sub("\\.tsv\\.gz", "", basename(f))
  R = lapply(f, function(x) { r = fread(x); r[, `:=`(p = as.numeric(p), p_int = as.numeric(p_int))][] })
  rbindlist(lapply(grep("^saigeqtl", names(R), value = TRUE), function(A) rbindlist(lapply(setdiff(names(R), A), function(b) {
    m = merge(R[[A]], R[[b]], by = c("gene", "snp"), suffixes = c(".a", ".b")); m = merge(m, info[, .(gene, type, causal = snp, effect, level)], by = "gene")
    rbindlist(lapply(c("eqtl", "int"), function(test) {
      k = if (test == "eqtl") "p" else "p_int"; pa = m[[paste0(k, ".a")]]; pb = m[[paste0(k, ".b")]]; ok = is.finite(pa) & is.finite(pb); if (sum(ok) < 100) return(NULL)
      x = data.table(m[, .(gene, snp, type, causal, effect, level, beta.a, beta.b)], pa = pa, pb = pb)[ok]
      nul = if (test == "eqtl") "null" else c("null", "shared"); alt = if (test == "eqtl") "shared" else "response"
      one = function(x, lev) { o = list(); add = function(metric, v, lo = NA, hi = NA, n = uniqueN(x$gene)) o[[length(o) + 1]] <<- data.table(level = lev, metric = metric, value = v, lo = lo, hi = hi, n_genes = n)
        g = x[, .(ba = min(pa) * .N, bb = min(pb) * .N, aa = acat(pa), ab = acat(pb)), by = .(gene, type)]; z = g[type %in% nul]; s = g[type == alt]
        lam = function(p) qchisq(median(p), 1, lower.tail = FALSE) / qchisq(.5, 1)
        for (t in c("a", "b")) { add(paste0("lambda_", t), lam(x[type %in% nul][[paste0("p", t)]]), n = nrow(z)); add(paste0("snp_fpr_0.05_", t), mean(x[type %in% nul][[paste0("p", t)]] < .05), n = nrow(z)) }
        for (rule in c("b", "a")) { nm = c(b = "bonf", a = "acat")[[rule]]; za = z[[paste0(rule, "a")]]; zb = z[[paste0(rule, "b")]]; sa = s[[paste0(rule, "a")]]; sb = s[[paste0(rule, "b")]]
          for (t in c("a", "b")) { v = if (t == "a") za else zb; u = binom.test(sum(v < .05), length(v))$conf.int; add(paste0("fpr_", nm, "_", t), mean(v < .05), u[1], u[2], length(v))
            v = if (t == "a") sa else sb; u = binom.test(sum(v < .05), length(v))$conf.int; add(paste0("power_", nm, "_", t), mean(v < .05), u[1], u[2], length(v)) }
          d = replicate(B, { i = sample.int(length(sa), replace = TRUE); mean(sa[i] < .05) - mean(sb[i] < .05) }); add(paste0("power_", nm, "_a_minus_b"), mean(sa < .05) - mean(sb < .05), ci(d)[1], ci(d)[2], length(sa))
          md = function(i, j) mean(sa[i] <= quantile(za[j], .05, type = 1)) - mean(sb[i] <= quantile(zb[j], .05, type = 1))
          d = replicate(B, md(sample.int(length(sa), replace = TRUE), sample.int(length(za), replace = TRUE))); add(paste0("matched_", nm, "_a_minus_b"), md(TRUE, TRUE), ci(d)[1], ci(d)[2], length(sa)) }
        add("r_log10p", cor(log10(pmax(x$pa, 1e-300)), log10(pmax(x$pb, 1e-300))))
        if (test == "eqtl") { h = x[type == "shared" & snp == causal]; add("sign_ok_a", mean(sign(h$beta.a) == sign(h$effect)), n = nrow(h)); add("sign_ok_b", mean(sign(h$beta.b) == sign(h$effect)), n = nrow(h))
          add("same_sign_all_snps_p<0.01", x[pa < .01 | pb < .01, mean(sign(beta.a) == sign(beta.b))]) }
        rbindlist(o) }
      cbind(scenario = sc, test = test, mode_a = A, mode_b = b, rbind(one(x, "all"), if (uniqueN(x$level) > 1) rbindlist(lapply(unique(x$level), function(l) one(x[level == l], l)))))
    })) })))) }))
num = c("value", "lo", "hi"); res[, (num) := lapply(.SD, signif, 4), .SDcols = num]
fwrite(res, "out/metrics/saigeqtl_compare.tsv", sep = "\t", na = "NA", quote = FALSE); cat(nrow(res), "lines\n")
