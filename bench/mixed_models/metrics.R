# ---- Mixed-model benchmark: metrics ---------------------------------------------
# Makes: calibration, power, bias and agreement of every result file, one line per number.
# Inputs:  data/<scenario>/{truth,genes}.tsv and every out/<scenario>/<tool>__<mode>.tsv.gz (gene, snp, beta, se, p, p_int).
# Outputs: out/metrics/<scenario>.tsv: scenario, tool, mode, set, test, type, metric, value, lo, hi, n_genes
#   set    all = every gene of the file; subset = genes with subset = 1 (use it to compare tools run on the subset)
#   test   eqtl (p) or int (p_int). Null genes: type null for eqtl; null and shared for int.
#   metric lambda (median chi-square, 1 df scale); fpr_0.05 / 0.01 / 0.001 (SNP level); gene_fpr (Bonferroni within gene
#          p < 0.05); power_nominal (the same rule on causal genes); power_matched (threshold = 5% quantile of the null
#          genes' Bonferroni p, so that every tool has 5% gene-level false positives); slope and rel_bias (beta against
#          the true effect at the causal SNP of shared eQTLs), coverage (beta +- 1.96 se); n_na (tests without p);
#          r_<ref> and maxdiff_<ref> (-log10 p against reference__<ref> on the same gene-SNP pairs).
#   lo, hi 95% interval from resampling genes (500 draws), so LD within a gene is respected; a rate with 0 or 100% events
#          uses the exact binomial limit over genes.
# gene_fpr and power_* depend on the SNPs tested per gene: compare them only between files with all SNPs. reference lme4,
#   satt, kr and glmer test a few SNPs per gene, the causal one always included: use their lambda, fpr, bias, r and maxdiff.
# slope, rel_bias and coverage of C* scenarios only for modes on the count scale (tool saigeqtl, reference glmer):
#   the true effects are log rates there.
# How to run (on the server, from /path/to/suez_bench; no scenario = all with results):
#   Rscript scripts/metrics.R [scenario ...]        self-check: Rscript scripts/metrics.R --test
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table)); setDTthreads(2)
B = 500
draws = function(n) rmultinom(B, n, rep(1, n))                                   # gene weights per bootstrap draw
qq = function(x) unname(quantile(x, c(.025, .975), na.rm = TRUE))
rate = function(hit, tests = rep(1, length(hit)), W = draws(length(hit))) {     # ratio of sums over genes
  n = length(hit); v = sum(hit) / sum(tests); ci = qq(colSums(W * hit) / colSums(W * tests))
  if (v == 0) ci[2] = 1 - .025^(1 / n)
  if (v == 1) ci[1] = .025^(1 / n)
  c(v, ci, n)
}
lam = function(p) qchisq(p, 1, lower.tail = FALSE) / qchisq(.5, 1)
lambda = function(gene, p) {
  o = order(p); i = match(gene, unique(gene))[o]; p = p[o]; n = max(i)
  b = replicate(200, { w = tabulate(sample.int(n, n, TRUE), n)[i]; cs = cumsum(w); p[which(cs >= cs[length(cs)] / 2)[1]] })
  c(lam(median(p)), qq(lam(b)), n)
}
test_metrics = function(r, col, null_types) {
  x = r[!is.na(r[[col]]), .(gene, type, p = get(col))]; if (!nrow(x)) return(NULL)
  res = list(); add = function(type, metric, v) res[[length(res) + 1]] <<- data.table(type = type, metric = metric, value = v[1], lo = v[2], hi = v[3], n_genes = v[4])
  g = x[, .(stat = min(p) * .N, m = .N, h1 = sum(p < .05), h2 = sum(p < .01), h3 = sum(p < .001)), by = .(gene, type)]
  z = g[type %in% null_types]; if (!nrow(z)) return(NULL)
  add("null", "lambda", x[type %in% null_types, lambda(gene, p)])
  W = draws(nrow(z)); add("null", "fpr_0.05", rate(z$h1, z$m, W)); add("null", "fpr_0.01", rate(z$h2, z$m, W)); add("null", "fpr_0.001", rate(z$h3, z$m, W))
  add("null", "gene_fpr", rate(z$stat < .05, W = W))
  thr = quantile(z$stat, .05, type = 1); tb = replicate(B, quantile(sample(z$stat, replace = TRUE), .05, type = 1))
  for (ty in setdiff(unique(g$type), null_types)) {
    s = g[type == ty, stat]; add(ty, "power_nominal", rate(s < .05))
    v = rate(s <= thr); if (v[1] > 0 && v[1] < 1) v[2:3] = qq(sapply(tb, function(t) mean(sample(s, replace = TRUE) <= t)))
    add(ty, "power_matched", v)
  }
  rbindlist(res)
}
boot_ci = function(f, n) qq(replicate(B, f(sample.int(n, replace = TRUE))))
effect_metrics = function(r) {
  x = r[type == "shared" & snp == causal & !is.na(beta)]; n = nrow(x); if (n < 20) return(NULL)
  sl = function(i) x[i, sum(beta * effect) / sum(effect^2)]; rb = function(i) x[i, mean(beta * sign(effect)) / mean(abs(effect)) - 1]
  o = rbind(data.table(metric = "slope", t(c(sl(1:n), boot_ci(sl, n)))), data.table(metric = "rel_bias", t(c(rb(1:n), boot_ci(rb, n)))))
  if (!all(is.na(x$se))) o = rbind(o, data.table(metric = "coverage", t(x[!is.na(se), rate(abs(beta - effect) < 1.96 * se)[1:3]])))
  setnames(o, c("metric", "value", "lo", "hi")); o[, `:=`(type = "shared", n_genes = n)][]
}

if (identical(commandArgs(TRUE), "--test")) {   # uniform p: lambda and rates near nominal; strong signal: power 1; unbiased beta
  set.seed(1); r = data.table(gene = rep(1:3000, each = 10), snp = paste0("s", 1:30000), p = runif(30000), type = rep(c("null", "shared"), c(20000, 10000)))
  r[type == "shared", p := p * 1e-6]; r[, `:=`(causal = snp[1], effect = rnorm(1)), by = gene]; r[, `:=`(beta = effect + rnorm(.N, 0, .1), se = .1)]
  m = test_metrics(r, "p", "null"); v = setNames(m$value, m$metric); e = effect_metrics(r); w = setNames(e$value, e$metric); print(m); print(e)
  stopifnot(abs(v["lambda"] - 1) < .05, abs(v["fpr_0.05"] - .05) < .006, abs(v["gene_fpr"] - .049) < .015, v["power_matched"] == 1,
            m[metric == "lambda", lo < 1 & hi > 1], abs(w["slope"] - 1) < .02, abs(w["coverage"] - .95) < .03)
  cat("self-check ok\n"); quit(save = "no")
}
which = commandArgs(TRUE); if (!length(which)) which = setdiff(list.dirs("out", full.names = FALSE, recursive = FALSE), "metrics")
dir.create("out/metrics", showWarnings = FALSE)
for (sc in which) {
  files = list.files(file.path("out", sc), "__.*\\.tsv\\.gz$", full.names = TRUE); if (!length(files)) next
  truth = fread(file.path("data", sc, "truth.tsv")); genes = fread(file.path("data", sc, "genes.tsv"))
  info = truth[genes[, .(gene, subset)], on = "gene"][, .(gene, causal = snp, type, effect, subset)]
  read = function(f) { r = fread(f, colClasses = list(character = c("gene", "snp"))); for (k in c("beta", "se", "p", "p_int")) set(r, j = k, value = as.numeric(r[[k]])); r }
  refs = lapply(setNames(nm = sub(".*reference__(.*)\\.tsv\\.gz", "\\1", grep("/reference__", files, value = TRUE))), function(m) read(sprintf("out/%s/reference__%s.tsv.gz", sc, m)))
  res = rbindlist(lapply(files, function(f) {
    set.seed(1); id = strsplit(sub("\\.tsv\\.gz$", "", basename(f)), "__")[[1]]; r0 = read(f); if (anyDuplicated(r0[, .(gene, snp)])) stop(f, ": duplicated gene-SNP pairs")
    r = info[r0, on = "gene"]; if (anyNA(r$type)) stop(f, ": unknown genes")
    count_scale = id[1] == "saigeqtl" || (id[1] == "reference" && id[2] == "glmer")
    a = rbindlist(lapply(c("all", "subset"), function(st) {
      q = if (st == "all") r else r[subset == 1]; if (!nrow(q)) return(NULL)
      m = rbind(cbind(test = "eqtl", test_metrics(q, "p", "null")), cbind(test = "int", test_metrics(q, "p_int", c("null", "shared"))),
                if (!grepl("^C", sc) || count_scale) cbind(test = "eqtl", effect_metrics(q)),
                data.table(test = "eqtl", type = "all", metric = "n_na", value = sum(is.na(q$p)), n_genes = uniqueN(q$gene)), fill = TRUE)
      cbind(set = st, m[!is.na(metric)]) }))
    cmp = rbindlist(lapply(names(refs), function(m) if (!(id[1] == "reference" && id[2] == m)) {
      j = merge(r0, refs[[m]], by = c("gene", "snp"), suffixes = c("", ".r"))
      rbindlist(lapply(c(eqtl = "p", int = "p_int"), function(k) {
        u = -log10(pmax(j[[k]], 1e-300)); v = -log10(pmax(j[[paste0(k, ".r")]], 1e-300)); ok = !is.na(u) & !is.na(v); if (sum(ok) < 10) return(NULL)
        data.table(set = "all", type = "all", metric = paste0(c("r_", "maxdiff_"), m), value = c(cor(u[ok], v[ok]), max(abs(u - v)[ok])), n_genes = uniqueN(j$gene[ok]))
      }), idcol = "test") }))
    cbind(scenario = sc, tool = id[1], mode = id[2], rbind(a, cmp, fill = TRUE)) }))
  setcolorder(res, c("scenario", "tool", "mode", "set", "test", "type", "metric", "value", "lo", "hi", "n_genes"))
  num = c("value", "lo", "hi"); res[, (num) := lapply(.SD, signif, 5), .SDcols = num]
  fwrite(res, sprintf("out/metrics/%s.tsv", sc), sep = "\t", na = "NA", quote = FALSE); cat(sc, ":", length(files), "result files,", nrow(res), "metrics\n")
}
