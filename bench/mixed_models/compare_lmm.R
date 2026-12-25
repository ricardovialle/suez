# ---- Mixed-model benchmark: which tool finds the optimum? -----------------------
# Makes: a check of the variance-ratio search of suez, GEMMA, FaST-LMM and lme4 against a dense grid of the likelihood each
#   one maximises, so that a different optimum is told apart from a different likelihood or reference distribution.
#   l = sigma2_g / sigma2_e for the kernel as given. Four likelihoods, computed here from the definition:
#     A  ML on the contrasts orthogonal to condition and covariates (suez; FaST-LMM lrt; the null REML of every tool)
#     B  REML with the SNP among the fixed effects (GEMMA Wald, FaST-LMM refit, lme4 REML)
#     D  ML on all samples with the kernel centred, H K H (GEMMA LRT: GEMMA always centres the kernel)
#     L  ML on all samples with the kernel as given (lme4 ML)
# Inputs:  data/<scenario>/, out/<scenario>/raw/ (run_gemma.R, run_fastlmm.py), suez lib/fix (fitted here for its log-likelihoods).
# Outputs: out/metrics/lmm_optimum_<scenario>_<kernel>.tsv, one line per tool and fit: likelihood, n, deficit (dense maximum
#   minus the likelihood at the tool's ratio, or minus its own reported maximum), ratio agreement, pairs at a bound or with two
#   maxima; out/<scenario>/raw/optimum_<kernel>.tsv.gz, every pair; raw/suez_gxe_<kernel>.tsv.gz, suez with
#   the 1 df interaction. Every fourth subset gene, all SNPs; lme4: the middle SNP per gene.
#   fit = null, snp, or int (SNP x condition, 1 df; for > 2 conditions the last condition against the others, as in GEMMA -gxe).
# How to run (on the server, from /path/to/suez_bench):
#   OMP_NUM_THREADS=1 Rscript scripts/compare_lmm.R G2_icc60 2 [default|grm|learned] [none|epc]
# ---------------------------------------------------------------------------------
a = commandArgs(TRUE); sc = a[1]; cores = as.integer(a[2]); kernel = if (length(a) > 2) a[3] else "default"; extra = if (length(a) > 3) a[4] else "none"
suppressPackageStartupMessages({ library(data.table); library(parallel); library(lme4); library(suez, lib.loc = "/path/to/suez_bench/lib/fix") }); setDTthreads(1)
d = function(f) file.path("data", sc, f); rawf = function(f) file.path("out", sc, "raw", f)
mat = function(f) { x = fread(d(f)); m = as.matrix(x[, -1]); rownames(m) = x[[1]]; m }
s = fread(d("samples.tsv")); Y = mat("expr.tsv.gz"); G = mat("geno.tsv.gz")[, s$donor]; N = nrow(s)
genes = fread(d("genes.tsv"))[subset == 1][seq(1, .N, 4)];   # as run_fastlmm.py lrt and refit
 snps = fread(d("snps.tsv")); ids = split(snps$snp, snps$gene)[genes$gene]
C = if (uniqueN(s$condition) > 1) model.matrix(~ factor(s$condition))[, -1, drop = FALSE]; q = NCOL(C) * !is.null(C)
covs = as.matrix(as.data.frame(s)[, grep("^cov_", names(s)), drop = FALSE])
if (extra == "epc") { e = fread(d("epcs.tsv")); covs = cbind(covs, as.matrix(e[match(s$sample, sample), -1])) }
K = switch(kernel, default = outer(s$donor, s$donor, "==") * 1, grm = mat("kinship.tsv")[s$donor, s$donor], learned = unname(as.matrix(fread(rawf("K_learned.tsv.gz")))))
tag = paste0(kernel, if (extra != "none") paste0("_", extra)); X0 = cbind(1, C, covs)

ev = function(M) pmax(eigen(M, symmetric = TRUE, only.values = TRUE)$values, 0)
Q = qr.Q(qr(X0), complete = TRUE)[, -seq_len(qr(X0)$rank)]; e = eigen(crossprod(Q, K %*% Q), symmetric = TRUE); R = Q %*% e$vectors
lam = pmax(e$values, 0); n = length(lam); Kc = K - rowMeans(K); Kc = t(Kc) - colMeans(Kc); lamD = ev((Kc + t(Kc)) / 2); lamL = ev(K)
flat = diff(range(lam)) < 1e-8 * max(lam)                                # K = I on the contrasts: the ratio has no effect
grid = c(0, 10^seq(-6, 6, .05)); W = 1 / (outer(grid, lam) + 1)          # ratios x contrasts
ld = function(l, ev) rowSums(log(outer(l, ev) + 1))
LD = list(A = ld(grid, lam), D = ld(grid, lamD), L = ld(grid, lamL)); LD$B = LD$A
# log-likelihood of one kind from the residual SS and the X'V^-1X determinant (relative to that at ratio 0)
value = function(kind, rss, logdet, xx, p) switch(kind,
  A = -.5 * (n * (log(rss / n) + 1 + log(2 * pi)) + logdet), B = -.5 * ((n - p) * (log(rss / (n - p)) + 1 + log(2 * pi)) + logdet + xx),
  -.5 * (N * (log(rss / N) + 1 + log(2 * pi)) + logdet))
# weighted sums at ratios W (rows): RSS and log|X'WX| - log|X'X| for 0, 1 or 2 tested columns
stat = function(W, y, x1 = NULL, x2 = NULL) {
  S = function(u, v) drop(W %*% (u * v)); yy = S(y, y); if (is.null(x1)) return(list(rss = yy, xx = 0))
  a11 = S(x1, x1); r = yy - S(x1, y)^2 / a11; xx = log(a11 / sum(x1^2)); if (is.null(x2)) return(list(rss = r, xx = xx))
  a12 = S(x1, x2); a22 = S(x2, x2) - a12^2 / a11; b = S(x2, y) - a12 * S(x1, y) / a11
  list(rss = r - b^2 / a22, xx = xx + log(a22 / (sum(x2^2) - sum(x1 * x2)^2 / sum(x1^2))))
}
at = function(kind, l, ...) { l = pmax(l, 0); z = stat(1 / (outer(l, lam) + 1), ...); value(kind, z$rss, ld(l, switch(kind, D = lamD, L = lamL, lam)), z$xx, length(list(...)) - 1) }
best = function(kind, z, p, ...) {                                        # every local maximum of the grid is refined
  v = value(kind, z$rss, LD[[kind]], z$xx, p); m = length(v); if (flat) return(c(ll = v[1], l = NA, peaks = 0))
  i = which(v >= c(-Inf, v[-m]) & v >= c(v[-1], -Inf) & c(TRUE, abs(diff(v)) > 1e-10 | v[-1] > max(v) - 1e-6))
  o = sapply(i, function(j) { lo = grid[max(1, j - 1)]; hi = grid[min(m, j + 1)]
    r = optimize(function(l) at(kind, l, ...), c(lo, hi), maximum = TRUE, tol = 1e-10 * hi); if (r$objective > v[j]) c(r$objective, r$maximum) else c(v[j], grid[j]) })
  k = which.max(o[1, ]); c(ll = o[1, k], l = o[2, k], peaks = sum(diff(sign(diff(v[abs(v - max(v)) < 20]))) < -1))
}

loc = function(r) setNames(r, c("geneid", "chr", "left", "right"))
last = if (q) (if (q == 1) s$condition else C[, q]) else 1
doMC::registerDoMC(cores); invisible(capture.output(sz <- map_interaction_qtl(Y, mat("geno.tsv.gz"), loc(as.data.frame(genes[, .(gene, chr, start, end)])),
  data.frame(snpid = snps$snp, chr = snps$chr, pos = snps$pos), data.frame(individual = s$donor, condition = last), sample_kernel = if (kernel == "default") NULL else K,
  normalization_approach = "none", permutation_approach = "none", covariates = if (ncol(X0) > 2) (if (q > 1) cbind(C[, -q, drop = FALSE], covs) else covs))))
sz = as.data.table(sz)[, c("l0", "l_geno", "l_interact") := lapply(.SD, `-`, n / 2 * log(2 * pi)), .SDcols = c("l0", "l_geno", "l_interact")]   # suez leaves the constant out
gm = fread(rawf(sprintf("gemma__%s.tsv.gz", tag)))
fwrite(sz[, .(gene, cis_snp, l0, l_geno, l_interact, p_geno, p_interact)], rawf(sprintf("suez_gxe_%s.tsv.gz", tag)), sep = "\t", na = "NA"); g0 = fread(rawf(sprintf("gemma__%s_null.tsv", tag)))
fl = function(t) { f = rawf(sprintf("fastlmm__%s_%s.tsv.gz", t, tag)); if (file.exists(f)) fread(f) }
f1 = fl("single"); f2 = fl("refit"); f3 = fl("lrt"); h2l = function(h) h / (1 - h) / mean(diag(K))   # FaST-LMM scales K to mean diagonal 1

one_gene = function(g) {
  y = drop(crossprod(R, Y[g, ])); id = ids[[g]]; XX = crossprod(R, t(G[id, , drop = FALSE])); XI = if (q) crossprod(R, t(G[id, , drop = FALSE]) * C[, q])
  S = sz[gene == g][match(id, cis_snp)]; M = gm[gene == g][match(id, snp)]; M0 = g0[gene == g]
  F = lapply(list(f1, f2, f3), function(f) if (!is.null(f)) f[gene == g][match(id, snp)])
  out = list(); add = function(i, tool, fit, kind, b, l = NA, ll = NA, at_l = NA) out[[length(out) + 1]] <<-
    data.table(gene = g, snp = i, tool, fit, kind, ll_dense = b[[1]], l_dense = b[[2]], peaks = b[[3]], l_tool = l, ll_tool = ll, ll_at = at_l)
  z = stat(W, y); A = best("A", z, 0, y); D = best("D", z, 0, y); ch = function(k, l, ...) if (flat || is.na(l)) NA else at(k, l, ...)
  add(NA, "suez", "null", "A", A, ll = S$l0[1]); add(NA, "gemma_reml", "null", "A", A, M0$l0_vg / M0$l0_ve, M0$logl0_reml, ch("A", M0$l0_vg / M0$l0_ve, y))
  add(NA, "gemma_ml", "null", "D", D, ll = M0$logl0_ml)
  if (!is.null(F[[1]])) add(NA, "fastlmm_reml", "null", "A", A, h2l(F[[1]]$h2[1]), NA, ch("A", h2l(F[[1]]$h2[1]), y))
  if (!is.null(F[[3]])) add(NA, "fastlmm_ml", "null", "A", A, h2l(F[[3]]$h2_null[1]), F[[3]]$l0[1], ch("A", h2l(F[[3]]$h2_null[1]), y))
  for (j in seq_along(id)) for (fit in c("snp", if (q) "int")) {
    x = c(list(y, XX[, j]), if (fit == "int") list(XI[, j])); p = length(x) - 1; z = do.call(stat, c(list(W), x)); it = fit == "int"
    b = lapply(c(A = "A", B = "B", D = "D"), function(k) do.call(best, c(list(k, z, p), x))); chx = function(k, l) do.call(ch, c(list(k, l), x))
    pre = if (it) "x_" else ""; v = function(c) M[[paste0(pre, c)]][j]
    add(id[j], "suez", fit, "A", b$A, ll = if (it) S$l_interact[j] else S$l_geno[j])
    add(id[j], "gemma_reml", fit, "B", b$B, v("l_remle"), NA, chx("B", v("l_remle"))); add(id[j], "gemma_ml", fit, "D", b$D, v("l_mle"), v("logl_H1"), chx("D", v("l_mle")))
    if (!is.null(F[[2]]) && !(it && q > 1)) { l = h2l(F[[2]][[if (it) "h2_int" else "h2"]][j]); add(id[j], "fastlmm_reml", fit, "B", b$B, l, F[[2]][[if (it) "ll_reml_int" else "ll_reml"]][j], chx("B", l)) }
    if (!is.null(F[[3]]) && !(it && q > 1)) { l = h2l(F[[3]][[if (it) "h2_int" else "h2"]][j]); add(id[j], "fastlmm_ml", fit, "A", b$A, l, F[[3]][[if (it) "l2" else "l1"]][j], chx("A", l)) }
    if (fit == "snp" && kernel == "default" && !flat && j == ceiling(length(id) / 2)) for (rl in c(TRUE, FALSE)) {
      D0 = data.frame(y = Y[g, ], x = G[id[j], ], donor = s$donor); X = X0[, -1, drop = FALSE]
      m = suppressMessages(suppressWarnings(lmer(if (ncol(X)) y ~ X + x + (1 | donor) else y ~ x + (1 | donor), D0, REML = rl, control = lmerControl(calc.derivs = FALSE))))
      l = getME(m, "theta")^2; k = if (rl) "B" else "L"; add(id[j], if (rl) "lme4_reml" else "lme4_ml", fit, k, if (rl) b$B else best("L", z, p, y, XX[, j]), l, if (rl) NA else as.numeric(logLik(m)), chx(k, l)) }
  }
  rbindlist(out)
}
stopifnot(all.equal(at("A", grid[c(50, 300)], drop(crossprod(R, Y[1, ]))), value("A", stat(W, drop(crossprod(R, Y[1, ])))$rss, LD$A, 0, 0)[c(50, 300)]))
r = mclapply(genes$gene, one_gene, mc.cores = cores); bad = sapply(r, inherits, "try-error"); if (any(bad)) stop(r[[which(bad)[1]]])
r = rbindlist(r)
r[, `:=`(def_at = ll_dense - ll_at, def_ll = ll_dense - ll_tool, bound = l_dense < 1e-5 | l_dense > 1e5, dl = abs(log10(pmax(l_tool, 1e-5) / pmax(l_dense, 1e-5))))]
fwrite(r, rawf(sprintf("optimum_%s.tsv.gz", tag)), sep = "\t", na = "NA")
mx = function(x) if (all(is.na(x))) NA_real_ else signif(max(x, na.rm = TRUE), 3); mn = function(x) if (all(is.na(x))) NA_real_ else signif(min(x, na.rm = TRUE), 3)
o = r[, .(n = .N, max_deficit_at_ratio = mx(def_at), n_deficit_1e4 = sum(def_at > 1e-4, na.rm = TRUE), max_deficit_inside = mx(def_at[!bound]), max_deficit_ll = mx(def_ll), min_deficit_ll = mn(def_ll), n_ll_1e3 = sum(def_ll > 1e-3, na.rm = TRUE),
  n_missing = sum(is.na(l_tool) & is.na(ll_tool)), max_dlog10_ratio = mx(dl), median_l = signif(median(l_dense), 4), median_l_tool = signif(median(l_tool, na.rm = TRUE), 4),
  n_at_zero = sum(l_dense < 1e-5, na.rm = TRUE), n_at_inf = sum(l_dense > 1e5, na.rm = TRUE), n_two_peaks = sum(peaks > 1)), by = .(tool, fit, kind)]
fwrite(cbind(scenario = sc, kernel = tag, o), sprintf("out/metrics/lmm_optimum_%s_%s.tsv", sc, tag), sep = "\t", na = "NA"); print(o)
