# ---- Mixed-model benchmark: reference models ------------------------------------
# Makes: independent reference tests to judge the tools against. Modes:
#   exact    exact F tests from donor means (eQTL) and within-donor contrasts (G x condition): the textbook answer for a
#            balanced design without covariates (G1, G2*, G3, G6*, G7; C* with pb). All genes and SNPs.
#   gls      independent dense likelihood written from the definition in the suez README (contrasts orthogonal to condition
#            and covariates, one variance ratio, LRT with F reference), for any kernel: same donor, or <kernel> = grm.
#            Subset genes, all SNPs. A check of the numerics, not of the choice of model.
#   lme4     lme4 ML likelihood-ratio tests (chi-square), donor random intercept. Subset genes, <nsnp> SNPs per gene.
#   satt     lmerTest REML with Satterthwaite df (t and F tests). Same genes and SNPs as lme4.
#   kr       pbkrtest Kenward-Roger F tests (REML). Same genes; slow, use nsnp = 1.
#   glmer    lme4 Poisson GLMM of the counts, log library-size offset, donor random intercept (C*), LRT. nsnp = 1.
# The causal SNP is always among the <nsnp> SNPs; the others are evenly spaced.
# Inputs:  data/<scenario>/ (simulate.R).   Outputs: <out> (gene, snp, beta, se, p, p_int).
# How to run (on the server, from /path/to/suez_bench):
#   OMP_NUM_THREADS=1 bash scripts/timed.sh G4 reference satt 4 \
#     Rscript scripts/run_reference.R G4 satt 4 out/G4/reference__satt.tsv.gz [nsnp, default 10] [default|grm|pb]
# ---------------------------------------------------------------------------------
a = commandArgs(TRUE); sc = a[1]; mode = a[2]; cores = as.integer(a[3]); out = a[4]
nsnp = if (length(a) > 4) as.integer(a[5]) else 10L; extra = if (length(a) > 5) a[6] else "default"
stopifnot(mode %in% c("exact", "gls", "lme4", "satt", "kr", "glmer"), extra %in% c("default", "grm", "pb"))
suppressPackageStartupMessages({ library(data.table); library(parallel); library(lmerTest) }); setDTthreads(1)
d = function(f) file.path("data", sc, f)
mat = function(f) { x = fread(d(f)); m = as.matrix(x[, -1]); rownames(m) = x[[1]]; m }
pre = if (extra == "pb") "pb_" else ""
s = fread(d(paste0(pre, "samples.tsv"))); Y = if (mode == "glmer") mat("counts.tsv.gz") else mat(paste0(pre, "expr.tsv.gz"))
G = mat("geno.tsv.gz"); genes = fread(d("genes.tsv")); snps = fread(d("snps.tsv")); truth = fread(d("truth.tsv"))
stopifnot(identical(colnames(Y), s$sample))
cond = factor(s$condition); one = nlevels(cond) == 1; donor = s$donor
covs = as.matrix(as.data.frame(s)[, grep("^cov_", names(s)), drop = FALSE])
X0 = cbind(if (one) matrix(1, nrow(s), 1) else model.matrix(~ cond), covs)   # with the intercept
ids = split(snps$snp, snps$gene)
row = function(snp, beta, se, p, p_int) data.frame(snp = snp, beta = beta, se = se, p = p, p_int = p_int)

if (mode == "exact") {
  k = nlevels(cond); tab = table(donor, cond); stopifnot(all(tab == 1), !ncol(covs)); o = order(donor, cond); n = nrow(tab)
  A = t(Y)[o, , drop = FALSE]; dim(A) = c(k, n, nrow(Y)); G = G[, rownames(tab)]
  W = if (k > 1) contr.helmert(k) %*% diag(1 / sqrt(colSums(contr.helmert(k)^2)), k - 1)   # orthonormal contrasts
  one_gene = function(g) {
    y = A[, , match(g, rownames(Y))]; if (k == 1) y = matrix(y, 1)
    x = t(G[ids[[g]], , drop = FALSE]); x = sweep(x, 2, colMeans(x)); sxx = colSums(x^2)
    m = colMeans(y); m = m - mean(m); b = colSums(x * m) / sxx; rss = sum(m^2) - b^2 * sxx; se = sqrt(rss / (n - 2) / sxx)
    p_int = NA_real_
    if (k > 1) { cc = t(y) %*% W; cc = sweep(cc, 2, colMeans(cc)); ss = rowSums(crossprod(x, cc)^2) / sxx
      p_int = pf((ss / (k - 1)) / ((sum(cc^2) - ss) / ((n - 2) * (k - 1))), k - 1, (n - 2) * (k - 1), lower.tail = FALSE) }
    row(ids[[g]], b, se, 2 * pt(-abs(b / se), n - 2), p_int)
  }
  todo = genes$gene
} else {
  todo = genes[subset == 1, gene]
  if (mode != "gls") ids = sapply(todo, function(g) { i = ids[[g]]; cs = truth$snp[match(g, truth$gene)]
    e = i[unique(round(seq(1, length(i), length.out = nsnp + 2)[-c(1, nsnp + 2)]))]
    if (is.na(cs)) e else unique(c(cs, e))[seq_len(min(nsnp, length(i)))] }, simplify = FALSE)
}

if (mode == "gls") {
  K = if (extra == "grm") mat("kinship.tsv")[donor, donor] else outer(donor, donor, "==") * 1
  Q = qr.Q(qr(X0), complete = TRUE)[, -seq_len(qr(X0)$rank)]; e = eigen(crossprod(Q, K %*% Q), symmetric = TRUE)
  R = Q %*% e$vectors; lam = pmax(e$values, 0); lam = lam / mean(lam); n = length(lam); C = if (one) NULL else model.matrix(~ cond)[, -1, drop = FALSE]
  ll0 = function(h, y) { v = h * lam + 1 - h; -.5 * (n * log(sum(y^2 / v) / n) + sum(log(v))) }
  ll1 = function(h, y, X) { v = h * lam + 1 - h; w = 1 / sqrt(v); r = .lm.fit(X * w, y * w)   # residual SS from the effects
    -.5 * (n * log(sum(r$effects[-seq_len(r$rank)]^2) / n) + sum(log(v))) }
  grid = c(0, 10^seq(-4, -1, .5), seq(.15, .85, .1), 1 - 10^seq(-1, -5, -.5))
  best = function(f) { v = sapply(grid, f); i = which.max(v)
    o = optimize(f, grid[c(max(1, i - 1), min(length(grid), i + 1))], maximum = TRUE, tol = 1e-9)
    if (o$objective > v[i]) c(o$objective, o$maximum) else c(v[i], grid[i]) }
  pF = function(lr, df, q) pf((exp(max(lr, 0) / n) - 1) * (n - q) / df, df, n - q, lower.tail = FALSE)
  one_gene = function(g) {
    y = drop(crossprod(R, Y[g, ])); l0 = best(function(h) ll0(h, y))[1]
    rbindlist(lapply(ids[[g]], function(i) {
      x = G[i, donor]; x1 = crossprod(R, x); f1 = best(function(h) ll1(h, y, x1)); p_int = NA_real_
      if (!one) { x2 = crossprod(R, cbind(x, x * C)); q = qr(x2)$rank; p_int = pF(2 * (best(function(h) ll1(h, y, x2))[1] - f1[1]), q - 1, q) }
      w = 1 / (f1[2] * lam + 1 - f1[2]); sxx = sum(w * x1^2); b = sum(w * x1 * y) / sxx
      row(i, b, sqrt(sum(w * (y - x1 * b)^2) / n / sxx), pF(2 * (f1[1] - l0), 1, 1), p_int) }))
  }
} else if (mode != "exact") {
  D = data.frame(donor = donor, cond = cond, covs)
  if (mode == "glmer") D$off = log(s$libsize / mean(s$libsize))
  base = paste(c("y ~ 1", if (!one) "cond", colnames(covs), if (mode == "glmer") "offset(off)", "(1 | donor)"), collapse = " + ")
  ctl = lmerControl(calc.derivs = FALSE, check.conv.singular = "ignore")
  pois = function(f, D, opt) glmer(as.formula(f), D, poisson, control = glmerControl(calc.derivs = FALSE, optimizer = opt, check.conv.singular = "ignore"))
  fit = function(f, D, REML) if (mode == "glmer") tryCatch(pois(f, D, "bobyqa"), error = function(e)   # "Downdated VtV is not positive definite"
    tryCatch(pois(f, D, "nloptwrap"), error = function(e) pois(f, D, "Nelder_Mead"))) else
    if (REML) lmerTest::lmer(as.formula(f), D, control = ctl) else lme4::lmer(as.formula(f), D, REML = FALSE, control = ctl)
  lrt = function(big, small) { a = logLik(big); b = logLik(small); pchisq(2 * max(0, a - b), attr(a, "df") - attr(b, "df"), lower.tail = FALSE) }
  int = "+ g + g:cond"
  one_gene = function(g) {
    D$y = Y[g, ]; m0 = if (mode %in% c("lme4", "glmer")) fit(base, D, FALSE)
    rbindlist(lapply(ids[[g]], function(i) tryCatch({
      D$g = G[i, donor]; p_int = NA_real_
      m1 = fit(paste(base, "+ g"), D, is.null(m0)); b = coef(summary(m1))["g", ]
      m2 = if (!one) fit(paste(base, int), D, is.null(m0))
      if (!one) { nm = names(fixef(m2)); L = diag(length(nm))[grep(":", nm), , drop = FALSE] }
      if (mode %in% c("lme4", "glmer")) { p = lrt(m1, m0); if (!one) p_int = lrt(m2, m1) }
      if (mode == "satt") { p = b[["Pr(>|t|)"]]; if (!one) p_int = lmerTest::contest(m2, L)[["Pr(>F)"]] }
      if (mode == "kr") {
        L1 = matrix(as.numeric(names(fixef(m1)) == "g"), 1); p = lmerTest::contest(m1, L1, ddf = "Kenward-Roger")[["Pr(>F)"]]
        if (!one) p_int = lmerTest::contest(m2, L, ddf = "Kenward-Roger")[["Pr(>F)"]] }
      row(i, b[["Estimate"]], b[["Std. Error"]], p, p_int)
    }, error = function(e) { message(g, " ", i, ": ", conditionMessage(e)); row(i, NA, NA, NA, NA) })))
  }
}
t0 = proc.time()[["elapsed"]]
r = mclapply(todo, function(g) cbind(gene = g, one_gene(g)), mc.cores = cores, mc.preschedule = FALSE)
bad = sapply(r, inherits, "try-error"); if (any(bad)) stop(sum(bad), " genes failed: ", r[[which(bad)[1]]])
r = rbindlist(r); cat(sprintf("fit_s %.1f tests %d NA %d\n", proc.time()[["elapsed"]] - t0, nrow(r), sum(is.na(r$p))))
fwrite(r, out, sep = "\t", na = "NA", quote = FALSE)
