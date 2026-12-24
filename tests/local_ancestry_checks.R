# Checks of map_interaction_qtl(local_ancestry = ...) (run by R CMD check, or Rscript tests/local_ancestry_checks.R):
#   1. every likelihood equals the exact profile-ML reference (2 conditions, repeated samples, covariate)
#   2. one sample per individual and the default kernel: ancestry betas, SEs and p-values equal Tractor's
#      lm(y ~ cov + LA + G_1..G_k)
#   3. three ancestries; an ancestry with < 5 ALT alleles is dropped; read_tractor() reads Tractor's files
#   4. spline condition, an ancestry on one haplotype and an allele on 3 carriers: redundant term x basis columns left
#      out (exact likelihoods, rank-aware df, NA curve)
#   5. null calibration of p_interact with local ancestry and ns(age, 3)
suppressPackageStartupMessages({ library(suez); library(doMC) })
registerDoMC(1)
# These checks are of the maximum-likelihood fits with every covariate in the model (project_covariates = FALSE); the
# default, with the covariates projected out, is checked in tests/projection_checks.R.
map_interaction_qtl = function(...) suez::map_interaction_qtl(..., project_covariates = FALSE)
fails = 0
check = function(name, ok, detail = "") {
  cat(if (isTRUE(ok)) "PASS" else "FAIL", name, detail, "\n")
  if (!isTRUE(ok)) fails <<- fails + 1
}

sim_la = function(ni, k, ns, theta) {   # haplotype ancestry and alleles, no LD
  p = matrix(runif(ns * k, 0.2, 0.6), ns, k)
  G = H = replicate(k, matrix(0, ns, ni), simplify = FALSE)
  for (h in 1:2) {
    a = sapply(1:ni, function(i) sample.int(k, 1, prob = theta[i, ]))
    for (j in 1:ns) {
      al = rbinom(ni, 1, p[cbind(j, a)])
      for (b in 1:k) { H[[b]][j, ] = H[[b]][j, ] + (a == b); G[[b]][j, ] = G[[b]][j, ] + al * (a == b) }
    }
  }
  nm = paste0("anc", 1:k - 1)
  ids = paste0("I", 1:ni); sn = paste0("rs", 1:ns)
  f = function(L) { L = lapply(L, function(m) { dimnames(m) = list(sn, ids); m }); names(L) = nm; L }
  list(dosage = f(G), hapcount = f(H))
}
exact_ml = function(UX, Uy, lam) {
  UX = UX[, colSums(UX^2) > 1e-12, drop = FALSE]
  f = function(x) { h = 1 / (1 + 10^-x); d = h * lam + (1 - h); W = 1 / d
    b = solve(crossprod(UX, UX * W), crossprod(UX, Uy * W))
    -0.5 * length(Uy) - 0.5 * sum(log(sum((Uy - UX %*% b)^2 * W) / length(Uy) * d)) }
  xs = seq(-8, 8, length.out = 801); v = sapply(xs, f); pk = which(diff(sign(diff(v))) == -2) + 1
  max(v, sapply(pk, function(i) optimize(f, xs[c(i - 1, i + 1)], maximum = TRUE, tol = 1e-10)$objective))
}
std = function(x) if (sd(x) > 0) (x - mean(x)) / sd(x) else 0 * x

# 1. two conditions per individual, 2 ancestries, a covariate
set.seed(21)
ni = 150; k = 2; ns = 6
theta = cbind(rbeta(ni, 4, 2)); theta = cbind(theta, 1 - theta)
la = sim_la(ni, k, ns, theta)
ind = rep(paste0("I", 1:ni), 2); cond = rep(0:1, each = ni); N = 2 * ni
g0 = la$dosage$anc0[1, ind]; g1 = la$dosage$anc1[1, ind]; lh = la$hapcount$anc0[1, ind]
y = 0.3 * cond + 0.5 * g0 + 0.8 * g0 * cond + 0.2 * lh + theta[match(ind, paste0("I", 1:ni)), 1] +
  rnorm(ni, 0, 0.6)[match(ind, paste0("I", 1:ni))] + rnorm(N, 0, 0.7)
Y = rbind(gA = y); colnames(Y) = paste0("s", 1:N)
snploc = data.frame(snpid = rownames(la$dosage$anc0), chr = "1", pos = 1000 + 1:ns)
geneloc = data.frame(geneid = "gA", chr = "1", left = 1000, right = 1001)
anno = data.frame(individual = ind, condition = cond)
cov1 = cbind(global = theta[match(ind, paste0("I", 1:ni)), 1])
set.seed(1)
r = map_interaction_qtl(Y, NULL, geneloc, snploc, anno, normalization_approach = "none", cisdist = 100,
                        local_ancestry = la, covariates = cov1, permutation_approach = "boot")
check("one row per SNP, all tests", nrow(r) == ns && !anyNA(r[, c("p_geno", "p_het", "p_interact", "p_interact_het")]))
K = outer(ind, ind, "==") * 1
e = suez:::kernel_contrast_eigen(K); U = e$vectors; lam = e$values
UX0 = crossprod(U, cbind(std(cond), std(cov1[, 1])))
worst = 0
for (i in seq_len(ns)) {
  s = r$cis_snp[i]; l_ = la$hapcount$anc0[s, ind]; a0 = la$dosage$anc0[s, ind]; a1 = la$dosage$anc1[s, ind]
  cols = cbind(l_, a0, a1, a0 + a1, l_ * cond, a0 * cond, a1 * cond, (a0 + a1) * cond)
  cols = crossprod(U, apply(cols, 2, std))
  mods = list(l0 = 1, l_geno = 1:3, l_geno_shared = c(1, 4), l_interact_null = c(1:3, 5),
              l_interact = c(1:3, 5:7), l_interact_shared = c(1:3, 5, 8))
  for (m in names(mods)) worst = max(worst, abs(r[i, m] - exact_ml(cbind(UX0, cols[, mods[[m]], drop = FALSE]), drop(crossprod(U, y)), lam)))
}
check("local-ancestry log-likelihoods = exact profile ML", worst < 1e-6, sprintf("(%d fits, max diff %.2g)", 6 * ns, worst))
check("bootstrap columns", all(c("l_boot_interact_null", "l_boot_interact") %in% names(r)) && !anyNA(r$l_boot_interact))
check("G0 x condition detected", r$p_interact[1] < 1e-3 && r$p_interact_anc0[1] < r$p_interact_anc1[1])

# curves, one condition column: beta_a(c) = beta_a + c beta_interact_a, Var from the M2 covariance
rc = map_interaction_qtl(Y, NULL, geneloc, snploc, anno, normalization_approach = "none", cisdist = 100,
                         local_ancestry = la, covariates = cov1, permutation_approach = "none", curve_at = c(-1, 0, 1))
dd = 0
for (a in c("anc0", "anc1")) {
  b = function(c) rc[[paste0("beta_curve_", a, "_", c)]]; v = function(c) rc[[paste0("se_beta_curve_", a, "_", c)]]^2
  dd = max(dd, abs(b(1) - b(0) - rc[[paste0("beta_interact_", a)]]),
           abs((v(1) + v(-1)) / 2 - v(0) - rc[[paste0("se_interact_", a)]]^2))
}
check("local ancestry, curves: slope and SE match the per-ancestry interaction Wald terms; fits unchanged",
      dd < 1e-8 && max(abs(rc$l_interact - r$l_interact)) < 1e-10, sprintf("(max diff %.2g)", dd))
Gsum = la$dosage$anc0 + la$dosage$anc1
rcs = map_interaction_qtl(Y, Gsum, geneloc, snploc, anno, sample_kernel = NULL, normalization_approach = "none",
                          cisdist = 100, covariates = cov1, permutation_approach = "none", curve_at = c(-1, 0, 1))
check("local ancestry, curves: mu(cond) = standard mode's", max(abs(rc$mu_curve_1[1] - rcs$mu_curve_1[1]),
      abs(rc$se_mu_curve_1[1] - rcs$se_mu_curve_1[1])) < 1e-6)

# several condition columns (spline of a continuous condition): exact likelihoods, joint per-ancestry tests, curves
set.seed(24)
cc = rnorm(N); Bq = splines::ns(cc, df = 2)
yq = 0.5 * g0 + 0.8 * g0 * (cc^2 - 1) + sin(cc) + rnorm(ni, 0, 0.6)[match(ind, paste0("I", 1:ni))] + rnorm(N, 0, 0.7)
Yq = rbind(gA = yq); colnames(Yq) = colnames(Y)
annoq = data.frame(individual = ind); annoq$condition = Bq
gq = c(-1, 0, 1); Bgq = predict(Bq, gq); rownames(Bgq) = gq
rq = map_interaction_qtl(Yq, NULL, geneloc, snploc, annoq, normalization_approach = "none", cisdist = 100,
                         local_ancestry = la, covariates = cov1, permutation_approach = "none", curve_at = Bgq)
UX0q = crossprod(U, cbind(apply(Bq, 2, std), std(cov1[, 1]))); wq = 0
for (i in seq_len(ns)) {
  s = rq$cis_snp[i]; l_ = la$hapcount$anc0[s, ind]; a0 = la$dosage$anc0[s, ind]; a1 = la$dosage$anc1[s, ind]
  cols = crossprod(U, apply(cbind(l_, a0, a1, l_ * Bq, a0 * Bq[, 1], a1 * Bq[, 1], a0 * Bq[, 2], a1 * Bq[, 2]), 2, std))
  wq = max(wq, abs(rq$l_interact_null[i] - exact_ml(cbind(UX0q, cols[, 1:5]), drop(crossprod(U, yq)), lam)),
           abs(rq$l_interact[i] - exact_ml(cbind(UX0q, cols), drop(crossprod(U, yq)), lam)))
}
truth = 0.5 + 0.8 * (gq^2 - 1)
zq = abs((unlist(rq[1, paste0("beta_curve_anc0_", gq)]) - truth) / unlist(rq[1, paste0("se_beta_curve_anc0_", gq)]))
check("local ancestry, spline condition: exact likelihoods, df 4, per-ancestry joint tests, curve covers the truth",
      wq < 1e-6 && all(rq$df_interact == 4) && rq$p_interact_anc0[1] < 1e-3 && rq$p_interact_anc0[1] < rq$p_interact_anc1[1] &&
        !anyNA(rq$p_interact_anc1) && max(zq) < 4, sprintf("(max diff %.2g, max |z| %.2f)", wq, max(zq)))

# 2. one sample per individual, single condition: Tractor's linear model
set.seed(22)
ni = 120; la2 = sim_la(ni, 2, 5, cbind(rep(0.7, ni), rep(0.3, ni)))
ids = paste0("I", 1:ni); age = rnorm(ni)
y2 = 0.4 * la2$dosage$anc0[2, ] + 0.3 * age + rnorm(ni)
Y2 = rbind(gB = y2); colnames(Y2) = ids
r2 = map_interaction_qtl(Y2, NULL, data.frame(geneid = "gB", chr = "1", left = 1000, right = 1001), snploc[1:5, ],
                         data.frame(individual = ids, condition = 1), normalization_approach = "none", cisdist = 100,
                         local_ancestry = la2, covariates = cbind(age = age), permutation_approach = "none")
db = ds = dp = 0
for (i in seq_len(nrow(r2))) {
  s = r2$cis_snp[i]
  fit = summary(lm(y2 ~ age + la2$hapcount$anc0[s, ] + la2$dosage$anc0[s, ] + la2$dosage$anc1[s, ]))$coefficients
  db = max(db, abs(c(r2$beta_anc0[i], r2$beta_anc1[i]) - fit[4:5, 1]))
  ds = max(ds, abs(c(r2$se_anc0[i], r2$se_anc1[i]) - fit[4:5, 2]))
  dp = max(dp, abs(log(c(r2$p_anc0[i], r2$p_anc1[i]) / fit[4:5, 4])))
}
check("one sample per individual: betas = Tractor lm", db < 1e-8, sprintf("(max diff %.2g)", db))
check("one sample per individual: SEs and p-values = Tractor lm", ds < 1e-8 && dp < 1e-8, sprintf("(max diff %.2g, %.2g)", ds, dp))
check("no interaction columns for a single condition", all(is.na(r2$p_interact)) && all(r2$df_interact == 0))

# 3. three ancestries, a rare ancestry-specific allele, read_tractor()
set.seed(23)
ni = 200; th3 = matrix(rep(c(0.5, 0.3, 0.2), each = ni), ni)
la3 = sim_la(ni, 3, 4, th3)
la3$dosage$anc2[4, ] = 0; la3$dosage$anc2[4, which(la3$hapcount$anc2[4, ] > 0)[1:2]] = 1   # 2 ALT alleles on anc2
la3$dosage$anc0[3, ] = la3$hapcount$anc0[3, ]                                                # every anc0 haplotype ALT
y3 = 1.0 * la3$dosage$anc1[1, ] + rnorm(ni); Y3 = rbind(gC = y3); colnames(Y3) = paste0("I", 1:ni)
r3 = map_interaction_qtl(Y3, NULL, data.frame(geneid = "gC", chr = "1", left = 1000, right = 1001), snploc[1:4, ],
                         data.frame(individual = paste0("I", 1:ni), condition = 1), normalization_approach = "none",
                         cisdist = 100, local_ancestry = la3, permutation_approach = "none")
check("three ancestries: joint df 3, heterogeneity df 2", r3$df_geno[1] == 3 && r3$df_het[1] == 2 && r3$p_geno[1] < 1e-3)
check("ancestry with < 5 ALT alleles dropped", r3$df_geno[4] == 2 && is.na(r3$beta_anc2[4]) && !is.na(r3$beta_anc0[4]))
check("ancestry with < 5 REF alleles dropped (collinear with LA)", r3$df_geno[3] == 2 && is.na(r3$beta_anc0[3]) && is.finite(r3$p_geno[3]) && r3$p_geno[3] > 0)

# third ancestry absent at the locus: the local-ancestry columns are collinear (hapcounts sum to 2); the
# genotype effects stay identified and equal those of the two-ancestry model
la4 = sim_la(ni, 2, 4, cbind(rep(0.6, ni), rep(0.4, ni)))
for (m in c("dosage", "hapcount")) { la4[[m]]$anc2 = la4[[m]]$anc0 * 0 }
y4 = 0.8 * la4$dosage$anc0[1, ] + rnorm(ni); Y4 = rbind(gD = y4); colnames(Y4) = paste0("I", 1:ni)
fit4 = function(la) map_interaction_qtl(Y4, NULL, data.frame(geneid = "gD", chr = "1", left = 1000, right = 1001), snploc[1:4, ],
  data.frame(individual = paste0("I", 1:ni), condition = 1), normalization_approach = "none", cisdist = 100,
  local_ancestry = la, permutation_approach = "none")
r4 = fit4(la4); r2a = fit4(list(dosage = la4$dosage[1:2], hapcount = la4$hapcount[1:2]))
check("absent third ancestry: identified genotype effects equal the two-ancestry fit",
      all(is.finite(r4$se_anc0)) && all(r4$se_anc0 > 0) && max(abs(r4$beta_anc0 - r2a$beta_anc0)) < 1e-8 &&
        max(abs(r4$l_geno - r2a$l_geno)) < 1e-8, sprintf("(max |dbeta| %.2g)", max(abs(r4$beta_anc0 - r2a$beta_anc0))))

td = file.path(tempdir(), "tractor_files"); dir.create(td, showWarnings = FALSE)
for (a in 0:1) for (type in c("dosage", "hapcount")) {
  m = la2[[type]][[a + 1]]
  out = data.frame(CHROM = "chr22", POS = snploc$pos[1:5], ID = c(".", "rs2", "rs3", ".", "rs5"), REF = "A", ALT = "G", m, check.names = FALSE)
  write.table(out, gzfile(file.path(td, sprintf("toy.anc%d.%s.txt.gz", a, type))), sep = "\t", quote = FALSE, row.names = FALSE)
}
rt = read_tractor(file.path(td, "toy"), ancestry_names = c("AFR", "EUR"))
check("read_tractor reads Tractor files", identical(names(rt$dosage), c("AFR", "EUR")) &&
        all(rt$dosage$EUR == la2$dosage$anc1) && all(rt$hapcount$AFR == la2$hapcount$anc0) &&
        identical(rt$snploc$snpid, c("chr22:1001:A:G", "rs2", "rs3", "chr22:1004:A:G", "rs5")))
unlink(td, recursive = TRUE)

# 4. spline condition with an ancestry carried by one individual and an ancestry-specific allele on two (PARDoS chr22:
#    one EAS haplotype in 574 donors gave LA_EAS x basis columns equal to LA_EAS, kept by the C++ pivot tolerance after
#    rounding, and joint p_interact = 0 for SNPs without effect). Redundant x C columns are left out per SNP: the
#    likelihoods equal the exact ML, the LRT df counts only estimable G x C terms, and curves are NA where they are not.
set.seed(31)
xs = cbind(one = c(1, rep(0, 99)), two = c(1, 2, rep(0, 98)), four = c(1, 1, 2, 1, rep(0, 96)), rnd = rbinom(100, 2, .3), const = 2)
Cx = splines::ns(runif(100), df = 3); rx = suez:::redundant_xc(xs, Cx)
brute = t(apply(xs, 2, function(x) sapply(1:3, function(j) {   # 1 - R^2 of x C_j on 1, C, x, x C_1..C_(j-1) by QR
  v = x * Cx[, j]; sum(qr.resid(qr(cbind(1, Cx, x, x * Cx[, seq_len(j - 1)])), v)^2) < 1e-8 * sum(v^2) })))
check("redundant_xc: x C_j in the span of 1, C, x and the earlier x C (= QR residual)", all(rx == brute) &&
      all(rx[c(1, 5), ]) && identical(rx[2, ], c(FALSE, TRUE, TRUE)) && !any(rx[4, ]))
ni = 300; k = 3; ns = 30
anc = cbind(sample(c(1, 3), ni, TRUE, c(.3, .7)), sample(c(1, 3), ni, TRUE, c(.3, .7))); anc[1, 1] = 2   # one anc1 haplotype
la4 = list(dosage = list(), hapcount = list())
for (b in 1:k) {
  la4$hapcount[[b]] = matrix(rowSums(anc == b), ns, ni, byrow = TRUE)
  la4$dosage[[b]] = matrix(rbinom(ns * ni, 1, .3), ns) * (matrix(anc[, 1] == b, ns, ni, byrow = TRUE)) +
    matrix(rbinom(ns * ni, 1, .3), ns) * (matrix(anc[, 2] == b, ns, ni, byrow = TRUE))
}
la4$dosage[[1]][1, ] = 0; la4$dosage[[1]][1, which(anc[, 1] == 1 & anc[, 2] == 1)[1:3]] = c(2, 2, 1)   # SNP 1: 5 anc0 ALT copies on 3 donors
names(la4$dosage) = names(la4$hapcount) = paste0("anc", 1:k - 1)
ids4 = paste0("J", 1:ni); sn4 = paste0("v", 1:ns)
for (t in c("dosage", "hapcount")) la4[[t]] = lapply(la4[[t]], function(m) { dimnames(m) = list(sn4, ids4); m })
age4 = runif(ni, 40, 99); B4 = splines::ns(age4, df = 3); anno4 = data.frame(individual = ids4); anno4$condition = B4
y4 = rbind(g = rnorm(ni) + B4[, 2]); colnames(y4) = ids4
sl4 = data.frame(snpid = sn4, chr = "1", pos = 1000 + 1:ns); gl4 = data.frame(geneid = "g", chr = "1", left = 1000, right = 1001)
r4 = map_interaction_qtl(y4, NULL, gl4, sl4, anno4, normalization_approach = "none", cisdist = 1e4, local_ancestry = la4,
                         permutation_approach = "none", curve_at = predict(B4, c(50, 70, 90)))
U4 = crossprod(diag(ni), qr.Q(qr(matrix(1, ni, 1)), complete = TRUE)[, -1]); lam4 = rep(1, ni - 1)
UX04 = crossprod(U4, apply(B4, 2, std)); w4 = 0
exact_qr = function(UX, Uy, lam) {   # exact_ml with QR solves (collinear columns allowed)
  f = function(x) { h = 1 / (1 + 10^-x); d = h * lam + (1 - h)
    -0.5 * length(Uy) - 0.5 * sum(log(sum(qr.resid(qr(UX / sqrt(d)), Uy / sqrt(d))^2) / length(Uy) * d)) }
  max(optimize(f, c(-8, 8), maximum = TRUE)$objective, f(-30)) }
for (i in c(1, 2, 3)) {
  s = r4$cis_snp[i]; h = lapply(la4$hapcount, function(m) m[s, ]); g = lapply(la4$dosage, function(m) m[s, ])
  g = lapply(1:k, function(b) if (sum(g[[b]]) >= 5 && sum(h[[b]] - g[[b]]) >= 5) g[[b]] else 0 * g[[b]])   # la_gene's allele-count rule
  M1c = cbind(h[[1]], h[[2]], g[[1]], g[[2]], g[[3]], h[[1]] * B4, h[[2]] * B4)
  M2 = cbind(M1c, g[[1]] * B4, g[[2]] * B4, g[[3]] * B4)
  w4 = max(w4, abs(r4$l_interact_null[i] - exact_qr(cbind(UX04, crossprod(U4, apply(M1c, 2, std))), drop(crossprod(U4, y4[1, ])), lam4)),
           abs(r4$l_interact[i] - exact_qr(cbind(UX04, crossprod(U4, apply(M2, 2, std))), drop(crossprod(U4, y4[1, ])), lam4)))
}
check("one-haplotype ancestry, spline condition: likelihoods = exact ML", w4 < 1e-6, sprintf("(max diff %.2g)", w4))
check("G x basis on 3 carriers: df 2 + 3 (not 3 + 3), anc0 curve and joint test NA",
      r4$df_interact[1] == 5 && all(r4$df_interact[-1] == 6) && is.na(r4$p_interact_anc0[1]) &&
        is.na(r4$beta_curve_anc0_1[1]) && !anyNA(r4$beta_curve_anc2_1))

# 5. calibration under the null with LA and a spline condition: one random SNP per gene, independent y per gene. The
#    LRTs use an F reference (lrt_p); with chi-square they were anti-conservative at small n (here lambda of p_interact
#    ~1.4 on ~9 df). The band also catches the collinearity failure (p ~ 0).
set.seed(32)
ng = 300; Y5 = matrix(rnorm(ng * ni), ng, dimnames = list(paste0("g", 1:ng), ids4)); Y5 = Y5 + rep(B4[, 2], each = ng)
gl5 = data.frame(geneid = rownames(Y5), chr = "1", left = 1000 + sample(ns, ng, TRUE), right = 0); gl5$right = gl5$left
r5 = map_interaction_qtl(Y5, NULL, gl5, sl4, anno4, normalization_approach = "none", cisdist = 0.5, local_ancestry = la4,
                         permutation_approach = "none")
p5 = r5$p_interact[!is.na(r5$p_interact)]
lam = function(p) median(qchisq(p, 1, lower.tail = FALSE)) / qchisq(0.5, 1)
lam5 = lam(p5); lam5g = lam(r5$p_geno[!is.na(r5$p_geno)])
check("null calibration (LA + ns(age, 3)): lambda ~ 1, no extreme p", length(p5) > 250 && lam5 > 0.8 && lam5 < 1.2 &&
        lam5g > 0.8 && lam5g < 1.2 && min(p5) > 1e-5,
      sprintf("(%d genes, lambda p_interact %.2f, p_geno %.2f, min p %.2g)", length(p5), lam5, lam5g, min(p5)))

cat(fails, "failure(s)\n")
if (fails > 0) stop(fails, " check(s) failed")
