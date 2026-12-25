# Checks of the default fits, with the condition and covariates projected out (project_covariates = TRUE; run by
# R CMD check, or Rscript tests/projection_checks.R). The other two test files check project_covariates = FALSE.
#   1. standard and local-ancestry mode, numeric and ns(3) condition, dense GRM and the default kernel, repeated samples,
#      13 covariates (one collinear, two constant within individuals): likelihood ratios, F-reference p-values and df,
#      effects, SEs, beta and mu curves equal an independent reference: explicit contrasts orthogonal to [1, X0], dense
#      eigen(), 1-d optimisation over h, GLS by solve() (REML with respect to X0)
#   2. one sample per individual, default kernel (OLS): p-values equal lm()'s F tests and project_covariates = FALSE
#   3. kernel_eigen() + la_gene / suez_fit_gene, as a pipeline calls them, equal map_interaction_qtl
#   4. a SNP equal to a covariate: absent term (p_geno 1, effect NA), as without projection
#   5. refusals: non-PSD kernel (also when the covariates hide it), sigma2 not identifiable, no residual df
#   6. bootstrap columns; identical results with 1 and 4 threads; rotate-once = per-gene rotation
# Inputs: none (simulated). Outputs: PASS / FAIL lines; stops if a check fails.
suppressPackageStartupMessages({ library(suez); library(doMC) })
registerDoMC(1)
fails = 0
check = function(name, ok, detail = "") {
  cat(if (isTRUE(ok)) "PASS" else "FAIL", name, detail, "\n"); if (!isTRUE(ok)) fails <<- fails + 1
}
errmsg = function(expr) tryCatch({ expr; "" }, error = function(e) conditionMessage(e))
std = function(x) if (sd(x) > 0) (x - mean(x)) / sd(x) else 0 * x
eig0 = function(K, X0) {                                    # contrasts orthogonal to [1, X0]
  q = qr(cbind(1, X0)); Q = qr.Q(q, complete = TRUE)[, -seq_len(q$rank)]
  e = eigen(crossprod(Q, K %*% Q), symmetric = TRUE); list(U = Q %*% e$vectors, lam = pmax(e$values, 0))
}
fit0 = function(X, y, e) {                                  # ML on those contrasts: l, b, V, s2k, s2
  uy = drop(crossprod(e$U, y)); UX = crossprod(e$U, X); n = length(uy)
  f = function(x) { h = 1 / (1 + 10^-x); d = h * e$lam + 1 - h; W = 1 / d
    if (ncol(UX)) { A = crossprod(UX, UX * W); b = solve(A, crossprod(UX, uy * W), tol = 1e-30); r = uy - UX %*% b } else { A = b = NULL; r = uy }
    s = sum(r^2 * W) / n; list(l = -0.5 * n * (1 + log(s)) - 0.5 * sum(log(d)), b = drop(b), A = A, s = s, h = h) }
  xs = c(-300, seq(-7, 7, length.out = 141)); v = sapply(xs, function(x) f(x)$l); i = which.max(v)
  o = if (i == 1) xs[1] else optimize(function(x) f(x)$l, xs[c(max(2, i - 1), min(142, i + 1))], maximum = TRUE, tol = 1e-9)$maximum
  r = f(o); c(r, list(V = if (ncol(UX)) r$s * solve(r$A, tol = 1e-30), s2k = r$s * r$h, s2 = r$s * (1 - r$h), n = n))
}
Fp = function(f1, f0, df, p1) pf((exp(2 * (f1$l - f0$l) / f1$n) - 1) * (f1$n - p1) / df, df, f1$n - p1, lower.tail = FALSE)

# ---- 1
set.seed(42)
nd = 110; inds = paste0("I", 1:nd); ind = rep(inds, sample(1:3, nd, TRUE)); N = length(ind); ns = 5; sn = paste0("rs", 1:ns)
Zg = scale(matrix(rbinom(nd * 1500, 2, 0.3), nd)); grm = tcrossprod(Zg) / ncol(Zg); K1 = grm[match(ind, inds), match(ind, inds)]
K2 = outer(ind, ind, "==") * 1
la = local({ A = lapply(1:2, function(h) matrix(sample(1:3, ns * nd, TRUE, c(.5, .3, .2)), ns)); G = lapply(1:2, function(h) matrix(rbinom(ns * nd, 1, .4), ns))
  f = function(g) { L = lapply(1:3, function(a) { m = g(a); dimnames(m) = list(sn, inds); m }); names(L) = c("A", "B", "C"); L }
  list(dosage = f(function(a) (A[[1]] == a) * G[[1]] + (A[[2]] == a) * G[[2]]), hapcount = f(function(a) (A[[1]] == a) + (A[[2]] == a))) })
G = Reduce(`+`, la$dosage)
cond = 60 + 8 * rnorm(N)
cv = cbind(matrix(rnorm(N * 10), N), matrix(rnorm(nd * 2), nd)[match(ind, inds), ]); cv = cbind(cv, cv[, 1] + cv[, 2])
colnames(cv) = paste0("c", 1:13)
u = drop(crossprod(chol(K1 + 1e-6 * diag(N)), rnorm(N)))
y = 0.5 * drop(cv %*% rnorm(13)) + 0.4 * G[1, ind] + 0.05 * G[1, ind] * (cond - 60) + 0.05 * cond + 0.8 * u +
  0.6 * rnorm(nd)[match(ind, inds)] + rnorm(N, 0, 0.7)
Y = matrix(y, 1, dimnames = list("g", paste0("s", 1:N)))
sl = data.frame(snpid = sn, chr = "1", pos = 100 + 1:ns); gl = data.frame(geneid = "g", chr = "1", left = 100, right = 101)
run = function(cond, K, LA, cv. = cv, Y. = Y, perm = "none", ...) {
  a = data.frame(individual = ind); a$condition = cond
  map_interaction_qtl(Y., if (!LA) G, gl, sl, a, sample_kernel = K, normalization_approach = "none", permutation_approach = perm,
                      cisdist = 100, covariates = cv., local_ancestry = if (LA) la, ...)
}
B = splines::ns(cond, df = 3); at = c(50, 60, 70)
for (kn in c("GRM", "default")) for (sp in c(FALSE, TRUE)) {
  C = if (sp) unclass(B)[, 1:3] else cbind(cond); q = ncol(C); At = if (sp) unclass(predict(B, at))[, 1:3] else cbind(at); rownames(At) = at
  K = if (kn == "GRM") K1 else K2; Kin = if (kn == "GRM") K1; X0 = cbind(C, cv); e = eig0(K, X0); H = cbind(1, At); p0 = 13 + q - 1
  f0 = fit0(matrix(0, N, 0), y, e)
  # mu curve: GLS of the full null design at the projected fit's variances
  E1 = eig0(K, matrix(0, N, 0)); W = 1 / (f0$s2k * E1$lam + f0$s2); UX = crossprod(E1$U, cbind(C, cv[, -13]))
  V0 = solve(crossprod(UX, UX * W), tol = 1e-30); b0 = V0 %*% crossprod(UX, W * crossprod(E1$U, y)); j = 1:q
  mu = c(At %*% b0[j], sqrt(rowSums((At %*% V0[j, j]) * At)))
  rel = function(a, b) max(abs(a - b) / pmax(abs(b), 1e-3)); d = NULL
  r = run(if (sp) B else cond, Kin, FALSE, curve_at = At)
  mc = c(paste0("mu_curve_", at), paste0("se_mu_curve_", at))
  for (s in 1:ns) {
    g = G[s, ind]; f1 = fit0(cbind(g), y, e); f2 = fit0(cbind(g, g * C), y, e)
    d = rbind(d, c(LR = max(abs(c(r$l_geno[s] - r$l0[s], r$l_interact[s] - r$l_geno[s]) - c(f1$l - f0$l, f2$l - f1$l))),
      p = max(abs(log(c(r$p_geno[s], r$p_interact[s]) / c(Fp(f1, f0, 1, 1), Fp(f2, f1, q, 1 + q))))),
      b = rel(c(r$beta_geno[s], r$se_geno[s]), c(f1$b, sqrt(f1$V))),
      curve = rel(unlist(r[s, c(paste0("beta_curve_", at), paste0("se_beta_curve_", at))]), c(H %*% f2$b, sqrt(rowSums((H %*% f2$V) * H)))),
      mu = rel(unlist(r[s, mc]), mu)))
  }
  check(sprintf("standard, %s kernel, %s: = REML reference", kn, if (sp) "ns(3)" else "numeric"),
        max(d) < 1e-4 && all(r$df_interact == q), paste(colnames(d), signif(apply(d, 2, max), 2), collapse = ", "))
  d = NULL; r = run(if (sp) B else cond, Kin, TRUE, curve_at = At)
  for (s in 1:ns) {
    L = sapply(la$hapcount[-3], function(m) m[s, ind]); D = sapply(la$dosage, function(m) m[s, ind]); S = rowSums(D)
    xC = function(M) do.call(cbind, lapply(1:q, function(j) M * C[, j]))
    M = list(M0 = L, M1 = cbind(L, D), M1s = cbind(L, S), M1c = cbind(L, D, xC(L)), M2 = cbind(L, D, xC(L), xC(D)), M2s = cbind(L, D, xC(L), xC(cbind(S))))
    f = lapply(M, fit0, y = y, e = e); P = sapply(M, ncol); n = f$M1$n
    lr = c(f$M1$l - f$M0$l, f$M1$l - f$M1s$l, f$M2$l - f$M1c$l, f$M2$l - f$M2s$l)
    pf0 = c(Fp(f$M1, f$M0, 3, P[["M1"]]), Fp(f$M1, f$M1s, 2, P[["M1"]]), Fp(f$M2, f$M1c, 3 * q, P[["M2"]]), Fp(f$M2, f$M2s, 2 * q, P[["M2"]]))
    cur = unlist(lapply(1:3, function(a) { i = c(2 + a, 5 + 2 * q + (0:(q - 1)) * 3 + a)
      c(H %*% f$M2$b[i], sqrt(rowSums((H %*% f$M2$V[i, i]) * H) * n / (n - P[["M2"]]))) }))
    got = unlist(lapply(c("A", "B", "C"), function(a) unlist(r[s, c(paste0("beta_curve_", a, "_", at), paste0("se_beta_curve_", a, "_", at))])))
    d = rbind(d, c(LR = max(abs(c(r$l_geno - r$l0, r$l_geno - r$l_geno_shared, r$l_interact - r$l_interact_null, r$l_interact - r$l_interact_shared)[s + ns * 0:3] - lr)),
      p = max(abs(log(unlist(r[s, c("p_geno", "p_het", "p_interact", "p_interact_het")]) / pf0))),
      b = rel(unlist(r[s, c(paste0("beta_", c("A", "B", "C")), paste0("se_", c("A", "B", "C")))]), c(f$M1$b[3:5], sqrt(diag(f$M1$V)[3:5] * n / (n - P[["M1"]])))),
      curve = rel(got, cur), mu = rel(unlist(r[s, mc]), mu)))
  }
  check(sprintf("local ancestry, %s kernel, %s: = REML reference", kn, if (sp) "ns(3)" else "numeric"),
        max(d) < 1e-4 && all(r$df_interact == 3 * q), paste(colnames(d), signif(apply(d, 2, max), 2), collapse = ", "))
}

# ---- 2
i1 = match(inds, ind); a1 = data.frame(individual = inds, condition = cond[i1]); y1 = y[i1]; cv1 = cv[i1, ]; c1 = cond[i1]
o = lapply(c(TRUE, FALSE), function(pc) map_interaction_qtl(Y[, i1, drop = FALSE], G, gl, sl, a1, normalization_approach = "none",
  permutation_approach = "none", cisdist = 100, covariates = cv1, project_covariates = pc))
pl = t(sapply(1:ns, function(s) { g = G[s, ]; m0 = lm(y1 ~ c1 + cv1); m1 = lm(y1 ~ c1 + cv1 + g); m2 = lm(y1 ~ c1 + cv1 + g + g:c1)
  c(anova(m0, m1)[2, 6], anova(m1, m2)[2, 6]) }))
rk = function(r) as.matrix(r[c("p_geno", "p_interact")])
check("OLS case: p-values = lm F tests", max(abs(log(rk(o[[1]]) / pl))) < 1e-6)
o2 = lapply(c(TRUE, FALSE), function(pc) map_interaction_qtl(Y[, i1, drop = FALSE], G, gl, sl, a1, normalization_approach = "none",
  permutation_approach = "none", cisdist = 100, covariates = cv1[, -13], project_covariates = pc))
check("OLS case: = project_covariates = FALSE (full-rank covariates)", max(abs(log(rk(o2[[1]]) / rk(o2[[2]])))) < 1e-6)

K0 = K1[i1, i1]; e0 = eig0(K0, cbind(c1, cv1)); f0 = fit0(matrix(0, nd, 0), y1, e0)   # full-rank GRM, one sample each
rg = map_interaction_qtl(Y[, i1, drop = FALSE], G, gl, sl, a1, sample_kernel = K0, normalization_approach = "none",
                         permutation_approach = "none", cisdist = 100, covariates = cv1)
dg = max(sapply(1:ns, function(s) { g = G[s, ]; f1 = fit0(cbind(g), y1, e0); f2 = fit0(cbind(g, g * c1), y1, e0)
  abs(log(c(rg$p_geno[s], rg$p_interact[s]) / c(Fp(f1, f0, 1, 1), Fp(f2, f1, 1, 2)))) }))
check("GRM, one sample per individual: = REML reference", dg < 1e-6 && !kernel_eigen(K0, cv1)$singular, sprintf("(max |log p ratio| %.2g)", dg))

# ---- 3
X0 = cbind(1, cond, cv); e = kernel_eigen(K1, X0, curve_cols = 1); n = length(e$values); Uy = drop(crossprod(e$vectors, y))
none = matrix(0, n, 0); C = cbind(cond); At = cbind(at); rownames(At) = at
check("kernel_eigen: orthonormal, orthogonal to [1, X0], rank", e$rank == 13 && n == N - 14 && e$singular &&
        max(abs(crossprod(e$vectors) - diag(n))) < 1e-10 && max(abs(crossprod(e$vectors, scale(X0[, -1])))) < 1e-9)
lg = suez:::la_gene("g", la$dosage, la$hapcount, data.frame(individual = ind), C, e$vectors, e$values, Uy, none, FALSE, 0, At, sd(cond), e, y)
rl = run(cond, K1, TRUE, curve_at = At)
check("kernel_eigen + la_gene = map_interaction_qtl", isTRUE(all.equal(lg[names(rl)], rl, tolerance = 1e-8, check.attributes = FALSE)))
fg = .Call(suez:::suez_fit_gene, e$vectors, e$values, Uy, none, t(G[, ind]) * 1.0, C, FALSE, TRUE); r = run(cond, K1, FALSE)
f2 = lapply(1:ns, function(s) fit0(cbind(G[s, ind], G[s, ind] * cond), y, eig0(K1, X0[, -1])))
check("kernel_eigen + suez_fit_gene = map_interaction_qtl; gx = reference b_gi and SE",
      max(abs(fg$res[, 1:5] - as.matrix(r[c("l_geno", "l_interact", "df_interact", "beta_geno", "se_geno")]))) < 1e-7 &&
        max(abs(fg$gx[, 2] / sapply(f2, function(f) f$b[2]) - 1), abs(sqrt(fg$gx[, 6]) / sapply(f2, function(f) sqrt(f$V[2, 2])) - 1)) < 1e-4)
check("la_gene: curve_at without the projected basis is refused", grepl("curve_cols", errmsg(
  suez:::la_gene("g", la$dosage, la$hapcount, data.frame(individual = ind), C, e$vectors, e$values, Uy, none, FALSE, 0, At, sd(cond)))))

# ---- 4
for (kn in c("GRM", "default")) {
  z = lapply(c(TRUE, FALSE), function(pc) run(cond, if (kn == "GRM") K1, FALSE, cv. = cbind(if (pc) cv else cv[, -13], G[2, ind]),   # FALSE: no collinear covariates
    project_covariates = pc))
  check(sprintf("SNP in the covariates (%s kernel): absent term, the others tested", kn), all(sapply(z, function(r)
    abs(r$p_geno[2] - 1) < 1e-6 && is.na(r$beta_geno[2]) && !anyNA(r[-2, c("p_geno", "p_interact", "beta_geno")]))) && is.finite(z[[1]]$p_interact[2]))
  zl = run(cond, if (kn == "GRM") K1, TRUE, cv. = cbind(cv, la$dosage$A[2, ind]))
  check(sprintf("local ancestry: G_A in the covariates (%s kernel)", kn), zl$df_geno[2] == 2 && all(zl$df_geno[-2] == 3) && is.na(zl$beta_A[2]) && is.finite(zl$p_geno[2]))
}

# ---- 5
check("non-PSD kernel refused", grepl("not positive semi-definite", errmsg(run(cond, K1 - 3 * diag(N), FALSE))))
v = std(cv[, 1])
check("non-PSD kernel refused when the bad direction is a covariate",
      grepl("not positive semi-definite", errmsg(run(cond, diag(N) - 3 * tcrossprod(v) / sum(v^2), FALSE))))
one = c(inds, inds[1]); a5 = data.frame(individual = one, condition = rnorm(nd + 1)); Y5 = matrix(rnorm(nd + 1), 1, dimnames = list("g", NULL))
colnames(Y5) = paste0("t", 1:(nd + 1)); K5 = outer(one, one, "==") * 1
for (K in list(NULL, K5)) check("sigma2 not identifiable refused", grepl("not identifiable", errmsg(map_interaction_qtl(Y5, G, gl, sl, a5,
  sample_kernel = K, normalization_approach = "none", permutation_approach = "none", cisdist = 100))))
check("no residual degrees of freedom refused", grepl("residual degree", errmsg(run(cond, K1, FALSE, cv. = matrix(rnorm(N * (N - 3)), N)))))

# ---- 6
nb = 300; Gb = matrix(rbinom(nb * nd, 2, .3), nb, dimnames = list(paste0("b", 1:nb), inds)); Yb = rbind(g = y, g2 = rev(y)); colnames(Yb) = colnames(Y)
gl2 = data.frame(geneid = c("g", "g2"), chr = "1", left = c(100, 120), right = c(101, 121)); slb = data.frame(snpid = rownames(Gb), chr = "1", pos = 1:nb)
rb = function(K, nt = 1, ro = FALSE) { op = options(suez.threads = nt, suez.rotate_once = ro); on.exit(options(op)); set.seed(5)
  map_interaction_qtl(Yb, Gb, gl2, slb, data.frame(individual = ind, condition = cond), sample_kernel = K, normalization_approach = "none",
                      permutation_approach = "boot", cisdist = 1000, covariates = cv) }
for (kn in c("GRM", "default")) { K = if (kn == "GRM") K1; r1 = rb(K)
  check(sprintf("%s kernel: 1 = 4 threads, bootstrap columns", kn), identical(r1, rb(K, 4)) && nrow(r1) == 2 * nb && mean(!is.na(r1$l_boot_interact)) > 0.95) }
r1 = rb(K1); r2 = rb(K1, ro = TRUE)
check("rotate-once = per-gene rotation", max(abs(r1$l_interact - r2$l_interact)) < 1e-8 && max(abs(r1$beta_geno - r2$beta_geno)) < 1e-8)

cat(fails, "failure(s)\n")
if (fails > 0) stop(fails, " check(s) failed")
