# Checks of learn_covariance (suez step 1): variance components are recovered from data
# simulated with known noise, same-individual and latent-factor variance, for a factor and a
# continuous condition with large condition effects per gene.
suppressPackageStartupMessages({ library(suez); library(doMC) })
fails = 0
check = function(name, ok, detail = "") {
  cat(if (isTRUE(ok)) "PASS" else "FAIL", name, detail, "\n")
  if (!isTRUE(ok)) fails <<- fails + 1
}
simulate = function(condition, ind, G = 400, s_noise = 0.5, s_ind = 0.3, s_f = 2) {
  N = length(ind)
  f = rnorm(N); f = f / sqrt(sum(f^2))
  Sigma = s_noise * diag(N) + s_ind * outer(ind, ind, "==") + s_f * tcrossprod(f)
  X = model.matrix(~condition)
  E = matrix(rnorm(G * N), G) %*% chol(Sigma)
  B = matrix(rnorm(G * ncol(X), sd = 2), G)
  list(y = B %*% t(X) + E, f = f)
}
set.seed(3)
ind = rep(sprintf("I%02d", 1:40), each = 2)
for (case in c("factor", "continuous")) {
  cond = if (case == "factor") factor(rep(c("ctl", "stim"), 40)) else rnorm(80)
  d = simulate(cond, ind)
  fit = learn_covariance(d$y, data.frame(individual = ind, condition = cond), P = 2)
  s = fit$optimized_fit$par$s
  sf = max(fit$optimized_fit$par$s_adjustable)
  check(paste(case, "condition: converged"), fit$optimized_fit$return_code == 0)
  check(paste(case, "condition: noise and same-individual variances"),
        abs(s["isotropic_noise"] / 0.5 - 1) < 0.1 && abs(s["same_ind"] / 0.3 - 1) < 0.25,
        sprintf("(noise %.3f vs 0.5, same_ind %.3f vs 0.3, factor %.2f vs 2)", s["isotropic_noise"], s["same_ind"], sf))
  check(paste(case, "condition: cov_suez is a PSD samples x samples matrix"),
        all(dim(fit$cov_suez) == 80) && min(eigen(fit$cov_suez, TRUE, TRUE)$values) > -1e-8)
}
# one factor; factor or integer ids index the kinship matrix by name; clear errors
d = simulate(factor(rep(c("ctl", "stim"), 40)), ind); an = data.frame(individual = ind, condition = rep(c("ctl", "stim"), 40))
lc = function(...) learn_covariance(d$y, ...)$cov_suez
check("P = 1 works", identical(dim(lc(an, P = 1)), c(80L, 80L)))
ids = unique(ind); kin = diag(40); kin[1, 2] = kin[2, 1] = 0.5; dimnames(kin) = list(ids, ids); o = 40:1
an2 = an; an2$individual = factor(ind, levels = rev(ids))
check("kinship matched by name for a factor individual", identical(lc(an, kin, P = 1), lc(an2, kin, P = 1)))
an1 = an; an1$condition = "a"
check("a single character condition is accepted", all(is.finite(lc(an1, P = 1))))
err = function(expr) tryCatch({ expr; "" }, error = conditionMessage)
check("clear errors: P too large, NA in the condition", grepl("P must be", err(lc(an, P = 500))) &&
      grepl("NA", err(lc(transform(an, condition = replace(condition, 1, NA))))))
r1 = { set.seed(1); u = .Random.seed; lc(an, P = 3) }
check("same result whatever the seed, R's random numbers untouched", identical(u, .Random.seed) && { set.seed(2); identical(r1, lc(an, P = 3)) })
# weak factors, flat likelihood: a different rounding (genes reordered, as with another number of BLAS threads) moves the
# fit little (rstan's default tolerances: 0.003)
set.seed(7); L = matrix(rnorm(400), 80) %*% diag(c(.6, .4, .3, .15, .1))
yf = matrix(rnorm(5000), 1000) %*% t(L) + matrix(rnorm(40000, 0, .7), 1000)[, rep(1:40, each = 2)] + matrix(rnorm(80000, 0, .7), 1000)
df = max(abs(learn_covariance(yf, an, P = 10)$cov_suez - learn_covariance(yf[sample(1000), ], an, P = 10)$cov_suez))
check("flat likelihood: the fit does not depend on rounding", df < 6e-4, sprintf("(max |dcov| %.2g)", df))
cat(fails, "failure(s)\n")
if (fails > 0) stop(fails, " check(s) failed")
