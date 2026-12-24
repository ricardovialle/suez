## Fitting helpers for map_interaction_qtl: the model y = X b + e,
## e ~ N(0, sigma2_k * K + sigma2 * I), fitted by maximum likelihood
## (src/lmm.cpp, all SNPs of a gene per call) on data rotated by K's eigenvectors.
##
## The likelihood is that of the N-1 contrasts orthogonal to the intercept
## (REML for the intercept only). Every model has an intercept, so likelihood-
## ratio tests of the other effects are unchanged. This matters for a kernel
## with K 1 = 0, e.g. a GRM built from centred genotypes (plink, GCTA): on the
## full data the intercept fits that direction exactly and the likelihood grows
## without bound as sigma2 -> 0, so the reported log-likelihoods are arbitrary.
##
## By default the null design (condition and covariates) is removed the same way: kernel_eigen(K, X0) returns a basis
## of the contrasts orthogonal to 1 and X0, so the per-SNP fits have no covariate columns and the variances are REML
## with respect to X0.

# p-value of the likelihood ratio of two nested ML fits: l1 (p1 fixed effects in all, X0 included) vs l0, df the
# number of tested columns, n the number of contrasts. 2 (l1 - l0) referred to chi-square(df) is anti-conservative
# at small n (the ML statistic is about n / (n - p1) times too large: lambda ~1.08 per df at n = 574, p1 = 40), so
# it is converted to F = (exp(2 (l1 - l0) / n) - 1) (n - p1) / df on (df, n - p1) df, which is exact for one variance
# component (OLS: exp(LR / n) = RSS0 / RSS1) and close with a kernel, h being fitted in each model.
lrt_p = function(l1, l0, df, n, p1) {
  df2 = pmax(n - p1, 1)
  stats::pf(expm1(pmax(0, l1 - l0) * 2 / n) * df2 / pmax(df, 1), pmax(df, 1), df2, lower.tail = FALSE)
}

# Eigen-decomposition of K restricted to the contrasts: vectors = Q V
# (N x N-1, Q an orthonormal basis of the complement of 1). Refuses a kernel
# that is not positive semi-definite. Q is the Householder reflection
# H = I - 2 u u' of qr(1) without its first column, so Q'KQ = (HKH)[-1, -1] and
# QV = H [0; V] cost O(N^2) instead of dense products. The symmetric eigen-
# decomposition (eigen_solver()) is Eigen's (src/lmm.cpp), 2x faster than R's
# reference LAPACK at N = 1000-2000, or LAPACK through eigen() when R links an
# optimised BLAS/LAPACK: with OpenBLAS (1 thread) 4x faster than Eigen's at
# N = 2000 and 6.6x at N = 5000 (bench/proto/round11). Inside tied eigenvalues
# the two give different bases: data fits are identical, bootstrap draws for a
# given seed differ (same distribution).
kernel_contrast_eigen = function(K) {
  K = as.matrix(K)
  stopifnot(nrow(K) == ncol(K), is_symmetric(K, tol = 1e-8))
  n = nrow(K)
  u = -qr.Q(qr(matrix(1, n, 1)))[, 1]; u[1] = u[1] + 1; u = u / sqrt(sum(u^2))
  K = K - 2 * outer(drop(K %*% u), u)          # K H (R reuses outer()'s storage: one new N x N)
  # H K H, the eigen-decomposition of its contrast block and H [0; V] in one call, with R's arithmetic (u'(K H)
  # here, crossprod(u, V) by the same BLAS call inside): holds K + K H + U instead of ~7 N x N copies
  e = .Call(suez_contrast_eigen, K, u, drop(crossprod(u, K)), eigen_solver() == "lapack")
  rm(K)
  if (min(e$values) < -1e-6 * max(abs(e$values)))
    stop("sample_kernel is not positive semi-definite (min eigenvalue ",
         signif(min(e$values), 3), ").", call. = FALSE)
  e$values = pmax(e$values, 0)
  e
}

# options(suez.eigen_solver = "auto" | "eigen" | "lapack"). auto: LAPACK when R's BLAS or LAPACK (symlinks
# resolved, e.g. Debian alternatives) is an optimised library, else Eigen's solver (R's reference LAPACK).
eigen_solver = function() {
  s = match.arg(getOption("suez.eigen_solver", "auto"), c("auto", "eigen", "lapack"))
  if (s != "auto") return(s)
  libs = c(La_library(), tryCatch(extSoftVersion()[["BLAS"]], error = function(e) ""))
  libs = suppressWarnings(normalizePath(libs[nzchar(libs)], mustWork = FALSE))
  if (any(grepl("openblas|mkl|accelerate|veclib|blis|flexiblas|atlas", libs, ignore.case = TRUE))) "lapack" else "eigen"
}

# isSymmetric(unname(K), tol) (all.equal: mean relative difference over the unequal entries), one column
# at a time: isSymmetric holds ~4 N x N temporaries.
is_symmetric = function(K, tol) {
  d = a = m = 0
  for (j in seq_len(ncol(K))) {
    x = K[, j]; y = K[j, ]; u = x != y
    if (anyNA(u)) return(FALSE)
    d = d + sum(abs(x[u] - y[u])); a = a + sum(abs(x[u])); m = m + sum(u)
  }
  m == 0 || (if (a / m > tol) d / a else d / m) <= tol
}

# Null directions of the kernel (eigenvalue ~ 0, e.g. contrasts between samples
# of the same individual with the default kernel) only have variance sigma2. If
# the fixed effects fit all of them exactly the likelihood is unbounded as
# sigma2 -> 0. `need` = columns the alternative models add that can vary within
# those directions.
check_identifiable = function(eig, X0, need = 1) {
  null = eig$values <= 1e-8 * max(eig$values)
  m = sum(null)
  # eig$singular: X0 was projected out, and the kernel has null directions that X0 fits (all of them if m = 0)
  if (m == 0 && !isTRUE(eig$singular)) return(invisible(Inf))
  d = if (ncol(X0)) svd(crossprod_U(eig$vectors, X0)[null, , drop = FALSE], 0, 0)$d else 0
  r = sum(d > 1e-8 * max(d, 1))   # svd rank: qr's rank would count a ~0 column
  if (m - r < need) stop(
    "the sample kernel leaves ", m, " direction(s) with no kernel variance (e.g. contrasts ",
    "between samples of the same individual)", if (!is.null(eig$singular)) " outside the condition design" else
    paste0("; the condition design fits ", r), " and the ",
    "tested effects need ", need, " more, so sigma2 is not identifiable.", call. = FALSE)
  invisible(m - r)
}

# Centre and scale columns (the likelihood is invariant; L-BFGS stops short on
# raw-scale columns such as age).
standardize_cols = function(M) {
  if (ncol(M)) {
    M = scale(M)
    attr(M, "scaled:center") = attr(M, "scaled:scale") = NULL
  }
  M
}

#' Eigenbasis of the sample kernel with the null design projected out
#'
#' Eigen-decomposition of `K` restricted to the contrasts orthogonal to the intercept and to the columns of `X0`. Fits
#' on data rotated by `vectors` need no covariate columns, so their cost does not grow with the number of covariates,
#' and the variance components are REML with respect to `X0`. [map_interaction_qtl] does this by default; the function
#' is exported for pipelines that call the per-gene fits themselves, once per design.
#'
#' @param K [samples x samples] kernel, positive semi-definite.
#' @param X0 Null design: numeric [samples x p] matrix (condition terms and covariates), or NULL. Columns are centred
#'   and scaled, constant ones (an intercept) dropped; collinear columns are allowed.
#' @param curve_cols Number of leading non-constant columns of `X0` (the condition terms) whose effects in the
#'   no-genotype model are wanted (`mu_curve_*`); 0 for none.
#' @return list: `vectors` [samples x (samples - 1 - rank)] and `values` (decreasing); `rank`, the rank of the
#'   centred `X0`; `singular`, whether `K` has null directions among all contrasts; `curve`, used for `mu_curve_*`.
#' @export
kernel_eigen = function(K, X0 = NULL, curve_cols = 0) {
  K = as.matrix(K); n = nrow(K)
  X0 = if (is.null(X0)) matrix(0, n, 0) else as.matrix(X0)
  if (nrow(X0) != n || !is.numeric(X0) || anyNA(X0)) stop("X0 must be numeric, without NA, with one row per row of K.", call. = FALSE)
  X0 = standardize_cols(X0[, apply(X0, 2, sd) > 0, drop = FALSE])
  if (!ncol(X0)) {
    e = kernel_contrast_eigen(K)
    return(c(e, list(rank = 0L, singular = any(e$values <= 1e-8 * max(e$values)))))
  }
  stopifnot(n == ncol(K), is_symmetric(K, tol = 1e-8))
  q = qr(cbind(1, X0)); r = q$rank; m = n - r        # collinear columns are pivoted last (relative norm < 1e-7)
  if (m < 3) stop("the null design leaves ", m, " residual degree(s) of freedom.", call. = FALSE)
  # Q'KQ for the full Householder Q; its last m rows / columns are the complement of [1, X0]. suez_contrast_eigen with
  # u = 0 is the plain eigen-decomposition of its argument without the first row and column.
  A = qr.qty(q, t(qr.qty(q, K)))[r:n, r:n]
  e = .Call(suez_contrast_eigen, A, numeric(m + 1), numeric(m + 1), eigen_solver() == "lapack")
  rm(A)
  # checks on all contrasts, as without X0: K must be PSD, and X0 may have removed all of K's null directions
  Kc = K - rowMeans(K); Kc = t(Kc); Kc = Kc - rowMeans(Kc)
  x = seq_len(n) %% 7 - 3; for (i in 1:50) { x = drop(Kc %*% x); if (!any(x != 0)) break; x = x / sqrt(sum(x^2)) }
  mx = max(abs(e$values), sqrt(sum((Kc %*% x)^2)))       # largest |eigenvalue| (power iteration)
  pd = function(shift) !inherits(try(chol(Kc + mx / n + diag(shift * mx, n)), silent = TRUE), "try-error")
  if (min(e$values) < -1e-6 * mx || !pd(1e-6))
    stop("sample_kernel is not positive semi-definite.", call. = FALSE)
  e$values = pmax(e$values, 0)
  e$singular = any(e$values <= 1e-8 * mx) || !pd(-1e-8)
  e$vectors = qr.qy(q, rbind(matrix(0, r - 1, m), e$vectors)); e$rank = r - 1L
  if (curve_cols) e$curve = null_curve(e, function(M) K %*% M, X0, curve_cols)
  e
}

# The default kernel's basis (zz_contrast_basis) with X0 projected out, still sparse. Eigenvalues are tied within the
# within-individual contrasts (0) and within each size class (s), so inside a tied group any rotation is allowed: the
# Householder reflectors of the group's rotated X0 put X0 in the group's first <= p rows, and the other rows are
# already orthogonal to X0 with their eigenvalue unchanged. Only the <= groups x p rows that hold X0 (`act`) need a
# projection and an eigen-decomposition. Applied to data by SpBasis (src/lmm.cpp).
zz_project = function(eig, X0, individual, curve_cols = 0) {
  U = eig$U; lam = eig$values; singular = any(lam == 0); n = length(lam)
  Z = .Call(suez_sp_crossprod, U, X0); tot = sqrt(colSums(Z^2))
  end = cumsum(rle(lam)$lengths); start = c(1L, end[-length(end)] + 1L)
  groups = list(); act = integer(0)
  for (k in seq_along(end)) {
    i = start[k]:end[k]; A = Z[i, , drop = FALSE]
    A = A[, sqrt(colSums(A^2)) > 1e-12 * tot, drop = FALSE]           # e.g. an individual-level covariate, within: 0
    if (!ncol(A)) next
    if (length(i) <= ncol(A)) { act = c(act, i); next }
    q = qr(A); r = q$rank; V = q$qr[, seq_len(r), drop = FALSE]; V[upper.tri(V)] = 0
    V[cbind(seq_len(r), seq_len(r))] = q$qraux[seq_len(r)]             # LINPACK: H_j = I - v_j v_j' / v_jj
    T = matrix(0, r, r)                                               # H_1 ... H_r = I - V T V'
    for (j in seq_len(r)) {
      p = seq_len(j - 1); T[j, j] = 1 / V[j, j]
      if (j > 1) T[p, j] = -T[j, j] * (T[p, p, drop = FALSE] %*% crossprod(V[, p, drop = FALSE], V[, j]))
    }
    Z[i, ] = Z[i, ] - V %*% crossprod(T, crossprod(V, Z[i, , drop = FALSE]))
    groups[[length(groups) + 1]] = list(t0 = i[1] - 1L, V = V, T = T); act = c(act, i[seq_len(r)])
  }
  free = setdiff(seq_len(n), act); a = length(act)
  q = qr(Z[act, , drop = FALSE]); r = q$rank
  if (n - r < 3) stop("the null design leaves ", n - r, " residual degree(s) of freedom.", call. = FALSE)
  if (a > r) {
    Q = qr.qy(q, diag(a))[, (r + 1):a, drop = FALSE]
    e = eigen(crossprod(Q, lam[act] * Q), symmetric = TRUE); W = Q %*% e$vectors; la = pmax(e$values, 0)
  } else { W = matrix(0, a, 0); la = numeric(0) }
  U = c(U, list(groups = groups, free = free - 1L, act = act - 1L, W = W))
  out = list(vectors = U, values = c(lam[free], la), rank = r, singular = singular)
  if (curve_cols) out$curve = null_curve(out, function(M) { i = match(individual, unique(individual)); rowsum(M, i)[i, , drop = FALSE] }, X0, curve_cols)
  out
}

# GLS effects of the first k columns of X0 in the no-genotype model, from the projected basis (X0 is no longer in the
# fits): b = X^+ (y - s2k K U W U'y), cov(b) = X^+ (V - V U W U'V) X^+', V = s2k K + s2 I, W = 1 / (s2k lam + s2).
# null_curve: the parts that do not depend on the gene; null_coef: b and cov(b) for one gene. NA for a column that is
# collinear with earlier ones.
null_curve = function(eig, Kx, X0, k) {
  q = qr(X0); keep = q$pivot[seq_len(q$rank)]
  P = matrix(NA_real_, nrow(X0), k); j = match(seq_len(k), keep); ok = !is.na(j)
  P[, ok] = (X0[, keep, drop = FALSE] %*% chol2inv(qr.R(q)[seq_len(q$rank), seq_len(q$rank), drop = FALSE]))[, j[ok], drop = FALSE]
  KP = P; KP[, ok] = Kx(P[, ok, drop = FALSE])
  B = matrix(NA_real_, length(eig$values), k); B[, ok] = crossprod_U(eig$vectors, KP[, ok, drop = FALSE])
  list(P = P, B = B, PKP = crossprod(P, KP), PP = crossprod(P))
}
null_coef = function(eig, y, Uy, s2k, s2) {
  v = eig$curve; w = 1 / (s2k * eig$values + s2)
  list(b = drop(crossprod(v$P, y)) - s2k * drop(crossprod(v$B, w * Uy)),
       V = s2k * v$PKP + s2 * v$PP - s2k^2 * crossprod(v$B, w * v$B))
}

haar = function(m) {
  out = list()
  rec = function(lo, hi) {   # items lo..hi
    m = hi - lo + 1; if (m < 2) return()
    a = m %/% 2; L = lo:(lo + a - 1); R = (lo + a):hi; nl = length(L); nr = length(R)
    out[[length(out) + 1]] <<- list(idx = c(L, R), val = c(rep(sqrt(nr / (m * nl)), nl), rep(-sqrt(nl / (m * nr)), nr)))
    rec(lo, lo + a - 1); rec(lo + a, hi)
  }
  rec(1, m); out
}

zz_contrast_basis = function(individual) {
  ind = match(individual, unique(individual)); N = length(ind); J = max(ind)
  nj = tabulate(ind, J); samples = split(seq_len(N), ind)          # samples of each individual, increasing
  ti = list(); tx = list(); lam = numeric(0); col = 0
  add = function(i, x, l) { col <<- col + 1; ti[[col]] <<- i; tx[[col]] <<- x; lam[col] <<- l }
  hcache = list()
  H = function(m) { key = as.character(m); if (is.null(hcache[[key]])) hcache[[key]] <<- haar(m); hcache[[key]] }
  # 1. within-individual (eigenvalue 0)
  for (j in which(nj >= 2)) { sj = samples[[j]]; for (v in H(nj[j])) add(sj[v$idx], v$val, 0) }
  # 2. between individuals of one size class (eigenvalue s): x = Z a / sqrt(s)
  sizes = sort(unique(nj))
  for (s in sizes) {
    js = which(nj == s); if (length(js) < 2) next
    for (v in H(length(js))) {
      ii = unlist(samples[js[v$idx]], use.names = FALSE)
      add(ii, rep(v$val / sqrt(s), each = s), s)
    }
  }
  # 3. between size classes: e_s = class indicator / sqrt(N_s); P diag(s) P on q^perp, q = sqrt(N_s)
  k = length(sizes)
  if (k >= 2) {
    Ns = sapply(sizes, function(s) s * sum(nj == s)); q = sqrt(Ns)
    Qk = qr.Q(qr(cbind(q / sqrt(sum(Ns)), diag(k))))[, -1, drop = FALSE]   # orthonormal basis of q^perp
    e = eigen(crossprod(Qk, sizes * Qk), symmetric = TRUE)
    W = Qk %*% e$vectors
    cls = match(nj[ind], sizes)
    for (r in seq_len(k - 1)) add(seq_len(N), W[cls, r] / sqrt(Ns[cls]), e$values[r])
  }
  stopifnot(col == N - 1)
  o = order(lam)                                  # ascending, as the base solver; ties in construction order
  ti = ti[o]; tx = tx[o]; lam = lam[o]
  len = lengths(ti); p = c(0L, cumsum(len))
  # within a column the rows must be increasing for CSC
  i = integer(sum(len)); x = numeric(sum(len))
  for (c in seq_along(ti)) { r = order(ti[[c]]); sl = (p[c] + 1):p[c + 1]; i[sl] = ti[[c]][r] - 1L; x[sl] = tx[[c]][r] }
  list(U = list(i = as.integer(i), p = as.integer(p), x = x, dim = c(N, N - 1L)), values = lam)
}

# U'M for a dense U or the sparse structured basis
crossprod_U = function(U, M) if (is.list(U)) .Call(suez_sp_crossprod, U, as.matrix(M)) else crossprod(U, M)

# C++ threads per gene fit (per doMC worker): options(suez.threads = n), or the environment variable SUEZ_THREADS;
# default 1. Results are identical() at any thread count (SNP blocks are the parallel tasks; bootstrap normals are
# drawn on the R thread in the same order). Useful for few genes at large N, or to use cores with less RAM than
# forked workers (e.g. registerDoMC(2) with options(suez.threads = 4)).
suez_threads = function() {
  t = suppressWarnings(as.integer(getOption("suez.threads", Sys.getenv("SUEZ_THREADS", "1"))))
  if (length(t) != 1 || is.na(t) || t < 1) stop("options(suez.threads) must be a positive integer.", call. = FALSE)
  t
}
