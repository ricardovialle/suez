#' Function to learn covariance structure across samples using latent factors
#'
#' @param input Normalized (e.g. quantile normalized) matrix (genes x samples) of log2 gene expression, without NA
#' @param anno data.frame, one row per sample, without NA, with `individual` and `condition` columns. `condition` may be a factor/character (one effect per level) or numeric (one slope), or a numeric basis matrix such as `splines::ns(age, df = 3)` (one effect per column). If a kinship matrix is provided the row and column names must correspond to the values used in the `individual` column.
#' @param P Number of latent factors to model. suez can prune out unnecessary factors (in principle).
#' @param kinship_matrix Representing relatedness between individuals. Optional.
#' @param same_ind_initial_weight Initialization.
#' @param kinship_matrix_initial_weight Initialization.
#' @param ... passed to rstan::optimizing (e.g. `iter`, `tol_rel_obj`)
#'
#' @details Model, per gene: y = X b + e, e ~ N(0, s_noise I + s_ind SameInd + s_kin Kinship +
#' sum_p s_p x_p x_p'), X = model.matrix(~condition). The variances and latent factors (unit vectors
#' x_p) are fitted by maximum likelihood of the N - rank(X) contrasts orthogonal to X (REML): the
#' condition effects are removed exactly, without treating the regression residuals (which have no
#' variance along X) as N-dimensional data. A same-condition kernel lies in the span of X, so it has no
#' variance left to model and is not a component.
#'
#' The optimizer starts from the principal components of the contrasts, so no `set.seed()` is needed. The same input gives
#' the same fit on the same machine. Another platform or number of BLAS threads changes the rounding, and with it the
#' covariance slightly. The stopping rule (`tol_rel_obj = 100`, `tol_rel_grad = 1e5`, `iter = 10000`) is stricter than
#' rstan's to keep that small; all three can be changed through `...`. rstan's
#' return code is 0 also when `iter` runs out, so a small `iter` stops early without a warning.
#'
#' @return list: `cov_suez` (samples x samples), the latent-factor, same-individual and kinship parts
#' of the covariance (no isotropic noise: pass it as `sample_kernel` to [map_interaction_qtl]), and
#' `optimized_fit`, the rstan::optimizing result (factors `x_adjustable` are in the contrast basis).
#' @importFrom stats model.matrix
#' @import doMC
#' @export
learn_covariance = function(input, anno, kinship_matrix=NULL, P=20, same_ind_initial_weight=0.01, kinship_matrix_initial_weight=0.01, ... )
{

  self_outer=function(g) outer(g,g)

  if (ncol(input) != nrow(anno)) stop("input has ", ncol(input), " samples (columns) but anno has ", nrow(anno), " rows.", call. = FALSE)
  if (anyNA(input) || anyNA(anno$condition) || anyNA(anno$individual)) stop("input and anno must not contain NA.", call. = FALSE)
  ind = id_chr(anno$individual)
  condition = if (is.matrix(anno$condition) && is.numeric(anno$condition)) well_scaled(unclass(anno$condition))$C else if (is.numeric(anno$condition)) anno$condition else droplevels(as.factor(anno$condition))
  X = if (is.factor(condition) && nlevels(condition) == 1) matrix(1, nrow(anno), 1) else model.matrix( ~ condition)
  q = qr(X)
  # orthonormal basis of the contrasts orthogonal to the condition design
  Q = qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
  resi = input %*% Q   # [genes x (N - rank X)]
  rotate = function(K) crossprod(Q, K %*% Q)

  svd_ge=svd(resi)
  if (P < 1 || P > ncol(svd_ge$v))
    stop("P must be between 1 and ", ncol(svd_ge$v), " (the genes, or the samples less the condition effects).", call. = FALSE)

  x_adjustable=t(svd_ge$v[,1:P,drop=FALSE])   # factors x contrasts, as Stan reads them (a list is ignored: random start)
  sinit=svd_ge$d^2 / nrow(input)

  same_ind=outer(ind, ind, "==") * 1

  variance_components=list( isotropic_noise=diag(ncol(resi)),
                           same_ind=rotate(same_ind))
  # residual after removing first P PCs (used to estimate noise variance)
  rr = resi - svd_ge$u[,1:P] %*% diag(svd_ge$d[1:P], P) %*% t(svd_ge$v[,1:P])
  variance_component_weights=c( mean(rr^2), same_ind_initial_weight )

  if (!is.null(kinship_matrix)) {
    kin = kinship_matrix[ ind, ind ]
    variance_components$kinship_matrix=rotate(kin)
    variance_component_weights=c(variance_component_weights, kinship_matrix_initial_weight)
  }

  dat=list(YtY=crossprod(resi),
           N=ncol(resi),
           G=nrow(resi),
           P=length(variance_components),
           x=variance_components,
           P_adjustable=P)

  init=list( s_adjustable=array(sinit[1:P], P), s=variance_component_weights, x_adjustable=x_adjustable )

  # Every start value is given: the seed changes nothing. rstan's default tolerances (1e4, 1e7) stop early on a flat
  # likelihood, at a point that depends on rounding, so on the number of BLAS threads.
  args = utils::modifyList(list(seed = 1, tol_rel_obj = 100, tol_rel_grad = 1e5, iter = 10000), list(...))
  optimized_fit=do.call(rstan::optimizing, c(list(stanmodels$suez_step_1, data=dat, init=init, as_vector=F), args))
  if (optimized_fit$return_code != 0)
    warning("rstan::optimizing did not report convergence (return code ", optimized_fit$return_code,
            "); check the input, or change the tolerances (tol_rel_obj = ...).", call. = FALSE)

  names(optimized_fit$par$s) = names(variance_components)

  # factors back to sample space (Q x is still a unit vector)
  cov_suez = Reduce("+", foreach(p=1:dat$P_adjustable) %do% {
    optimized_fit$par$s_adjustable[p] * self_outer(drop(Q %*% optimized_fit$par$x_adjustable[p,]))
    } )

  cov_suez = cov_suez + optimized_fit$par$s["same_ind"] * same_ind
  if (!is.null(kinship_matrix)) {
    cov_suez = cov_suez + optimized_fit$par$s["kinship_matrix"] * kin
  }

  list( cov_suez = cov_suez, optimized_fit = optimized_fit )
}
