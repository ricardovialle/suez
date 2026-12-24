ROT_MIN_FLOPS = 2e9   # rotate-once threshold (options(suez.rotate_once) = "auto"), per doMC worker

# Genotype calls (SNPs x individuals) rounded to allele counts; a missing call gets its SNP's mean count over the
# calls (mean dosage, as tensorQTL, FastQTL / QTLtools and GEMMA), the same in every gene's window. A SNP with no
# calls is set constant (0), so the variance filter drops it.
impute_mean = function(geno) {
  g = round(geno)
  if (anyNA(g)) {
    ij = which(is.na(g), arr.ind = TRUE); mu = rowMeans(g, na.rm = TRUE); mu[is.nan(mu)] = 0
    g[ij] = mu[ij[, 1]]
  }
  g
}

#' qqnorm without plotting
#'
#' @param x Numeric vector input
#' @return Quantile normalized version
qqnorm_no_plot=function(x) {
  n=length(x)
  a=if (n<=10) (3.0/8.0) else 0.5
  qnorm( (rank(x)-a)/(n+1.0-2.0*a) )
}

#' Quantile normalize rows (to normal)
#' @param input Numeric matrix
#' @importFrom magrittr %>%
quantile_normalize=function(input) {
  # row by row into one result matrix: apply() + t() hold ~6 copies of the input at once
  out = matrix(0, nrow(input), ncol(input), dimnames = dimnames(input))
  for (i in seq_len(nrow(input))) out[i, ] = qqnorm_no_plot(input[i, ])
  out
}

get_cis_geno <- function(genotype, chrom, left, right, snploc, genome_build, ...){ UseMethod('get_cis_geno') }

#' @export
get_cis_geno.TabixFile = function(genotype, chrom, left, right, snploc, genome_build, ...) {
  for (p in c("VariantAnnotation", "GenomicRanges", "IRanges"))
    if (!requireNamespace(p, quietly = TRUE)) stop("Bioconductor package '", p, "' is needed for a TabixFile genotype.")
  gr = GenomicRanges::GRanges(chrom, IRanges::IRanges(left, right))
  sp = VariantAnnotation::ScanVcfParam(which = gr)
  vcf = VariantAnnotation::readVcf(genotype, genome_build, param = sp)
  gt = VariantAnnotation::geno(vcf)$GT
  if (nrow(gt) == 0) return(NULL)
  allele1 = substr(gt, 1, 1)
  class(allele1) = "numeric"
  allele2 = substr(gt, 3, 3)
  class(allele2) = "numeric"
  allele1 + allele2
}

#' Response (e)QTL mapping
#'
#' @param input Matrix (genes x samples) of log_2 expression values, e.g. cpm or fpkm, without NA. Columns are in the order of the rows of `anno`.
#' @param genotype Matrix (SNPs x individuals) of ALT allele counts, with SNP ids and individual ids as row and column names, OR a Bioconductor `TabixFile` object. Values are rounded to 0/1/2, so imputed dosages are tested as hard calls; NA becomes the SNP's mean count. Ignored (can be NULL) when `local_ancestry` is given.
#' @param geneloc data.frame, one row per gene, with columns (geneid, chr, left, right). The intersect of geneloc$geneid and rownames(input) will be tested.
#' @param snploc data.frame, one row per SNP, with columns (snpid, chr, pos) where snpid's map to rows of `genotype`
#' @param anno data.frame, one row per sample, without NA, with columns (individual, condition) where individual must correspond to column names of `genotype`. A `condition` with a single value (e.g. all 1) maps eQTLs without interaction tests.
#'   `condition` may also be a numeric matrix column, e.g. `anno$condition = splines::ns(age, df = 3)`: both the
#'   condition trajectory and the genotype effect are then smooth functions of age (varying-coefficient model),
#'   and `p_interact` tests all genotype x basis terms jointly (`df_interact` = number of columns).
#' @param sample_kernel Covariance matrix (samples x samples) learned in suez step 1. If you don't want to control for latent confounders leave this as NULL to use the matrix representing which samples are from the same individual.
#' @param normalization_approach How to normalize each gene: "qq" (default, normal scores), "log" (`input` centred and scaled), "linear" (2^input, centred and scaled) or "none" (`input` as is). We recommend qq to ensure the assumptions of the test hold.
#' @param permutation_approach One of ("none","permute","boot"). We recommend boot (parametric bootstrap) since the permutation test is not really valid for interaction effect testing.
#' @param cisdist How far from the gene boundaries to look for SNPs to test
#' @param checkpoint_dir An optional directory to store per gene results. A later run with the same directory reuses them. Files are matched by gene name only: use a new (or emptied) directory after changing any input or argument. Gene names must be valid file names (no "/").
#' @param debug Controls whether you see progress messages and whether an error stops the run. With FALSE (default) a gene that fails is left out, with a warning at the end.
#' @param genome_build Only required if `genotype` is `TabixFile`. Default is "GRCh38"
#' @param maf_threshold Variants with minor allele frequency at or below this value are not tested. SNPs with fewer than 5 ALT alleles or no variation are never tested. Outside local-ancestry mode, counts and frequencies are over all columns of `genotype`: subset it to the individuals in `anno`.
#' @param local_ancestry Optional, for admixed samples: list with `dosage` and `hapcount`, each a list
#'   with one SNPs x individuals matrix per ancestry (ALT dosage on that ancestry's haplotypes, and
#'   number of haplotypes of that ancestry, 0/1/2), as written by Tractor's `extract_tracts.py` and read
#'   by [read_tractor]. SNP ids (row names) map to `snploc`. Switches to the local-ancestry models below.
#' @param covariates Optional numeric matrix (samples x q) or data.frame of fixed covariates added to
#'   every model (e.g. global ancestry proportions or genotype PCs, age, sex).
#' @param curve_at Optional: condition values at which to return the fitted curves, one row per point and one
#'   column per condition term (a vector for a numeric condition; for a basis, the basis at those values, e.g.
#'   `predict(splines::ns(age, df = 3), c(30, 50, 70))`). Row names (or the values of a vector) label the
#'   columns. Adds, per point `x`: `beta_curve_x` and `se_beta_curve_x` (per-allele genotype effect at that
#'   condition, from the interaction model; in local-ancestry mode `beta_curve_<ancestry>_x`, per ancestry, SE on
#'   the residual df as the other ancestry SEs) and `mu_curve_x`, `se_mu_curve_x` (expression trajectory of the
#'   no-genotype model, the same on every row of a gene, relative to the condition whose row of `curve_at` is
#'   0, e.g. the lower boundary knot of `ns()`, since the intercept is not estimated). SEs are GLS SEs at the
#'   fitted variances.
#' @param project_covariates TRUE (default): the condition and `covariates` are projected out of the data and the
#'   kernel once, before the per-SNP fits. The variance components are then REML with respect to them, and the time
#'   per SNP does not grow with the number of covariates. FALSE: they stay in every fit as fixed effects estimated by
#'   maximum likelihood (suez <= 0.5), which underestimates the variances when there are many; they must then not be collinear. For ordinary regression
#'   (no kernel variance) the p-values are the same.
#'
#' @details Model: y = X b + e, e ~ N(0, sigma2_k * K + sigma2 * I), K = `sample_kernel`, fitted by
#' maximum likelihood on the contrasts orthogonal to the intercept, the condition and the covariates (REML for
#' them; genotype terms by ML; for the intercept only with `project_covariates = FALSE`),
#' so a kernel with K 1 = 0 (a GRM from centred genotypes) is handled. Each fit maximises the
#' likelihood exactly: b and the total variance have closed forms given h = sigma2_k / (sigma2_k +
#' sigma2), and h is found by a grid in log10(sigma2_k / sigma2) followed by Newton steps around
#' every local maximum of the grid (the likelihood can have two peaks). Failed fits give NA. Columns are standardized
#' before fitting (the likelihood is invariant). The function stops if the kernel is not positive
#' semi-definite, or if the condition design leaves no kernel null direction for sigma2 (e.g. the
#' default kernel with condition fitting every within-individual contrast).
#'
#' Parallelism: genes run on the registered doMC workers (forked processes). `options(suez.threads = n)`
#' (or the environment variable SUEZ_THREADS) also fits each gene's SNP blocks on n threads (default 1;
#' local-ancestry mode is not threaded). Results are identical at any thread count. Threads help when there are
#' few genes or N is large (e.g. a GRM kernel with N >= 1000), and use much less memory than the same number of
#' forked workers; total CPUs used = workers x threads. Call `set.seed()` before each run for reproducible bootstrap draws; results do
#' not depend on the number of workers.
#'
#' @section Local-ancestry models:
#' With `local_ancestry` (k ancestries), each SNP is fitted with the models of Tractor (Atkinson et al.
#' 2021) inside the suez mixed model: LA = haplotype counts of the first k - 1 ancestries, G_a = ALT
#' dosage on ancestry-a haplotypes, C = condition multipliers.
#' M0: LA; M1: LA + G_1..G_k; M1s: LA + (G_1 + ... + G_k); M1c: M1 + LA x C; M2: M1c + G_1..G_k x C;
#' M2s: M1c + (G_1 + ... + G_k) x C. Tests: `p_geno` (M1 vs M0, any ancestry-specific effect),
#' `p_het` (M1 vs M1s, effects differ between ancestries), `p_interact` (M2 vs M1c, any
#' ancestry-specific response; LA x C is in the null so a local-ancestry effect on the response is not
#' attributed to the SNP), `p_interact_het` (M2 vs M2s). Per ancestry: `af_*`, `laprop_*`, and GLS
#' `beta_*`, `se_*`, `p_*` (Wald, M1, per ALT allele; SE on the residual df and a t reference, as Tractor) and, for one interaction column,
#' `beta_interact_*`, `se_interact_*`, `p_interact_*` (Wald, M2); for several interaction columns (a factor
#' with more than two levels, or a basis) `p_interact_*` is the joint Wald F test of that ancestry's q
#' interaction terms (df q and the residual df). An ancestry's terms are dropped for a
#' SNP with fewer than 5 copies of either allele on that ancestry's haplotypes (its columns are NA,
#' and the df shrink). Terms that the SNP's other terms determine (few carriers of an ancestry) are also NA and not
#' counted in the df.
#' The bootstrap simulates under M1c: `l_boot_interact_null`, `l_boot_interact`.
#' Differences between ancestries at a SNP that only tags the causal variant can reflect LD that
#' differs between ancestries rather than different effects.
#'
#' @return data.frame, one row per gene x SNP: `l0`, `l_geno`, `l_interact` (log-likelihoods of the
#' contrasts under the no-genotype, genotype and genotype x condition models), `p_geno` (LRT, df 1),
#' `df_interact` and `p_interact` (LRT of `l_interact` vs `l_geno`; interaction terms that cannot be estimated at a SNP,
#' e.g. with few carriers, are not counted; every LRT p-value uses an F reference,
#' F = (exp(LR / n) - 1) (n - p) / df on (df, n - p) df, n contrasts and p fixed effects of the larger model,
#' exact for OLS; with repeated samples n counts samples, so p-values are somewhat too small with few individuals, e.g.
#' null lambda about 1.05-1.2 at 20), `beta_geno` and `se_geno` (GLS
#' genotype effect per ALT allele and its SE at the fitted variances), and for
#' `permutation_approach = "boot"` `l_boot_geno` and `l_boot_interact` (one parametric bootstrap draw
#' under the genotype model: 2 * (l_boot_interact - l_boot_geno) is a null draw of the interaction LR).
#' @import doMC
#' @useDynLib suez, .registration = TRUE
#' @export
map_interaction_qtl = function(input, genotype, geneloc, snploc, anno, sample_kernel=NULL, 
                               normalization_approach="qq", permutation_approach="boot", cisdist=1e5, 
                               checkpoint_dir=NULL, debug=F, genome_build= "GRCh38", maf_threshold = 0,
                               local_ancestry=NULL, covariates=NULL, curve_at=NULL, project_covariates=TRUE) {

  bad_input = function(...) stop(..., call. = FALSE)
  if (!permutation_approach %in% c("none", "permute", "boot")) bad_input("Invalid permutation_approach: ", permutation_approach)
  if (ncol(input) != nrow(anno)) bad_input("input has ", ncol(input), " samples (columns) but anno has ", nrow(anno), " rows.")
  if (anyNA(input[rownames(input) %in% geneloc$geneid, , drop = FALSE])) bad_input("input must not contain NA (in the genes of geneloc).")
  if (anyNA(anno$condition) || anyNA(anno$individual)) bad_input("anno$individual and anno$condition must not contain NA.")
  anno$individual = id_chr(anno$individual)   # a factor or integer would index genotype columns by position
  if (is.factor(anno$condition) && !all(levels(anno$condition) %in% anno$condition)) anno$condition = droplevels(anno$condition)   # it also drops contrasts()
  if (is.matrix(anno$condition) && is.numeric(anno$condition)) {
    o = well_scaled(unclass(anno$condition)); anno$condition = o$C
    if (!is.null(o$A) && !is.null(curve_at)) {
      curve_at = as.matrix(curve_at)
      if (!is.numeric(curve_at) || ncol(curve_at) != ncol(o$C)) bad_input("curve_at must be numeric, with one column per condition term (", ncol(o$C), ").")
      lab = rownames(curve_at); curve_at = cbind(1, curve_at) %*% o$A; rownames(curve_at) = lab
      attr(curve_at, "zero") = o$A[1, ]
    }
  }

  if (normalization_approach=="qq") {
    input=quantile_normalize(input)
  } else if (normalization_approach=="log") {
    input=input %>% t %>% scale %>% t
  } else if (normalization_approach=="linear") {
    input=(2^input) %>% t %>% scale %>% t
  } else if (normalization_approach !="none" ) {
    stop(paste0("Invalid normalization_approach:",normalization_approach))
  }
  
  geneloc = as.data.frame(geneloc) # code doesn't work with tibble
  if (anyDuplicated(geneloc$geneid)) bad_input("geneloc$geneid has duplicates, e.g. ", geneloc$geneid[anyDuplicated(geneloc$geneid)])

  cat("Checkpoint dir:", checkpoint_dir, "\n")
  if (!is.null(checkpoint_dir)) dir.create(checkpoint_dir, recursive = T, showWarnings = F)

  genes=intersect(rownames(input),geneloc$geneid)

  la_mode = !is.null(local_ancestry)
  if (la_mode) local_ancestry = check_local_ancestry(local_ancestry, anno$individual)
  ref_geno = if (la_mode) local_ancestry$dosage[[1]] else genotype
  if (!la_mode && !is.matrix(genotype) && !inherits(genotype, "TabixFile")) bad_input("genotype must be a matrix or a TabixFile.")
  if (is.matrix(ref_geno)) {
    miss = setdiff(anno$individual, colnames(ref_geno))
    if (length(miss)) bad_input(length(miss), " individual(s) of anno are not column names of genotype, e.g. ", miss[1])
    # cis lookup: snploc rows per chromosome sorted by position, and snploc -> genotype rows, built once
    # (scanning all of snploc for every gene costs ~20 ms per gene per million SNPs)
    geno_row = match(id_chr(snploc$snpid), rownames(ref_geno))
    mapped = which(!is.na(snploc$pos))   # a SNP without a position is in no cis window
    by_chr = lapply(split(mapped, as.character(snploc$chr[mapped])), function(i) i[order(snploc$pos[i])])
    cis_rows = function(chrom, left, right) {   # genotype rows of SNPs with left < pos < right, in snploc order
      i = by_chr[[as.character(chrom)]]
      if (is.null(i)) return(integer(0))
      p = snploc$pos[i]; from = findInterval(left, p)
      r = sort(i[seq.int(from + 1L, length.out = max(0L, findInterval(right, p, left.open = TRUE) - from))])
      geno_row[r[!is.na(geno_row[r])]]
    }
  } else if (la_mode) stop("local_ancestry matrices must be matrices (see read_tractor()).", call. = FALSE)
  rownames(geneloc)=geneloc$geneid
  # per-gene inputs by position (geneloc[gene, "chr"] costs ~45 us per lookup, input[gene, ] a name match)
  gi = match(genes, geneloc$geneid)
  g_chr = geneloc$chr[gi]; g_left = geneloc$left[gi] - cisdist; g_right = geneloc$right[gi] + cisdist
  g_row = match(genes, rownames(input))

  # GxE multipliers: the numeric condition (one column per column of a basis matrix, e.g. splines::ns(age)),
  # or indicators of the non-reference levels; genotype x column j is the interaction term j
  # (as in model.matrix(~ geno:condition)). A single condition (e.g. a constant) gives a plain eQTL map.
  cond_key = if (is.matrix(anno$condition)) do.call(paste, as.data.frame(anno$condition)) else as.character(anno$condition)
  one_condition = length(unique(cond_key)) == 1
  C = if (one_condition) matrix(0, nrow(anno), 0) else
    if (is.numeric(anno$condition)) cbind(anno$condition) else model.matrix(~ condition, data=anno)[, -1, drop=F]
  df_interact = ncol(C)
  sdC = apply(C, 2, sd)
  if (!is.null(curve_at)) {
    curve_at = as.matrix(curve_at)
    if (one_condition || any(sdC == 0) || !is.numeric(curve_at) || anyNA(curve_at) || ncol(curve_at) != df_interact)
      stop("curve_at must be a numeric matrix (or vector) without NA, with one column per condition term (",
           df_interact, ") of a condition that varies.", call. = FALSE)
    if (is.null(rownames(curve_at)))
      rownames(curve_at) = if (df_interact == 1) format(curve_at[, 1], trim = TRUE) else seq_len(nrow(curve_at))
  }

  no_geno =if (one_condition) matrix(0, nrow(anno), 0) else model.matrix( ~ condition, data=anno)
  if (!is.null(covariates)) {
    if (is.data.frame(covariates)) covariates = model.matrix(~ ., data = covariates)
    covariates = as.matrix(covariates)
    if (nrow(covariates) != nrow(anno) || !is.numeric(covariates) || anyNA(covariates))
      stop("covariates must be numeric, without NA, with one row per sample (as anno).", call. = FALSE)
    no_geno = cbind(no_geno, covariates)
  }
  no_geno = no_geno[, apply(no_geno, 2, sd) > 0, drop=F] # intercept: removed by the contrasts
  X0 = standardize_cols(no_geno)

  cat("Performing initial eigendecomposition...\n")
  # contrasts orthogonal to the intercept and (project_covariates) to X0, which then leaves the fits; default kernel
  # Z Z' (same individual): analytic sparse basis
  curve_cols = if (is.null(curve_at)) 0 else df_interact
  eig = if (!is.null(sample_kernel)) {
    if (project_covariates) kernel_eigen(sample_kernel, X0, curve_cols) else kernel_contrast_eigen(sample_kernel)
  } else {
    e = zz_contrast_basis(anno$individual); e$vectors = e$U
    if (project_covariates && ncol(X0)) zz_project(e, X0, anno$individual, curve_cols) else e
  }
  if (project_covariates) X0 = X0[, 0, drop = FALSE]
  U=eig$vectors
  lambda=eig$values
  sample_kernel=NULL   # not used below: frees the kernel (N x N) during the gene loop
  UX0 = if (ncol(X0)) crossprod_U(U, X0) else matrix(0, length(lambda), 0)

  # condition varying within individual => GxE columns can fit the kernel's null directions
  within = any(tapply(cond_key, anno$individual, function(x) length(unique(x)) > 1))
  k_anc = if (la_mode) length(local_ancestry$dosage) else 1
  check_identifiable(eig, X0, need = 1 + if (within) (2 * k_anc - 1) * df_interact else 0)

  threads = suez_threads()
  errorhandling=if (debug) 'stop' else 'remove'

  unsink = function() NULL
  if (!debug) {
    zz <- file( "/dev/null", open = "wt")
    old = sink.number(type = "message")   # 2 = stderr, else the caller's own message sink
    sink(zz)
    sink(zz, type = "message")
    unsink = function() {
      if (old == 2) sink(type="message") else sink(getConnection(old), type="message")
      sink()
      close(zz)
      unsink <<- function() NULL
    }
    on.exit(unsink())
  }

  # one seed per gene, drawn from the caller's RNG: results depend on set.seed() only, not on the cores
  seeds = sample.int(.Machine$integer.max, length(genes))

  # Rotate once (dense kernel basis): genes by position in blocks whose cis SNPs' rotated columns fit in
  # options(suez.rotate_mem) bytes (default 2e9: on human-cohort cis windows, +-1 Mb and ~10x overlap, REAL on
  # Linux ran 1.86-1.95x faster than at 5e7, at ~2.1-2.4 GB; a block holds only the SNPs its genes need, so small
  # data use far less); each SNP's genotype and interaction columns are rotated once per
  # block, on all cores, instead of once per gene whose window holds it. Not used for the sparse default basis
  # (already cheap), local ancestry, a Tabix genotype source, or per-gene genotype shuffles (permute).
  # options(suez.rotate_once): TRUE / FALSE force it; "auto" (default) uses it when the repeated rotations it avoids
  # exceed ROT_MIN_FLOPS per doMC worker (counted again over the blocks actually formed): its setup runs on the main process before the gene loop (~0.1 s at
  # N = 200), while per-gene rotations are spread over the workers (8 cores: M_eqtl 2.49 -> 2.62 s, ~1 GFLOP
  # avoided; XL_grm / R_real, 40-64 GFLOP avoided, gain).
  rc = new.env()   # this block's rotated columns, read by fit_one (forked workers share them)
  ro = getOption("suez.rotate_once", "auto")
  rot_on = !identical(ro, FALSE) && !la_mode && is.matrix(genotype) && !is.list(U) && permutation_approach != "permute"
  blocks = list(seq_along(genes))
  if (rot_on) {
    cr = lapply(seq_along(genes), function(j) cis_rows(g_chr[j], g_left[j], g_right[j]))
    if (!isTRUE(ro)) {   # avoided flops: repeated SNP columns x contrasts x individuals (rows after dedup) x terms
      avoided = 2 * (sum(lengths(cr)) - length(unique(unlist(cr)))) * ncol(U) * length(unique(anno$individual)) *
        (1 + ncol(C))
      rot_on = avoided / max(1, foreach::getDoParWorkers()) >= ROT_MIN_FLOPS
    }
  }
  if (rot_on) {
    cap = max(1, floor(getOption("suez.rotate_mem", 2e9) / (8 * ncol(U) * (1 + ncol(C)))))   # SNPs per block
    # with several workers a block also holds >= 16 genes per worker: each block is one foreach round whose tail
    # leaves workers idle, ~1 / (2 k) of the time at k genes per worker (8 cores, 5 interleaved runs: 4 genes per
    # worker gained nothing, one block XL_grm 1.06x and R_real 1.11x). Auto mode keeps the memory cap: if such
    # blocks would exceed it, rotate-once is not used (TRUE uses it anyway, over the cap).
    workers = max(1, foreach::getDoParWorkers())
    min_genes = if (workers > 1) 16 * workers else 1
    blocks = list(); cur = integer(0); seen = logical(nrow(genotype)); n_in = 0
    for (j in order(g_chr, g_left)) {
      new = cr[[j]][!seen[cr[[j]]]]
      if (length(cur) >= min_genes && n_in + length(new) > cap) {
        blocks[[length(blocks) + 1]] = cur; seen[unlist(cr[cur])] = FALSE; cur = integer(0); n_in = 0; new = cr[[j]]
      }
      cur = c(cur, j); seen[new] = TRUE; n_in = n_in + length(new)
    }
    if (length(cur)) blocks[[length(blocks) + 1]] = cur
    if (!isTRUE(ro)) {
      nu = vapply(blocks, function(b) length(unique(unlist(cr[b]))), 0L)
      # the work saved is what the blocks actually share: when the cap is below a gene's window, each block
      # holds one gene and saves nothing (REAL, 1 core, cap 5e7: 76 s vs 70 s off)
      saved = 2 * (sum(lengths(cr)) - sum(nu)) * ncol(U) * length(unique(anno$individual)) * (1 + ncol(C))
      if ((workers > 1 && max(nu) > cap) || saved / workers < ROT_MIN_FLOPS) {
        rot_on = FALSE; blocks = list(seq_along(genes))
      }
    }
  }

  fit_one = function(gene, seed, j) {

    set.seed(seed)
    if (!is.null(checkpoint_dir)){
      check_fn = file.path(checkpoint_dir, paste0(gene, ".txt.gz"))
      if (file.exists(check_fn)) {
        return(as.data.frame(readr::read_tsv(check_fn, progress = FALSE,
          col_types = readr::cols(gene = "c", cis_snp = "c", .default = "d"))))
      }
    }
    
    if (la_mode) {
      rows = cis_rows(g_chr[j], g_left[j], g_right[j])
      if (!length(rows)) return(NULL)
      D = lapply(local_ancestry$dosage, function(m) m[rows,,drop=F])
      H = lapply(local_ancestry$hapcount, function(m) m[rows,,drop=F])
      if (permutation_approach=="permute") {   # same shuffle of individuals for every ancestry
        perm = sample(ncol(D[[1]]))
        D = lapply(D, function(m) { colnames(m) = colnames(m)[perm]; m }); H = lapply(H, function(m) { colnames(m) = colnames(m)[perm]; m })
      }
      y = as.numeric(input[g_row[j],]); Uy = drop(crossprod_U(U, y))
      gene_results = la_gene(gene, D, H, anno, C, U, lambda, Uy, UX0, permutation_approach=="boot", maf_threshold,
                             curve_at, sdC, eig, y)
      if (!is.null(checkpoint_dir) && !is.null(gene_results)) write_checkpoint(gene_results, check_fn)
      return(gene_results)
    }

    geno_here = if (is.matrix(genotype)) {
      rows = cis_rows(g_chr[j], g_left[j], g_right[j])
      if (length(rows)) genotype[rows,,drop=F] else NULL
    } else get_cis_geno(genotype, 
                              chrom = geneloc[gene,"chr"], 
                              left = geneloc[gene,"left"]-cisdist, 
                              right = geneloc[gene,"right"]+cisdist, 
                              snploc = snploc,
                              genome_build = genome_build)
    if (is.null(geno_here)) return(NULL)
    
    imp_geno = impute_mean(geno_here)
    if (maf_threshold > 0) {
      af = rowMeans(geno_here, na.rm=T)/2 # ALT frequency, on unimputed genotypes
      mafs = pmin(af, 1 - af)
      ok = !is.na(mafs) & mafs > maf_threshold   # NA: no calls
      imp_geno = imp_geno[ok,,drop=F]
      if (!is.null(rc$rot)) rows = rows[ok]
      if (nrow(imp_geno)==0) return(NULL)
    }
    
    cat(gene, nrow(imp_geno), " cis snps\n")

    if (permutation_approach=="permute") colnames(imp_geno)=colnames(imp_geno)[ sample(ncol(imp_geno),ncol(imp_geno)) ]

    G = t(imp_geno[, anno$individual, drop=F])                     # samples x SNPs
    storage.mode(G) = "double"
    # >= 5 ALT alleles; varies across samples: N sum(x^2) == (sum x)^2 iff x is constant (Cauchy-Schwarz), exact
    # here: a SNP constant among its calls is filled with that same count (integer sums divide exactly), and any
    # other column's variance is far above rounding (counts, or means of counts)
    cs = colSums(G)
    keep = rowSums(imp_geno) >= 5 & nrow(G) * colSums(G * G) != cs * cs
    if (!any(keep)) return(NULL)
    G = G[, keep, drop=F]
    if (!is.null(rc$rot)) attr(G, "suez_rotated") = c(rc$rot, list(rc$col[rows[keep]]))
    y = as.numeric(input[g_row[j],]); Uy = drop(crossprod_U(U, y))

    if (debug) cat("Fitting", ncol(G), "SNPs...\n")
    curves = !is.null(curve_at)
    fit = if (threads > 1) .Call(suez_fit_gene_threads, U, lambda, Uy, UX0, G, C, permutation_approach=="boot", threads, curves)
      else .Call(suez_fit_gene, U, lambda, Uy, UX0, G, C, permutation_approach=="boot", curves)   # src/lmm.cpp
    m = fit$res
    # columns as a list (data.frame() + 8 `$<-` cost ~0.5 ms per gene)
    S = nrow(m)
    gene_results = list(gene=rep(gene, S), cis_snp=colnames(G), l0=rep(fit$l0, S), l_geno=m[,1], l_interact=m[,2],
                        p_geno=lrt_p(m[,1], fit$l0, 1, length(Uy), ncol(UX0) + 1), df_interact=as.integer(m[,3]),
                        p_interact=ifelse(m[,3] > 0, lrt_p(m[,2], m[,1], m[,3], length(Uy), ncol(UX0) + 1 + m[,3]), NA_real_),
                        beta_geno=m[,4], se_geno=m[,5])
    if (permutation_approach=="boot") {
      # parametric bootstrap under the genotype (no-interaction) model, one draw per SNP
      gene_results$l_boot_geno = m[,6]
      gene_results$l_boot_interact = m[,7]
    }
    if (curves) {
      q = ncol(C); k1 = 1 + q
      mu = if (project_covariates) null_coef(eig, y, Uy, fit$s2[1], fit$s2[2]) else
        list(b = fit$b0[1:q], V = fit$V0[1:q, 1:q, drop = FALSE])
      gene_results = mu_curve(gene_results, mu$b, mu$V, sdC, curve_at, S)
      gene_results = add_curve(gene_results, "beta_curve_", fit$gx[, 1:k1, drop = FALSE], fit$gx[, -(1:k1), drop = FALSE],
                               cbind(1, curve_at))
    }
    gene_results = structure(gene_results, class="data.frame", row.names=c(NA, -S))

    if (!is.null(checkpoint_dir)){
      cat("Saving results to ", checkpoint_dir, "\n")
      write_checkpoint(gene_results, check_fn)
    }

    gene_results
  }

  # results are combined once at the end (combining pairwise copies the growing table at every gene), in gene order
  res = list()
  for (b in blocks) {
    if (!is.null(rc$rot)) { rc$rot = NULL; invisible(gc(FALSE)) }   # free the last block before the next is made
    brows = if (rot_on) sort(unique(unlist(cr[b]))) else integer(0)
    if (length(brows)) {
      # imputed (as impute_mean) and built per 256-SNP chunk in C++: no SNPs x individuals copies here
      rc$rot = .Call(suez_rotate_terms, U, genotype, brows - 1L, match(anno$individual, colnames(genotype)) - 1L, C,
                     max(threads, foreach::getDoParWorkers()))
      rc$col = integer(nrow(genotype)); rc$col[brows] = seq_along(brows)
    }
    res = c(res, foreach(j=b, .errorhandling=errorhandling) %dopar% list(j, fit_one(genes[j], seeds[j], j)))
  }
  rc$rot = NULL
  unsink()
  dead = vapply(res, is.null, NA)   # genes of a worker that was killed
  if (debug && any(dead)) stop(sum(dead), " gene(s) lost: a parallel worker was killed (out of memory?).", call. = FALSE)
  res = res[!dead]; done = vapply(res, `[[`, 0L, 1)
  failed = genes[setdiff(seq_along(genes), done)]
  if (length(failed)) warning(length(failed), " gene(s) failed and are not in the results, e.g. ",
                              paste(utils::head(failed, 3), collapse = ", "), ". Use debug = TRUE to see the error.", call. = FALSE)
  bind_tables(lapply(res[order(done)], `[[`, 2))
}

# Ids as character: as.character(100000) is "1e+05"
id_chr = function(x) {
  s = as.character(x)
  if (is.numeric(x)) { i = which(x == round(x)); s[i] = format(x[i], scientific = FALSE, trim = TRUE, digits = 15) }
  s
}

# Condition columns that are nearly collinear (year and year^2) lose digits in the fits and in the rank decisions. Then
# (R^2 of a centred column on the earlier ones > 0.99) each column is replaced by its scaled residual on the intercept
# and the earlier columns, so the nested spans, and all tests, are the same. A: C_new = cbind(1, C) %*% A; NULL if C is
# kept. Constant or exactly redundant columns stay as they are: the fits drop them.
well_scaled = function(C) {
  q = ncol(C); O = C; A = rbind(0, diag(q)); used = integer(0); near = FALSE
  for (j in seq_len(q)) {
    x = C[, j]; a = A[, j]; n0 = sqrt(sum((x - mean(x))^2))
    if (!(n0 > 1e-10 * sqrt(sum(x^2)))) next
    P = qr(cbind(1, O[, used])); T = cbind(c(1, numeric(q)), A[, used])
    for (i in 1:2) { b = qr.coef(P, x); x = x - drop(cbind(1, O[, used]) %*% b); a = a - drop(T %*% b) }
    r = sqrt(sum(x^2)) / n0
    if (r < 1e-7) next
    if (r < 0.1) near = TRUE
    s = sqrt(mean(x^2)); O[, j] = x / s; A[, j] = a / s; used = c(used, j)
  }
  if (near) list(C = O, A = A) else list(C = C)
}

# Written under a temporary name first: a run that is killed leaves no partial file that a restart would reuse
write_checkpoint = function(x, fn) {
  tmp = file.path(dirname(fn), paste0(".partial-", Sys.getpid(), "-", basename(fn)))
  readr::write_tsv(x, tmp)
  if (!file.rename(tmp, fn)) stop("could not write ", fn, call. = FALSE)
}

# Curve columns <prefix><label> and se_<prefix><label>: h'b and sqrt(h'Vh) per SNP at each row h of H,
# b [S x d], V [S x d^2] column-major
add_curve = function(out, prefix, b, V, H) {
  for (p in seq_len(nrow(H))) {
    h = H[p, ]; lab = rownames(H)[p]
    out[[paste0(prefix, lab)]] = drop(b %*% h)
    out[[paste0("se_", prefix, lab)]] = sqrt(drop(V %*% as.vector(h %o% h)))
  }
  out
}

# mu_curve_<label>: condition trajectory of the no-genotype model, relative to the condition whose row of
# curve_at is 0 (the intercept is not estimated); b, V on the standardized X0 scale, repeated on S rows
mu_curve = function(out, b, V, sdC, curve_at, S) {
  if (!is.null(z <- attr(curve_at, "zero"))) curve_at = sweep(curve_at, 2, z)   # rescaled condition (well_scaled)
  add_curve(out, "mu_curve_", matrix(b / sdC, S, length(b), byrow = TRUE),
            matrix(as.vector(V / outer(sdC, sdC)), S, length(V), byrow = TRUE), curve_at)
}

# dplyr::bind_rows() for per-gene data.frames with the same columns (identical() result), without loading
# dplyr (~33 MB, ~0.15 s); anything else (checkpoint tibbles from read_tsv) goes to bind_rows
bind_tables = function(res) {
  res = res[!vapply(res, is.null, NA)]
  nm = if (length(res)) names(res[[1]])
  same = length(res) && all(vapply(res, function(x) identical(class(x), "data.frame") && identical(names(x), nm) &&
    identical(vapply(x, typeof, ""), vapply(res[[1]], typeof, "")), NA))
  if (!same) return(dplyr::bind_rows(res))
  out = lapply(seq_along(nm), function(k) unlist(lapply(res, `[[`, k), use.names = FALSE)); names(out) = nm
  structure(out, class = "data.frame", row.names = c(NA, -length(out[[1]])))
}
