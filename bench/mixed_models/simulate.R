# ---- Mixed-model benchmark: simulated data --------------------------------------
# Makes: the simulated datasets read by every tool of the mixed-model benchmark (G* Gaussian, C* counts, T* timing).
# Inputs:  none (all parameters are in SCEN below; one fixed seed per scenario). Needs plink 1.9 to check the bed files.
# Outputs: data/<scenario>/
#   geno.{bed,bim,fam}  A1 = ALT = counted allele (read back with plink and compared with geno.tsv.gz); FID = IID = donor
#   geno.tsv.gz         snp, then one column per donor (ALT count)
#   snps.tsv            snp, chr, pos, ref, alt, alt_freq, gene
#   genes.tsv           gene, chr, start, end, subset (1 = common subset for slow tools); C*: level, dispersion
#   samples.tsv         sample, donor, condition, cov_* (fixed covariates for every tool); C*: libsize (offset)
#   expr.tsv.gz         gene, then one column per sample: normal scores per gene (C*: standardised log1p CP10K per cell)
#   counts.tsv.gz       C* only: gene x cell raw counts
#   pb_expr.tsv.gz, pb_samples.tsv   C* only: pseudobulk per donor x condition, normal scores of log2(CPM + 1)
#   epcs.tsv            G7 only: sample, epc1-epc10 (expression PCs after removing the condition)
#   kinship.tsv         G5, T*: donor x donor GRM from all SNPs; pedigree.tsv (G5): donor, family, father, mother, pop
#   truth.tsv           gene, snp (causal, NA for null), type (null, shared, response, specific, hetero), effect (mean
#                       over samples), effect_int (largest difference between conditions), eff_<condition>.
#                       Per ALT allele, in units of expr.tsv.gz (G*, T*) or natural-log rate (C*).
# How to run (on the server, from /path/to/suez_bench; no scenario = all):
#   Rscript scripts/simulate.R [scenario ...]
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages({ library(data.table); library(genio) })
setDTthreads(4)

# var: variance shares (donor, poly = polygenic, factors = hidden factors; the rest is noise)
# pve: range of the variance explained by a shared eQTL; pve_int: response effect, relative to the noise variance
base = list(donors = 200, conds = 2, spg = 40, null = 2000, types = c(shared = 200, response = 200), var = c(donor = .5),
            pve = c(.01, .06), pve_int = c(.04, .16))
S = function(seed, ...) modifyList(c(base, seed = seed), list(...))
SCEN = list(
  G1       = S(101, conds = 1, types = c(shared = 200), var = c(donor = 0), pve = c(.02, .10)),
  G2_icc0  = S(102, var = c(donor = 0)),
  G2_icc30 = S(103, var = c(donor = .3)),
  G2_icc60 = S(104, var = c(donor = .6)),
  G2_icc90 = S(105, var = c(donor = .9)),
  G3       = S(106, donors = 150, conds = 4, types = c(shared = 200, specific = 200, hetero = 200)),
  G3_hetvar = S(107, donors = 150, conds = 4, types = c(shared = 200, specific = 200, hetero = 200),
                noise_sd = c(.5, .8, 1.1, 1.4)),        # noise SD differs between conditions
  G4       = S(108, conds = 6, unbalanced = TRUE, types = c(shared = 200, specific = 200), covs = TRUE),
  G5       = S(109, related = TRUE, var = c(donor = .2, poly = .4), kinship = TRUE),
  G6_n20   = S(110, donors = 20, conds = 4, types = c(shared = 200, specific = 200), pve = c(.2, .6), pve_int = c(.5, 2)),
  G6_n40   = S(111, donors = 40, conds = 4, types = c(shared = 200, specific = 200), pve = c(.1, .3), pve_int = c(.25, 1)),
  G7       = S(112, var = c(donor = .3, factors = .4)),
  C1       = S(201, donors = 100, conds = 1, types = c(shared = 200), cells = 30, pve = c(.05, .2)),
  C2       = S(202, donors = 100, conds = 2, cells = 15, pve = c(.05, .2), pve_int = c(.1, .4)),
  C2_dxc   = S(203, donors = 100, conds = 2, cells = 15, pve = c(.05, .2), pve_int = c(.1, .4), dxc_sd = .2),  # + donor x condition effect
  T1       = S(301, donors = 200,  spg = 200, null = 100, types = c(shared = 20), kinship = TRUE),
  T2       = S(302, donors = 500,  spg = 200, null = 100, types = c(shared = 20), kinship = TRUE),
  T3       = S(303, donors = 1000, spg = 200, null = 100, types = c(shared = 20), kinship = TRUE))

normal_scores = function(m) { n = ncol(m); t(apply(m, 1, function(x) qnorm((rank(x) - .5) / n))) }
write_mat = function(m, id, file, digits = 5) {
  d = data.table(rownames(m), if (is.integer(m)) m else round(m, digits)); setnames(d, 1, id); fwrite(d, file, sep = "\t")
}

simulate = function(nm) {
  p = SCEN[[nm]]; set.seed(p$seed); out = file.path("data", nm); dir.create(out, recursive = TRUE, showWarnings = FALSE)
  n = p$donors; ng = p$null + sum(p$types); spg = p$spg; donors = sprintf("D%04d", 1:n); conds = paste0("c", 1:p$conds)
  genes = sprintf("G%05d", 1:ng)
  type = sample(rep(c("null", names(p$types)), c(p$null, p$types)))
  gloc = data.table(gene = genes, chr = (1:ng - 1L) %/% 250L + 1L, start = ((1:ng - 1L) %% 250L + 1L) * 300000L)
  gloc[, end := start + 1000L]

  ## genotypes: haplotypes = thresholded latent AR(1) over position (correlation exp(-distance / 50 kb))
  pos = t(replicate(ng, sort(sample(-95000:95000, spg)))) + gloc$start
  founders = if (isTRUE(p$related)) n / 2 else n        # families of 4: two founders and two children
  pop = if (isTRUE(p$related)) rep(rep(0:1, length.out = n / 4), each = 2) else rep(0, founders)
  hap_pop = rep(pop, each = 2); nh = 2 * founders; z = matrix(rnorm(ng * nh), ng); G = matrix(0L, ng * spg, n)
  if (isTRUE(p$related)) {
    f1 = rep(seq(1, founders, 2), each = 2); f2 = f1 + 1   # parents of child k = 1..n/2
    pick = function(par) sapply(2 * par - 1, function(h) h + rbinom(ng, 1, .5))   # gene x child: transmitted haplotype
    h1 = pick(f1); h2 = pick(f2)
  }
  kmin = max(5, ceiling(.05 * nh))
  for (j in 1:spg) {
    if (j > 1) { r = exp(-(pos[, j] - pos[, j - 1]) / 50000); z = r * z + sqrt(1 - r^2) * matrix(rnorm(ng * nh), ng) }
    shift = if (any(pop > 0)) outer(rnorm(ng, 0, .3), hap_pop) else 0
    k = round(runif(ng, kmin, founders)); flip = rbinom(ng, 1, .5)
    H = (t(apply(z + shift, 1, rank)) <= k) * 1L; H = abs(H - flip)
    g = H[, seq(1, nh, 2)] + H[, seq(2, nh, 2)]
    if (isTRUE(p$related)) g = cbind(g, sapply(seq_along(f1), function(c) H[cbind(1:ng, h1[, c])] + H[cbind(1:ng, h2[, c])]))
    G[seq(j, by = spg, length.out = ng), ] = as.integer(g)
  }
  snps = data.table(snp = sprintf("rs%07d", seq_len(ng * spg)), chr = rep(gloc$chr, each = spg), pos = as.integer(t(pos)),
                    ref = "A", alt = "G", alt_freq = rowMeans(G) / 2, gene = rep(genes, each = spg))
  keep = pmin(snps$alt_freq, 1 - snps$alt_freq) * 2 * n >= max(5, .1 * n) - 1e-9   # MAF >= 0.05, >= 5 minor alleles
  G = G[keep, ]; snps = snps[keep]; dimnames(G) = list(snps$snp, donors)
  causal = snps[, .(snp = snp[sample.int(.N, 1)]), by = gene][match(genes, gene), snp]

  ## samples
  s = if (!is.null(p$cells)) {
    d = CJ(condition = conds, donor = donors)[order(donor, condition)]
    d[rep(1:.N, pmax(5, rnbinom(.N, mu = p$cells, size = 4)))][, sample := sprintf("%s_%s_%03d", donor, condition, seq_len(.N)), by = .(donor, condition)]
  } else {
    d = CJ(donor = donors, condition = conds)
    if (isTRUE(p$unbalanced)) d = d[, .SD[sort(sample.int(.N, sample.int(.N, 1)))], by = donor]
    d[, sample := paste(donor, condition, sep = "_")]
  }
  s = s[, .(sample, donor, condition)]; N = nrow(s); di = match(s$donor, donors); ci = match(s$condition, conds)

  ## kinship, pedigree, genotype PCs
  if (isTRUE(p$kinship)) {
    f = snps$alt_freq; Z = (G - 2 * f) / sqrt(2 * f * (1 - f)); K = crossprod(Z) / nrow(Z)
    fwrite(data.table(donor = donors, round(K, 6)), file.path(out, "kinship.tsv"), sep = "\t")
  }
  if (isTRUE(p$related)) {
    kid = (founders + 1):n; ped = data.table(donor = donors, family = c(rep(1:(n / 4), each = 2), rep(1:(n / 4), each = 2)),
      father = NA_character_, mother = NA_character_, pop = c(pop, pop[f1])); ped[kid, `:=`(father = donors[f1], mother = donors[f2])]
    fwrite(ped, file.path(out, "pedigree.tsv"), sep = "\t", na = "NA", quote = FALSE)
    A = diag(n); A[cbind(kid, f1)] = A[cbind(f1, kid)] = A[cbind(kid, f2)] = A[cbind(f2, kid)] = .5
    sib = kid[seq(1, length(kid), 2)]; A[cbind(sib, sib + 1)] = A[cbind(sib + 1, sib)] = .5
    pcs = eigen(K, symmetric = TRUE)$vectors[, 1:2] * sqrt(n); s[, `:=`(cov_pc1 = pcs[di, 1], cov_pc2 = pcs[di, 2])]
  }
  if (isTRUE(p$covs)) { sex = rbinom(n, 1, .5); age = rnorm(n); s[, `:=`(cov_sex = sex[di], cov_age = age[di])] }

  ## effects per ALT allele and condition (gene x condition)
  v = c(donor = 0, poly = 0, factors = 0); v[names(p$var)] = p$var; noise = 1 - sum(v)
  vg = apply(G[causal, ], 1, var); sgn = sample(c(-1, 1), ng, TRUE); K1 = length(conds)
  if (!is.null(p$cells)) {   # counts: variances of the donor-level log rate
    level = rep(c("low", "moderate"), length.out = ng); mu = exp(ifelse(level == "low", runif(ng, log(.05), log(.3)), runif(ng, 0, log(5))))
    phi = sample(c(0, .5), ng, TRUE); gloc[, `:=`(level = level, mean_count = round(mu, 4), dispersion = phi)]
    tau = .3; unit = tau^2 + (1 / mu + phi) / (p$cells * K1); unit_int = 2 * (1 / mu + phi) / p$cells + 2 * sum(p$dxc_sd^2)
  } else { unit = 1; unit_int = noise }
  b = sgn * sqrt(runif(ng, p$pve[1], p$pve[2]) * unit / vg); bi = sgn * sqrt(runif(ng, p$pve_int[1], p$pve_int[2]) * unit_int / vg)
  E = matrix(0, ng, K1, dimnames = list(genes, conds))
  E[type == "shared", ] = b[type == "shared"]
  E[type == "response", K1] = bi[type == "response"]
  w = which(type == "specific"); E[cbind(w, sample.int(K1, length(w), TRUE))] = bi[w]
  w = which(type == "hetero"); E[w, ] = b[w] * matrix(rnorm(length(w) * K1, 1, .8), ncol = K1)
  gen = G[causal, di] * E[, ci]                        # genetic part, gene x sample
  main = matrix(rnorm(ng * K1, 0, .3), ng)[, ci]       # condition effects
  rn = function(r, c, sd) matrix(rnorm(r * c, 0, sd), r)

  if (is.null(p$cells)) {
    nsd = sqrt(noise) * (if (is.null(p$noise_sd)) rep(1, K1) else p$noise_sd)[ci]
    Y = main + gen + rn(ng, n, sqrt(v["donor"]))[, di] + rn(ng, N, 1) * rep(nsd, each = ng)
    if (v["poly"] > 0) Y = Y + (rn(ng, n, sqrt(v["poly"])) %*% chol(A))[, di] + outer(rnorm(ng, 0, .3), c(pop, pop[f1])[di])
    if (v["factors"] > 0) {                            # 5 donor-level and 5 sample-level hidden factors
      U = cbind(rn(n, 5, 1)[di, ], rn(N, 5, 1)); Y = Y + rn(ng, 10, sqrt(v["factors"] / 10)) %*% t(U)
    }
    if (isTRUE(p$covs)) Y = Y + outer(rnorm(ng, 0, .3), s$cov_sex) + outer(rnorm(ng, 0, .3), s$cov_age)
    Q = normal_scores(Y); dimnames(Q) = list(genes, s$sample)
    sc = rowSums(Q * (Y - rowMeans(Y))) / rowSums((Y - rowMeans(Y))^2)   # raw -> normal-score units
    E = E * sc
    if (v["factors"] > 0) {
      R = t(residuals(lm(t(Q) ~ s$condition))); e = svd(R, nu = 0, nv = 10)$v * sqrt(N); colnames(e) = paste0("epc", 1:10)
      fwrite(data.table(sample = s$sample, round(e, 6)), file.path(out, "epcs.tsv"), sep = "\t")
    }
  } else {
    lib = round(rlnorm(N, log(5000), .4)); s[, libsize := lib]
    eta = log(mu) + main + gen - rowMeans(gen) + rn(ng, n, tau)[, di]
    if (!is.null(p$dxc_sd)) eta = eta + rn(ng, n * K1, p$dxc_sd)[, (di - 1) * K1 + ci]
    m = exp(eta) * rep(lib / mean(lib), each = ng)
    if (any(phi > 0)) { w = phi > 0; m[w, ] = m[w, ] * matrix(rgamma(sum(w) * N, 1 / phi[w], 1 / phi[w]), sum(w)) }
    Y = matrix(rpois(length(m), m), ng, dimnames = list(genes, s$sample))
    write_mat(Y, "gene", file.path(out, "counts.tsv.gz"))
    Q = t(scale(t(log1p(sweep(Y, 2, lib, "/") * 1e4))))
    grp = factor(paste(s$donor, s$condition, sep = "_")); pb = s[!duplicated(grp), .(sample = paste(donor, condition, sep = "_"), donor, condition)]
    cnt = t(rowsum(t(Y), grp))[, pb$sample]; tot = tapply(lib, grp, sum)[pb$sample]
    PB = normal_scores(log2(sweep(cnt, 2, tot, "/") * 1e6 + 1)); colnames(PB) = pb$sample
    write_mat(PB, "gene", file.path(out, "pb_expr.tsv.gz")); fwrite(pb, file.path(out, "pb_samples.tsv"), sep = "\t")
  }
  stopifnot(!anyNA(Q), identical(colnames(Q), s$sample))

  ## write
  truth = data.table(gene = genes, snp = ifelse(type == "null", NA, causal), type = type, effect = rowMeans(E[, ci, drop = FALSE]),
                     effect_int = apply(E, 1, function(x) diff(range(x))), E)
  setnames(truth, conds, paste0("eff_", conds)); fwrite(truth, file.path(out, "truth.tsv"), sep = "\t", na = "NA", quote = FALSE)
  gloc[, subset := as.integer(seq_len(.N) %in% unlist(lapply(split(seq_len(.N), type), function(i) i[seq_len(min(length(i), if (type[i[1]] == "null") 300 else 100))])))]
  fwrite(gloc, file.path(out, "genes.tsv"), sep = "\t"); fwrite(s, file.path(out, "samples.tsv"), sep = "\t")
  fwrite(snps, file.path(out, "snps.tsv"), sep = "\t")
  write_mat(Q, "gene", file.path(out, "expr.tsv.gz")); write_mat(G, "snp", file.path(out, "geno.tsv.gz"))
  bfile = file.path(out, "geno")
  write_plink(bfile, G, bim = data.frame(chr = snps$chr, id = snps$snp, posg = 0, pos = snps$pos, alt = snps$alt, ref = snps$ref),
              fam = data.frame(fam = donors, id = donors, pat = 0, mat = 0, sex = 0, pheno = -9), verbose = FALSE)

  ## check: plink's count of allele A1 (= ALT) equals geno.tsv.gz
  tmp = tempfile(); stopifnot(system2("plink", c("--bfile", bfile, "--keep-allele-order", "--recode", "A", "--out", tmp), stdout = FALSE, stderr = FALSE) == 0)
  r = fread(paste0(tmp, ".raw")); back = t(as.matrix(r[, -(1:6)]))
  stopifnot(all(back == G), all(grepl("_G$", names(r)[-(1:6)])), identical(as.character(r$IID), donors))
  unlink(paste0(tmp, "*"))
  cat(sprintf("%s: %d donors, %d samples, %d genes (%s), %d SNPs, bed check ok\n", nm, n, N, ng,
              paste(names(table(type)), table(type), collapse = ", "), nrow(G)))
}
which = commandArgs(TRUE); if (!length(which)) which = names(SCEN)
stopifnot(which %in% names(SCEN))
for (nm in which) simulate(nm)
