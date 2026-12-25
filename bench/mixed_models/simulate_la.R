# ---- Mixed-model benchmark: admixed donors ----------------------------------------
# Makes: simulated admixed cohorts for the local-ancestry comparison of suez with Tractor.
#   Haplotype ancestry is a switching process along each chromosome (12 generations, 1 cM/Mb): at a switch the new
#   ancestry is drawn from the donor's global ancestry (Dirichlet). Alleles: thresholded AR(1) Gaussian haplotypes with
#   ancestry-specific LD length and allele frequencies (Balding-Nichols, Fst 0.15); 15% of the SNPs exist in one ancestry
#   only, at frequency 0.005-0.05.
#   y = 0.3 condition + 0.02 age + 0.2 sex + 0.5 global + 0.15 LA_anc0 + G effects + donor (var 0.5) + noise (var 0.5)
#   scenario   ancestries  donors  samples per donor    genes (null + 200 per causal type)  SNPs/gene
#   LA2_one    2           300     1                    250 (50 causal)                     40
#   LA3_one    3           300     1 (10 donors none)   250 (50 causal)                     40
#   LA2_rep2   2           200     2 conditions         2000 + 800                          20
#   LA2_rep4   2           200     4, one condition     2000 + 600                          20
#   LA2_unbal  2           200     1-6, one condition   2000 + 600                          20
#   LA3_rep2   3           200     2 conditions, 30% of the donors miss one   2000 + 800    20
#   Global ancestry: 2-way Dirichlet(6, 2); 3-way Dirichlet(4, 3, 0.4), and (4, 3, 0.15) in
#   LA3_one, so that anc2 has few or no carriers at a locus.
# Inputs:  none (fixed seed per scenario).
# Outputs: data/<scenario>/: la.anc<k>.{dosage,hapcount}.txt.gz (Tractor's format, one column per donor), genes.tsv,
#   snps.tsv, samples.tsv (sample donor condition cov_*), expr.tsv.gz (simulation units, not rank-normalised, so that
#   coverage can be scored), truth.tsv (gene snp type eff_anc<k> effint_anc<k>, per ALT allele). Null genes list their
#   middle SNP.
# How to run (on the server, from /path/to/suez_bench; no argument = all, about 3 min):
#   Rscript scripts/simulate_la.R [scenario ...]
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table)); setDTthreads(1)
cfg = list(LA2_one   = list(alpha = c(6, 2), n = 300, null = 200, per = 1, ns = 40, causal = 50 / 3),
           LA3_one   = list(alpha = c(4, 3, 0.15), n = 300, null = 200, per = 1, ns = 40, causal = 50 / 3, nopheno = 10),
           LA2_rep2  = list(alpha = c(6, 2), n = 200, null = 2000, per = 2, ns = 20, causal = 200, cond = TRUE),
           LA2_rep4  = list(alpha = c(6, 2), n = 200, null = 2000, per = 4, ns = 20, causal = 200),
           LA2_unbal = list(alpha = c(6, 2), n = 200, null = 2000, per = NA, ns = 20, causal = 200),
           LA3_rep2  = list(alpha = c(4, 3, 0.4), n = 200, null = 2000, per = 2, ns = 20, causal = 200, cond = TRUE, miss = 0.3))
want = commandArgs(TRUE); if (!length(want)) want = names(cfg)
stopifnot(want %in% names(cfg))

for (sc in want) {
  set.seed(6000 + match(sc, names(cfg))); z = cfg[[sc]]; k = length(z$alpha); n = z$n; nh = 2 * n
  dir = file.path("data", sc); dir.create(dir, FALSE, TRUE); anc = paste0("anc", 1:k - 1)
  types = c("shared", "spec_anc0", "spec_anc1", if (isTRUE(z$cond)) "resp_anc1")
  type = sample(c(rep("null", z$null), rep(types, length.out = round(z$causal * length(types))))); ng = length(type)
  # genes 300 kb apart on up to 22 chromosomes, SNPs within 95 kb of the gene start
  chr = sort(rep_len(1:22, ng)); if (ng < 500) chr = sort(rep_len(1:3, ng))
  genes = data.table(gene = sprintf("g%04d", 1:ng), chr = chr, start = 1e6 + 3e5 * (rowid(chr) - 1)); genes[, end := start + 1000]
  pos = as.vector(sapply(genes$start, function(s) sort(sample((s - 95000):(s + 95000), z$ns)))); S = length(pos)
  g = rep(1:ng, each = z$ns); snps = data.table(snp = sprintf("s%06d", 1:S), chr = chr[g], pos = pos, gene = genes$gene[g])

  theta = matrix(rgamma(n * k, rep(z$alpha, each = n)), n); theta = theta / rowSums(theta); th = theta[rep(1:n, 2), ]
  draw = function() 1L + rowSums(runif(nh) > t(apply(th, 1, cumsum))[, -k, drop = FALSE])
  f0 = runif(S, 0.05, 0.95); fst = 0.15
  p = sapply(1:k, function(a) rbeta(S, f0 * (1 - fst) / fst, (1 - f0) * (1 - fst) / fst))
  priv = which(runif(S) < 0.15); p[priv, ] = 0; p[cbind(priv, sample(k, length(priv), TRUE))] = runif(length(priv), 0.005, 0.05)
  # causal SNPs are common in every ancestry
  csnp = (1:ng - 1) * z$ns + z$ns / 2; cau = csnp[type != "null"]; p[cau, ] = runif(length(cau) * k, 0.2, 0.8)
  L = c(20e3, 60e3, 40e3)[1:k]                       # LD length in bp
  A = X = matrix(0L, S, nh); lat = matrix(0, nh, k)
  for (s in 1:S) {
    new = s == 1 || snps$chr[s] != snps$chr[s - 1]; d = if (new) Inf else pos[s] - pos[s - 1]
    cur = if (new) draw() else ifelse(runif(nh) < 1 - exp(-12 * d * 1e-8), draw(), cur)
    r = rep(exp(-d / L), each = nh); lat = r * lat + sqrt(1 - r^2) * rnorm(nh * k)
    A[s, ] = cur; X[s, ] = as.integer(lat[cbind(1:nh, cur)] < qnorm(p[s, cur]))
  }
  two = function(M) { M = M[, 1:n] + M[, n + 1:n]; dimnames(M) = list(snps$snp, sprintf("D%04d", 1:n)); M }
  H = lapply(1:k, function(a) two((A == a) * 1L)); D = lapply(1:k, function(a) two((A == a) * X))
  glob = sapply(H, colMeans) / 2

  per = if (is.na(z$per)) sample(1:6, n, TRUE) else rep(z$per, n); if (!is.null(z$nopheno)) per[sample(n, z$nopheno)] = 0
  don = rep(1:n, per); idx = rowid(don); cond = if (isTRUE(z$cond)) idx - 1 else 0 * idx
  if (!is.null(z$miss)) { drop = sample(n, z$miss * n); out = !(don %in% drop & cond == rbinom(n, 1, 0.5)[don]); don = don[out]; idx = idx[out]; cond = cond[out] }
  age = round(rnorm(n, 0, 10), 1); sex = rbinom(n, 1, 0.5); N = length(don)
  samp = data.table(sample = sprintf("%s_%d", colnames(H[[1]])[don], idx), donor = colnames(H[[1]])[don], condition = cond,
                    cov_age = age[don], cov_sex = sex[don])
  for (a in 1:(k - 1)) samp[[paste0("cov_", anc[a])]] = glob[don, a]
  size = c(shared = 0.35, spec_anc0 = 0.4, spec_anc1 = 0.7, resp_anc1 = 0.8)
  eff = sapply(1:k, function(a) ifelse(type == "shared" | type == paste0("spec_", anc[a]), size[type], 0)); eff[is.na(eff)] = 0
  efi = sapply(1:k, function(a) ifelse(type == paste0("resp_", anc[a]), size[type], 0)); efi[is.na(efi)] = 0
  Y = t(sapply(1:ng, function(i) {
    s = csnp[i]; Ga = sapply(D, function(m) m[s, don])
    drop(0.3 * cond + 0.02 * age[don] + 0.2 * sex[don] + 0.5 * glob[don, 1] + 0.15 * H[[1]][s, don] + Ga %*% eff[i, ] +
           cond * Ga %*% efi[i, ] + rnorm(n, 0, sqrt(0.5))[don] + rnorm(N, 0, sqrt(0.5)))
  }))
  colnames(Y) = samp$sample
  w = function(x, f) fwrite(x, file.path(dir, f), sep = "\t", quote = FALSE, na = "NA")
  meta = data.table(CHROM = snps$chr, POS = snps$pos, ID = snps$snp, REF = "A", ALT = "G")
  for (a in 1:k) { w(cbind(meta, D[[a]]), sprintf("la.%s.dosage.txt.gz", anc[a])); w(cbind(meta, H[[a]]), sprintf("la.%s.hapcount.txt.gz", anc[a])) }
  w(genes, "genes.tsv"); w(snps, "snps.tsv"); w(samp, "samples.tsv"); w(cbind(gene = genes$gene, as.data.table(Y)), "expr.tsv.gz")
  w(cbind(data.table(gene = genes$gene, snp = snps$snp[csnp], type = type), setnames(as.data.table(eff), paste0("eff_", anc)),
          setnames(as.data.table(efi), paste0("effint_", anc))), "truth.tsv")
  # checks: 2 haplotypes per donor, ALT copies never above the haplotypes that carry them, switches inside genes exist
  sw = mean(A[-1, ] != A[-S, ] & snps$gene[-1] == snps$gene[-S])
  stopifnot(all(Reduce(`+`, H) == 2), all(mapply(function(d, h) all(d <= h & d >= 0), D, H)), sw > 0)
  hc = sapply(H, rowSums); al = sapply(D, rowSums)
  cat(sprintf("%s: %d donors, %d samples, %d genes, %d SNPs; ancestry shares %s (donor sd %s); %.1f%% of gene haplotypes with a switch; SNPs with < 5 ALT or REF copies: %s; ancestry absent: %s\n",
              sc, n, N, ng, S, paste(round(colMeans(glob), 3), collapse = " "), paste(round(apply(glob, 2, sd), 3), collapse = " "),
              100 * mean(rowsum((A[-1, ] != A[-S, ] & g[-1] == g[-S]) + 0L, g[-1]) > 0),
              paste(colSums(al < 5 | hc - al < 5), collapse = " "), paste(colSums(hc == 0), collapse = " ")))
}
