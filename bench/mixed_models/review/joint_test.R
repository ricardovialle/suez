# Makes: (1) suez "any effect" test, LRT of l_interact vs l0 (columns suez already returns), against mmQTL's random-effect test;
#   (2) suez on cells of C2_dxc with a donor x condition kernel added (0.5 ZZ' + 0.5 DD'), subset genes
# Inputs: data/, out/. Outputs: verify_mixed/v_joint_<sc>.tsv.gz, printed summary. Run (server, /path/to/suez_bench): Rscript review/joint_test.R
suppressPackageStartupMessages({library(data.table); library(suez, lib.loc = "/path/to/suez_bench/lib/fix"); library(doMC)}); registerDoMC(6); set.seed(3)
mat = function(f) {x = fread(f); m = as.matrix(x[, -1]); rownames(m) = x[[1]]; m}
run = function(sc, K = NULL) { d = function(f) file.path("data", sc, f); s = fread(d("samples.tsv")); g = fread(d("genes.tsv"))[subset == 1]; sn = fread(d("snps.tsv")); Y = mat(d("expr.tsv.gz"))[g$gene, ]
  cv = as.data.frame(s)[, grep("^cov_", names(s)), drop = FALSE]
  r = as.data.table(map_interaction_qtl(Y, mat(d("geno.tsv.gz")), data.frame(geneid = g$gene, chr = g$chr, left = g$start, right = g$end), data.frame(snpid = sn$snp, chr = sn$chr, pos = sn$pos),
    data.frame(individual = s$donor, condition = s$condition), sample_kernel = if (is.null(K)) NULL else K(s), normalization_approach = "none", permutation_approach = "none", cisdist = 1e5, covariates = if (ncol(cv)) as.matrix(cv)))
  k = uniqueN(s$condition); m = nrow(s) - k - ncol(cv); r[, p_joint := pf(expm1(pmax(0, 2 * (l_interact - l0)) / m) * (m - k) / k, k, m - k, lower.tail = FALSE)]
  r[, type := fread(d("truth.tsv"), na.strings = "NA")[match(r$gene, gene), type]]; r }
lam = function(p) qchisq(median(p), 1, lower.tail = FALSE) / qchisq(.5, 1)
gp = function(r, col) r[, .(b = min(get(col)) * .N), by = .(gene, type)]
for (sc in c("G3", "G3_hetvar", "G4", "G6_n20", "G6_n40")) { r = run(sc); o = fread(sprintf("out/%s/mmqtl__native.tsv.gz", sc))[r[, .(gene, snp = cis_snp)], on = c("gene", "snp")]; r[, p_mm := o$p]; fwrite(r, sprintf("verify_mixed/v_joint_%s.tsv.gz", sc), sep = "\t")
  a = gp(r, "p_joint"); b = gp(r[!is.na(p_mm)], "p_mm"); b = b[match(a$gene, gene)]; nu = which(a$type == "null"); q = function(v) sort(v)[ceiling(.05 * length(v))]
  cat(sprintf("%s lambda joint %.3f mm %.3f | gene_fpr joint %.3f mm %.3f\n", sc, lam(r[type == "null", p_joint]), lam(r[type == "null" & !is.na(p_mm), p_mm]), mean(a$b[nu] < .05), mean(b$b[nu] < .05)))
  for (ty in setdiff(unique(a$type), "null")) { w = which(a$type == ty); f = function(n, i) c(mean(a$b[i] <= q(a$b[n])), mean(b$b[i] <= q(b$b[n]))); p = f(nu, w); bt = replicate(1000, diff(f(sample(nu, replace = TRUE), sample(w, replace = TRUE))))
    cat(sprintf("   %-8s matched power suez joint %.2f, mmQTL random %.2f, mm - joint %+.2f [%+.2f, %+.2f]\n", ty, p[1], p[2], p[2] - p[1], quantile(-(-bt), .025), quantile(bt, .975))) } }
for (nm in c("default", "donor+dxc")) { r = run("C2_dxc", if (nm == "default") NULL else function(s) { D = paste(s$donor, s$condition); .5 * outer(s$donor, s$donor, "==") + .5 * outer(D, D, "==") })
  z = r$type %in% c("null", "shared"); b = r[, .(b = min(p_interact) * .N), by = .(gene, type)]; n = b[type != "response", b]
  cat(sprintf("C2_dxc cells kernel %s: int lambda %.3f fpr.05 %.4f gene_fpr %.3f response matched %.2f nominal %.2f; eqtl lambda %.3f\n", nm, lam(r$p_interact[z]), mean(r$p_interact[z] < .05), mean(n < .05), mean(b[type == "response", b] <= sort(n)[ceiling(.05 * length(n))]), mean(b[type == "response", b] < .05), lam(r[type == "null", p_geno]))) }
