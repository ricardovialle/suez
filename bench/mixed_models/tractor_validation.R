# ---- Mixed-model benchmark: suez local ancestry against Tractor -------------------
# Makes: the tables that compare suez local-ancestry eQTL tests with Tractor's run_tractor.R.
#   equality    one sample per donor, every SNP: suez against the official output and against lm(); every SNP where the two
#               tools differ or one gives NA is put in a class, and suez must equal lm() on the model that the class implies
#   joint       p_geno and p_het of suez against F tests between lm() fits
#   repeated    null calibration, power at matched gene-level error and coverage: suez, Tractor's model on all samples and on
#               donor means
#   interaction p_interact_<anc> against lm() on within-donor differences and lmer (Satterthwaite)
# Inputs:  data/LA*/ (simulate_la.R), out/LA*/ (run_la.sh), lib/fix.
# Outputs: results/tractor_{equality,classes,joint,calibration,power,coverage,interaction}.tsv
# How to run (on the server, from /path/to/suez_bench, in tmux; one core, about 15 min):
#   OMP_NUM_THREADS=1 Rscript scripts/tractor_validation.R [equality|repeated]   # no argument = both
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages({ library(data.table); library(suez, lib.loc = "/path/to/suez_bench/lib/fix"); library(lmerTest) })
setDTthreads(1); options(readr.num_threads = 1); part = commandArgs(TRUE); if (!length(part)) part = c("equality", "repeated")
stopifnot(part %in% c("equality", "repeated")); dir.create("results", FALSE)
save = function(x, f) { fwrite(x, sprintf("results/tractor_%s.tsv", f), sep = "\t", na = "NA", quote = FALSE); cat("\n==", f, "\n"); print(x, nrows = 200) }
load = function(sc) {
  f = function(x) file.path("data", sc, x); e = fread(f("expr.tsv.gz")); s = fread(f("samples.tsv"))
  list(la = read_tractor(f("la")), s = s, Y = { m = as.matrix(e[, -1]); rownames(m) = e$gene; m }, snps = fread(f("snps.tsv")), truth = fread(f("truth.tsv")),
       genes = fread(f("genes.tsv"))[, .(geneid = gene, chr, left = start, right = end)] |> as.data.frame(),
       X = as.matrix(s[, grep("^cov_", names(s)), with = FALSE]))
}
out_of = function(sc, m) fread(sprintf("out/%s/%s.tsv.gz", sc, m))
mx = function(a, b) if (any(o <- is.finite(a) & is.finite(b))) max(abs(a - b)[o]) else NA_real_
lp = function(p) -log10(p)
lam = function(p) median(qchisq(p, 1, lower.tail = FALSE), na.rm = TRUE) / qchisq(0.5, 1)
# suez's documented rule, on the donors that have a phenotype: >= 5 ALT copies in all and not constant; an ancestry's term
# needs >= 5 ALT and >= 5 REF copies on its haplotypes
rule = function(d) { u = unique(d$s$donor); al = sapply(d$la$dosage, function(m) rowSums(m[, u])); hc = sapply(d$la$hapcount, function(m) rowSums(m[, u]))
  G = Reduce(`+`, d$la$dosage)[, u]; list(tested = rowSums(G) >= 5 & rowSums(G != G[, 1]) > 0, present = al >= 5 & hc - al >= 5, al = al, hc = hc) }

if ("equality" %in% part) {
  eq = cl = jt = list()
  for (sc in c("LA2_one", "LA3_one")) {
    d = load(sc); k = length(d$la$dosage); ra = rule(d); don = d$s$donor
    for (cv in c("none", "cov")) {
      key = d$snps[, .(gene, snp)]; w = function(m, v) { x = out_of(sc, m); stopifnot(!anyDuplicated(x[, .(gene, snp, anc)]))
        as.matrix(dcast(x, gene + snp ~ anc, value.var = v)[key, on = c("gene", "snp")][, -(1:2)]) }
      S = lapply(c(b = "beta", s = "se", p = "p", af = "af", lp = "laprop"), function(v) w(paste0("suez__all_", cv), v))
      Tr = lapply(c(b = "beta", s = "se", p = "p", af = "af", lp = "laprop", n = "n", lb = "la_beta", lq = "la_p"), function(v) w(paste0("tractor__all_", cv), v))
      R = lapply(c(b = "beta", s = "se", p = "p", lb = "la_beta", lq = "la_p"), function(v) w(paste0("tractor_lm__all_", cv), v))
      sj = unique(out_of(sc, paste0("suez__all_", cv))[, .(gene, snp, p_joint, p_het, df)])[key, on = c("gene", "snp")]
      stopifnot(nrow(Tr$b) == nrow(key), all(Tr$n == length(don)))
      # expected suez result: base R lm() on the model without the terms that the rule leaves out
      E = list(b = NA * S$b, s = NA * S$b, p = NA * S$b); full = logical(nrow(key)); J = matrix(NA_real_, nrow(key), 4, dimnames = list(NULL, c("df", "geno", "het", "het_nested")))
      for (i in which(ra$tested)) {
        y = d$Y[key$gene[i], ]; h = sapply(d$la$hapcount, function(m) m[i, don]); g = sapply(d$la$dosage, function(m) m[i, don])
        pr = which(ra$present[i, ]); M0 = cbind(1, h[, -k], if (cv == "cov") d$X); M1 = cbind(M0, g[, pr])
        fit = function(M) { q = lm.fit(M, y); c(sum(q$residuals^2), q$df.residual) }
        rk = function(M) { M = M[, colSums(M^2) > 0, drop = FALSE]; qr(sweep(M, 2, sqrt(colSums(M^2)), "/"))$rank }
        full[i] = length(pr) == k && rk(M1) == ncol(M1); if (!length(pr)) { J[i, "df"] = 0; next }
        r1 = rk(M1); est = sapply(seq_along(pr), function(j) r1 > rk(M1[, -(ncol(M0) + j), drop = FALSE]))   # effect with a unique part
        # unnamed columns: hapcount and dosage columns share their names
        q = lm(y ~ ., data.frame(y = y, unname(M1[, -1]))); co = summary(q)$coefficients; nm = names(coef(q))[ncol(M0) + seq_along(pr)]
        co = co[match(nm, rownames(co)), , drop = FALSE]; co[!est, ] = NA
        E$b[i, pr] = co[, 1]; E$s[i, pr] = co[, 2]; E$p[i, pr] = co[, 4]
        f1 = fit(M1); Ft = function(f0) if (f0[2] > f1[2]) pf((f0[1] - f1[1]) / (f0[2] - f1[2]) / (f1[1] / f1[2]), f0[2] - f1[2], f1[2], lower.tail = FALSE) else NA
        J[i, ] = c(fit(M0)[2] - f1[2], Ft(fit(M0)), Ft(fit(cbind(M0, rowSums(g)))), Ft(fit(cbind(M0, rowSums(g[, pr, drop = FALSE])))))
      }
      few = rowSums(ra$al < 5 | ra$hc - ra$al < 5) > 0
      class = fifelse(!ra$tested, "not tested by suez: < 5 ALT copies in all or constant", fifelse(full, "same model in both tools",
              fifelse(few, "ancestry term left out by suez: < 5 ALT or REF copies on its haplotypes", "all terms pass the count rule, design rank deficient")))
      bad = rowSums(is.na(S$b) != is.na(E$b)) > 0 | (rowSums(!is.na(E$b)) > 0 & apply(abs(lp(S$p) - lp(E$p)), 1, function(v) any(v > 1e-6, na.rm = TRUE)))
      cl[[paste(sc, cv)]] = data.table(class, bad, sna = rowSums(is.na(S$b)), tna = rowSums(is.na(Tr$b)), i = seq_along(bad))[, { j = i; .(n_snps = .N, not_explained = sum(bad),
        effects = .N * k, na_in_both = sum(is.na(S$b[j, ]) & is.na(Tr$b[j, ])), na_only_suez = sum(is.na(S$b[j, ]) & !is.na(Tr$b[j, ])), na_only_tractor = sum(!is.na(S$b[j, ]) & is.na(Tr$b[j, ])),
        max_dlog10p_suez_expected_lm = mx(lp(S$p[j, ]), lp(E$p[j, ])), max_dbeta_suez_expected_lm = mx(S$b[j, ], E$b[j, ]), max_dbeta_suez_tractor = mx(S$b[j, ], Tr$b[j, ]),
        max_dlog10p_suez_tractor = mx(lp(S$p[j, ]), lp(Tr$p[j, ])), median_dlog10p_suez_tractor = median(abs(lp(S$p[j, ]) - lp(Tr$p[j, ])), na.rm = TRUE)) }, by = class][, `:=`(scenario = sc, covariates = cv)]
      a = which(class == "same model in both tools"); q = function(what, x, z, note) data.table(scenario = sc, covariates = cv, quantity = what, n_snps = NROW(x), n_values = sum(is.finite(x) & is.finite(z)),
        na_mismatch = sum(is.na(x) != is.na(z)), max_abs_diff = mx(x, z), note = note)
      eq[[paste(sc, cv)]] = rbind(
        q("beta", S$b[a, ], Tr$b[a, ], "official output, rounded to 6 decimals: 5e-7 expected"), q("se", S$s[a, ], Tr$s[a, ], "official output, rounded to 4 decimals: 5e-5 expected"),
        q("p (-log10)", lp(S$p[a, ]), lp(Tr$p[a, ]), "official output, not rounded"), q("p (relative)", S$p[a, ] / Tr$p[a, ], 0 * S$p[a, ] + 1, "suez / official - 1"),
        q("beta", S$b[a, ], E$b[a, ], "lm(), not rounded"), q("se", S$s[a, ], E$s[a, ], "lm(), not rounded"),
        q("af", S$af, Tr$af, "all SNPs in both; official uses every donor in the files, rounded to 6 decimals"), q("laprop", S$lp, Tr$lp, "all SNPs in both; as af"),
        q("af", S$af, (ra$al / ra$hc), "all SNPs in suez, from the donors with a phenotype"),
        q("tractor_lm p (-log10)", lp(R$p), lp(Tr$p), "all SNPs: Tractor's model in run_la.R against the official output"), q("tractor_lm beta", R$b, Tr$b, "as above, rounded"),
        q("LA coefficient", R$lb, Tr$lb, "official LAeff against lm: hapcount of the first k-1 ancestries, last one as reference (not reported by suez)"),
        q("LA p (-log10)", lp(R$lq), lp(Tr$lq), "as above"))
      hd = ra$tested & is.finite(J[, "het"]); drp = rowSums(ra$present) < k; nul = d$truth[key, on = "gene"]$type == "null"
      jr = function(test, set, x, z, ref) data.table(scenario = sc, covariates = cv, test, snps = set, reference = ref, n = sum(is.finite(x) & is.finite(z)), na_mismatch = sum(is.na(x) != is.na(z)),
        max_dlog10p = mx(lp(x), lp(z)), n_diff_gt_0.01 = sum(abs(lp(x) - lp(z)) > 0.01, na.rm = TRUE))
      t1 = ra$tested & !drp; t2 = ra$tested & drp
      jt[[paste(sc, cv)]] = rbind(jr("p_geno", "all tested", sj$p_joint[ra$tested], J[ra$tested, "geno"], "F: LA + G against LA"),
        jr("p_het", "all ancestries kept", sj$p_het[t1], J[t1, "het"], "F: LA + G against LA + sum(G)"),
        jr("p_het", "an ancestry left out", sj$p_het[t2], J[t2, "het"], "F against LA + sum over all ancestries (suez before 65bb05f; not nested)"),
        jr("p_het", "an ancestry left out", sj$p_het[t2], J[t2, "het_nested"], "F against LA + sum over the kept ancestries (nested; suez since 65bb05f)"))[, df_mismatch := sum(sj$df[ra$tested] != J[ra$tested, "df"])]
      if (sc == "LA3_one" && cv == "cov") {   # which ancestry is the reference does not matter for the G effects
        r = map_interaction_qtl(d$Y, NULL, d$genes, d$la$snploc, data.frame(individual = don, condition = 1), normalization_approach = "none",
              permutation_approach = "none", cisdist = 1e5, covariates = d$X, local_ancestry = lapply(d$la[c("dosage", "hapcount")], rev))
        r = as.data.table(r)[key, on = c(gene = "gene", cis_snp = "snp")]; B = as.matrix(r[, paste0("beta_anc", 1:k - 1), with = FALSE])
        eq[["rev"]] = data.table(scenario = sc, covariates = cv, quantity = "beta, ancestry order reversed", n_snps = nrow(key), n_values = sum(!is.na(B)), na_mismatch = sum(is.na(B) != is.na(S$b)), max_abs_diff = mx(B, S$b), note = "suez against suez: another reference ancestry")
      }
    }
  }
  save(rbindlist(eq), "equality"); save(rbindlist(cl), "classes"); save(rbindlist(jt), "joint")
}

if ("repeated" %in% part) {
  cal = pow = cov = int = list()
  meth = c(suez = "suez__all_cov", "tractor, all samples" = "tractor_lm__all_cov", "tractor, donor means" = "tractor_lm__mean_cov")
  for (sc in c("LA2_rep2", "LA2_rep4", "LA2_unbal", "LA3_rep2")) {
    d = load(sc); k = length(d$la$dosage); an = paste0("anc", 1:k - 1); ra = rule(d); nd = uniqueN(d$s$donor); two = max(d$s$condition) > 0
    pr = data.table(snp = rownames(ra$present), anc = rep(an, each = nrow(ra$present)), ok = as.vector(ra$present & ra$tested))
    # the official script on the first 50 genes equals tractor_lm
    for (m in c("all", "mean")) { o = out_of(sc, sprintf("tractor__%s_cov", m)); q = out_of(sc, sprintf("tractor_lm__%s_cov", m))[o, on = c("gene", "snp", "anc")]
      int[[paste(sc, m)]] = data.table(scenario = sc, comparison = paste0("tractor_lm against the official run_tractor.R, design ", m, ", first ", uniqueN(o$gene), " genes"), n = sum(is.finite(o$p)), max_dlog10p = mx(lp(q$p), lp(q$i.p)),
        median_dlog10p = median(abs(lp(q$p) - lp(q$i.p)), na.rm = TRUE), na_mismatch = sum(is.na(q$p) != is.na(q$i.p))) }
    for (m in names(meth)) {
      x = out_of(sc, meth[m]); x = d$truth[, !"snp"][x, on = "gene"]; x[, causal := snp %in% d$truth$snp]; x = pr[x, on = c("snp", "anc")]
      x = x[ok == TRUE]                          # the same SNP x ancestry pairs for every method
      st = list(); for (b in an) st[[paste0("p_", b)]] = x[anc == b, .(gene, type, p)]
      st[["min over ancestries"]] = x[, .(p = min(p, na.rm = TRUE), type = type[1], np = sum(!is.na(p))), by = gene]
      if (m == "suez") { u = unique(x, by = c("gene", "snp")); st$p_geno = u[, .(gene, type, p = p_joint)]; drp = rowSums(ra$present) < k
        st$`p_het, all ancestries kept` = u[!drp[snp], .(gene, type, p = p_het)]; st$`p_het, an ancestry left out` = u[drp[snp] & df > 1, .(gene, type, p = p_het)]
        if (two) { st$p_interact = u[, .(gene, type, p = p_int_joint)]; for (b in an) st[[paste0("p_interact_", b)]] = x[anc == b, .(gene, type, p = p_int)] } }
      for (t in names(st)) {
        z = st[[t]][!is.na(p) & is.finite(p)]; n0 = z[type == "null"]; if (!nrow(n0)) next
        gm = if (is.null(z$np)) z[, .(p = min(p), np = .N, type = type[1]), by = gene] else z
        if (is.null(z$np)) { pg = n0[, .(a = mean(p < 0.05)), by = gene]$a
          cal[[paste(sc, m, t)]] = data.table(scenario = sc, method = m, test = t, null_genes = uniqueN(n0$gene), null_tests = nrow(n0), lambda = lam(n0$p), fpr_0.05 = mean(n0$p < 0.05), fpr_0.05_se = sd(pg) / sqrt(length(pg)),
            fpr_0.001 = mean(n0$p < 0.001), gene_fpr_bonf_0.05 = gm[type == "null", mean(p * np < 0.05)], min_p = min(n0$p)) }
        cut = quantile(gm[type == "null"]$p * gm[type == "null"]$np, 0.05)
        pow[[paste(sc, m, t)]] = gm[type != "null", .(genes = .N, power_matched = mean(p * np <= cut), power_bonf_0.05 = mean(p * np < 0.05)), by = type][, `:=`(scenario = sc, method = m, test = t)]
      }
      cu = x[causal == TRUE & type != "resp_anc1"]; cu[, true := as.matrix(cu[, paste0("eff_", an), with = FALSE])[cbind(1:.N, match(anc, an))]]
      rdf = (if (m == "tractor, donor means") nd else nrow(d$s)) - 2 * k - k - 2   # not "df": suez results have such a column
      cov[[paste(sc, m)]] = cu[!is.na(beta), .(n = .N, bias = mean(beta - true), sd_error = sd(beta - true), mean_se = mean(se), coverage_95 = mean(abs(beta - true) < qt(0.975, rdf) * se)), by = .(anc, set = fifelse(true != 0, "true effect", "no effect"))][, `:=`(scenario = sc, method = m, effect = "eQTL")]
      if (two && m == "suez") { cu = x[causal == TRUE]; cu[, true := as.matrix(cu[, paste0("effint_", an), with = FALSE])[cbind(1:.N, match(anc, an))]]
        cov[[paste(sc, m, "int")]] = cu[!is.na(beta_int), .(n = .N, bias = mean(beta_int - true), sd_error = sd(beta_int - true), mean_se = mean(se_int), coverage_95 = mean(abs(beta_int - true) < qt(0.975, rdf) * se_int)), by = .(anc, set = fifelse(true != 0, "true effect", "no effect"))][, `:=`(scenario = sc, method = m, effect = "eQTL x condition")] }
    }
    if (two) {   # per-ancestry interaction, middle SNP of every gene for lm on differences, first 1,000 genes for lmer
      x = out_of(sc, "suez__all_cov"); w1 = d$s[condition == 0]; w2 = d$s[condition == 1]; both = intersect(w1$donor, w2$donor); s1 = w1[match(both, donor)]$sample; s2 = w2[match(both, donor)]$sample
      rr = rbindlist(lapply(seq_len(nrow(d$truth)), function(i) {
        s = d$truth$snp[i]; p = which(ra$present[s, ]); if (!ra$tested[s] || !length(p)) return(NULL); y = d$Y[d$truth$gene[i], ]
        h = sapply(d$la$hapcount, function(m) m[s, ])[, -k, drop = FALSE]; g = sapply(d$la$dosage, function(m) m[s, ])[, p, drop = FALSE]
        q = summary(lm(y[s2] - y[s1] ~ ., data.frame(unname(h[both, , drop = FALSE]), unname(g[both, , drop = FALSE]), check.names = TRUE) |> setNames(c(paste0("L", 1:(k - 1)), paste0("G", p)))))$coefficients
        o = data.table(gene = d$truth$gene[i], snp = s, type = d$truth$type[i], anc = an[p], p_diff = q[match(paste0("G", p), rownames(q)), 4], b_diff = q[match(paste0("G", p), rownames(q)), 1], p_lmer = NA_real_, b_lmer = NA_real_)
        if (i <= 1000) { D = data.frame(y = y, donor = d$s$donor, cond = d$s$condition, d$X, setNames(data.frame(h[d$s$donor, , drop = FALSE], g[d$s$donor, , drop = FALSE]), c(paste0("L", 1:(k - 1)), paste0("G", p))))
          t = c(paste0("L", 1:(k - 1)), paste0("G", p)); fo = as.formula(paste("y ~ cond * (", paste(t, collapse = "+"), ") +", paste(colnames(d$X), collapse = "+"), "+ (1 | donor)"))
          m = suppressMessages(suppressWarnings(summary(lmer(fo, D))$coefficients)); j = match(paste0("cond:G", p), rownames(m)); o[, `:=`(p_lmer = m[j, "Pr(>|t|)"], b_lmer = m[j, "Estimate"])] }
        o }))
      z = x[rr, on = c("gene", "snp", "anc")]
      for (r in c("p_diff", "p_lmer")) { v = z[is.finite(get(r)) & is.finite(p_int)]; b = v[[sub("p_", "b_", r)]]
        for (b1 in c("all", an)) { j = b1 == "all" | v$anc == b1; if (sum(j) < 20) next; nu = v[j & type == "null"]
          int[[paste(sc, r, b1)]] = data.table(scenario = sc, comparison = paste0("suez p_interact_<anc> against ", if (r == "p_diff") "lm on within-donor differences (complete pairs)" else "lmer, Satterthwaite"), anc = b1, n = sum(j),
            na_mismatch = z[(b1 == "all" | anc == b1) & (r == "p_diff" | match(gene, d$truth$gene) <= 1000), sum(is.na(get(r)) != is.na(p_int))], max_dlog10p = mx(lp(v$p_int[j]), lp(v[[r]][j])), median_dlog10p = median(abs(lp(v$p_int[j]) - lp(v[[r]][j]))),
            cor_log10p = cor(lp(v$p_int[j]), lp(v[[r]][j])), max_dbeta = mx(v$beta_int[j], b[j]), lambda_null_suez = lam(nu$p_int), lambda_null_ref = lam(nu[[r]]), fpr_0.05_suez = mean(nu$p_int < 0.05), fpr_0.05_ref = mean(nu[[r]] < 0.05)) } }
    }
    cat("done", sc, "\n")
  }
  ord = function(l) { x = rbindlist(l, fill = TRUE); setcolorder(x, intersect(c("scenario", "method", "test", "effect", "type"), names(x))); x }
  save(ord(cal), "calibration"); save(ord(pow), "power"); save(ord(cov), "coverage"); save(ord(int), "interaction")
}
