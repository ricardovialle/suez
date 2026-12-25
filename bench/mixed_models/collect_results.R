# ---- Mixed-model benchmark: result tables -----------------------------------------
# Makes: the tables the report is written from.
#   metrics.tsv    calibration, power, bias of every tool and mode (all G and C scenarios; see metrics.R)
#   agreement.tsv  pair-by-pair comparison of every mode with the suez mode that is closest to it (column `against`)
#   suez_before_after_fix.tsv  suez before (lib/cur) and after commit 65bb05f (lib/fix), G, C and LA scenarios
#   timings.tsv    median, minimum and maximum of the repetitions of run_timings.sh
# Inputs:  out/metrics/<scenario>.tsv (metrics.R), out/<scenario>/*.tsv.gz, out_suez_before_fix/ (the runs of the previous
#   build), out/timings_raw.tsv, logs/timings/ (run_timings.sh). A part whose input is missing stops with an error.
# Outputs: results/{metrics,agreement,suez_before_after_fix,timings}.tsv
# How to run (on the server, from /path/to/suez_bench):
#   Rscript scripts/collect_results.R [metrics agreement fix timings]      no argument = all
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table)); setDTthreads(4)
part = commandArgs(TRUE); if (!length(part)) part = c("metrics", "agreement", "fix", "timings")
sc = c("G1", "G2_icc0", "G2_icc30", "G2_icc60", "G2_icc90", "G3", "G3_hetvar", "G4", "G5", "G6_n20", "G6_n40", "G7", "C1", "C2", "C2_dxc")
save = function(x, f) { fwrite(x, sprintf("results/%s.tsv", f), sep = "\t", na = "NA", quote = FALSE); cat(f, nrow(x), "lines\n") }
sig = function(x) signif(x, 5)
read = function(f) { r = fread(f, colClasses = list(character = c("gene", "snp"))); for (k in intersect(c("beta", "se", "p", "p_int"), names(r))) set(r, j = k, value = as.numeric(r[[k]])); r }
dlp = function(a, b) { d = abs(log10(a) - log10(b)); d[is.finite(d)] }

if ("metrics" %in% part) {
  m = rbindlist(lapply(sc, function(s) fread(sprintf("out/metrics/%s.tsv", s)))); m[, c("value", "lo", "hi") := lapply(.SD, sig), .SDcols = c("value", "lo", "hi")]
  save(m[!grepl("_time_c", mode)], "metrics")
}

if ("agreement" %in% part) {
  one = function(s) {
    f = list.files(file.path("out", s), "__.*\\.tsv\\.gz$"); f = f[!grepl("_time_c", f)]; id = sub("\\.tsv\\.gz$", "", f)
    ref = function(m) {                                       # the suez mode with the same kernel, covariates and data
      if (grepl("^C", s)) return(if (grepl("pb|exact", m)) "pb" else if (grepl("^saigeqtl", m)) c("cell", "pb") else "cell")
      k = if (grepl("learned", m)) "learned" else if (grepl("grm|gk|loco", m) || grepl("mmqtl__(native|public)", m) && !grepl("direct", m)) "grm" else if (grepl("epc|_pc|peer", m)) "default_epc" else "default"
      if (file.exists(sprintf("out/%s/suez__%s.tsv.gz", s, k))) k else "default" }
    sz = lapply(setNames(nm = sub("suez__", "", grep("^suez__", id, value = TRUE))), function(m) read(sprintf("out/%s/suez__%s.tsv.gz", s, m)))
    rbindlist(lapply(id, function(i) { x = read(sprintf("out/%s/%s.tsv.gz", s, i)); rbindlist(lapply(setdiff(ref(i), sub("suez__", "", i)), function(k) {
      z = merge(x, sz[[k]], by = c("gene", "snp"), suffixes = c("", ".z")); same_scale = !(grepl("^C", s) && grepl("saigeqtl|glmer", i))
      rbindlist(lapply(c(eqtl = "p", int = "p_int"), function(p) { a = z[[p]]; b = z[[paste0(p, ".z")]]; ok = which(!is.na(a) & !is.na(b)); if (length(ok) < 50) return(NULL)
        la = -log10(pmax(a[ok], 1e-300)); lb = -log10(pmax(b[ok], 1e-300)); d = abs(la - lb); e = p == "p" && same_scale
        data.table(scenario = s, tool = sub("__.*", "", i), mode = sub(".*__", "", i), against = k, n = length(ok), r = sig(cor(la, lb)), slope = sig(sum(la * lb) / sum(lb^2)),
                   median_diff = sig(median(d)), q99_diff = sig(unname(quantile(d, .99))), max_diff = sig(max(d)), both_0.001 = sum(la > 3 & lb > 3), tool_only_0.001 = sum(la > 3 & lb <= 3), suez_only_0.001 = sum(la <= 3 & lb > 3),
                   max_beta_diff = if (e) sig(max(abs(z$beta - z$beta.z)[ok], na.rm = TRUE)) else NA_real_, sign_agree = if (p == "p") sig(mean((sign(z$beta) == sign(z$beta.z))[ok], na.rm = TRUE)) else NA_real_,
                   median_se_ratio = if (e) sig(median((z$se / z$se.z)[ok], na.rm = TRUE)) else NA_real_)
      }), idcol = "test") })) }))
  }
  save(rbindlist(parallel::mclapply(sc, one, mc.cores = 4)), "agreement")
}

if ("fix" %in% part) {
  save(rbindlist(lapply(grep("/T1/", Sys.glob("out_suez_before_fix/*/suez__*.tsv.gz"), invert = TRUE, value = TRUE), function(f) {
    a = read(f); b = read(sub("out_suez_before_fix", "out", f)); stopifnot(identical(a[, .(gene, snp)], b[, .(gene, snp)]))
    s = basename(dirname(f)); m = sub("suez__(.*)\\.tsv\\.gz", "\\1", basename(f)); la = "anc" %in% names(a); if (la) stopifnot(identical(a$anc, b$anc))
    M = if (!la) lapply(c("out_suez_before_fix/metrics/", "out/metrics/"), function(d) fread(paste0(d, s, ".tsv"))[tool == "suez" & mode == m & set == "all"])
    rbindlist(lapply(intersect(c("beta", "p", "p_int", "p_joint", "p_het", "p_int_joint"), names(a)), function(k) { x = a[[k]]; y = b[[k]]; if (all(is.na(x))) return(NULL)
      d = if (k == "beta") abs(x - y) else dlp(x, y); g = function(i, me, ty = "null") { v = M[[i]][metric == me & type %in% ty & test == if (k == "p") "eqtl" else "int", value]; if (length(v)) mean(v) else NA_real_ }
      has = !la && k %in% c("p", "p_int"); causal = c("shared", "response", "specific", "hetero")
      data.table(scenario = s, mode = m, column = k, n = length(d), n_changed = sum(d > 1e-6, na.rm = TRUE), max_diff = sig(max(d, na.rm = TRUE)), na_before = sum(is.na(x)), na_after = sum(is.na(y)),
                 p_equal_1_before = if (k != "beta") sum(x == 1, na.rm = TRUE), p_equal_1_after = if (k != "beta") sum(y == 1, na.rm = TRUE), lambda_before = if (has) g(1, "lambda"), lambda_after = if (has) g(2, "lambda"),
                 gene_fpr_before = if (has) g(1, "gene_fpr"), gene_fpr_after = if (has) g(2, "gene_fpr"),
                 power_before = if (has) g(1, "power_matched", causal), power_after = if (has) g(2, "power_matched", causal)) }), fill = TRUE)
  }), fill = TRUE), "suez_before_after_fix")
}

if ("timings" %in% part) {
  r = fread("out/timings_raw.tsv"); stopifnot(file.exists(r$log))
  num = function(l, k) { x = regmatches(l, regexpr(paste0("(?<=", k, " )[0-9.]+"), l, perl = TRUE)); if (length(x)) sum(as.numeric(x)) else NA_real_ }
  r = cbind(r, rbindlist(lapply(r$log, function(f) { l = readLines(f, warn = FALSE); v = function(k) num(l, k)
    a = c(v("step2_s"), v("genes_s"), v("mmqtl_s"), v("qtltools_s"), v("run_s"), v("fit_s"), v("test_s"), v("steps 1-3:")); g = a[!is.na(a)][1]     # time that grows with the genes
    data.table(genes_s = g, compute_s = g + sum(v("kernel_s"), v("step1_s"), na.rm = TRUE), step1_s = v("step1_s")) })))
  size = function(s) nrow(fread(file.path("data", s, "genes.tsv"))); full = sub("_g[0-9]+$", "", r$scenario)
  r[, `:=`(data = full, genes = vapply(scenario, size, 1L), genes_full = vapply(full, size, 1L))]
  r[tool == "tractor", genes := as.integer(fifelse(cores == 1, 16, 40))]
  r[, wall_full_s := wall_s + genes_s * (genes_full / genes - 1)]                 # start-up and preparation once, tests in proportion to the genes
  o = r[, .(reps = .N, genes = genes[1], n_tests = n_tests[1], wall_s = median(wall_s), wall_min = min(wall_s), wall_max = max(wall_s), step1_s = median(step1_s), compute_s = median(compute_s),
            compute_s_per_1000_tests = sig(median(compute_s) / n_tests[1] * 1000), genes_full = genes_full[1], wall_full_s = sig(median(wall_full_s)), extrapolated = genes[1] < genes_full[1],
            peak_rss_mb = max(peak_rss_mb), others_cpu_max = max(others_cpu), status = paste(unique(status), collapse = ",")), by = .(data, tool, mode, cores)]
  save(o, "timings")
}
