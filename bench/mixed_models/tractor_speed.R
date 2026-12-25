# ---- Mixed-model benchmark: Tractor's best case ------------------------------------
# Makes: seconds for one phenotype x all 10,000 SNPs of LA2_one and LA3_one, suez against run_tractor.R, both reading the
#   same Tractor files on one core. run_la.R calls run_tractor.R once per gene, as cis-eQTL mapping needs; here Tractor
#   starts once, as it was designed to. The two results are compared where both tools fit the same model.
# Inputs:  data/{LA2_one,LA3_one}/ (simulate_la.R); lib/fix; tools/Tractor/scripts/run_tractor.R.
# Outputs: console, one line per scenario (run_timings.sh saves it in logs/timings/).
# How to run (on the server, from /path/to/suez_bench):
#   OMP_NUM_THREADS=1 Rscript scripts/tractor_speed.R
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages({ library(data.table); library(suez, lib.loc = "lib/fix") }); setDTthreads(1); options(readr.num_threads = 1); foreach::registerDoSEQ()
now = function(e) system.time(e)[["elapsed"]]
for (sc in c("LA2_one", "LA3_one")) {
  f = function(x) file.path("data", sc, x); s = fread(f("samples.tsv")); y = unlist(fread(f("expr.tsv.gz"))[1, -1]); w = tempfile(); dir.create(w)
  X = as.matrix(s[, grep("^cov_", names(s)), with = FALSE]); ph = file.path(w, "ph.tsv"); o = file.path(w, "out.tsv")
  fwrite(data.table(IID = s$donor, y = y, X), ph, sep = "\t")
  tt = now(system2("Rscript", c("tools/Tractor/scripts/run_tractor.R", "--hapdose", f("la"), "--phenofile", ph, "--method linear --nthreads 1 --covarcollist",
                                paste(colnames(X), collapse = ","), "--output", o), stdout = FALSE, stderr = FALSE))
  tr = now(la <- read_tractor(f("la"))); la$snploc$chr = "1"; la$snploc$pos = seq_len(nrow(la$snploc))      # every SNP in one window
  ts = now(r <- map_interaction_qtl(matrix(y, 1, dimnames = list("g", s$sample)), NULL, data.frame(geneid = "g", chr = "1", left = 5000, right = 5001), la$snploc,
           data.frame(individual = s$donor, condition = 1), normalization_approach = "none", permutation_approach = "none", cisdist = 1e6, covariates = X, local_ancestry = la))
  z = fread(o); z = z[match(r$cis_snp, ID)]; same = rowSums(is.na(as.matrix(r[, grep("^beta_anc", names(r))]))) == 0
  stopifnot(max(abs(log10(r$p_anc0 / z$pval_anc0))[same]) < 1e-6)
  cat(sprintf("%s tractor_s %.1f suez_read_s %.1f suez_test_s %.1f suez_snps %d same_model %d\n", sc, tt, tr, ts, nrow(r), sum(same)))
}
