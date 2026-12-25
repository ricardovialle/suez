#!/bin/bash
# ---- Mixed-model benchmark: Linux checks of suez --------------------------------
# Makes: tests of suez 0.6.0 on Linux/x86 (R 4.1.2, g++ 8.5, OpenBLAS), one stage each:
#   tests   every file of repo/tests with lib/cur, at 1 and at 8 BLAS threads (model_checks also as a copy with one guard, see below)
#   assert  the same with a -D_GLIBCXX_ASSERTIONS -Wall -Wextra build, with the Eigen assertions that src/Makevars turns off
#   asan    the same with an address + undefined-behaviour sanitizer build (gcc-toolset-12; run-time libraries from conda-forge)
#   check   R CMD build and R CMD check --no-manual
#   docs    README quick start and vignette against the printed (macOS) numbers and against a macOS run
#   par     identical results for 1-8 workers, suez.threads and BLAS threads
#   old     lib/cur against lib/ff302c3 on ordinary designs, standard and local-ancestry mode
#   learn   learn_covariance: seeds, repeated runs, BLAS threads
#   eigen34 results and step 2 time with RcppEigen's Eigen 3.4.0 (R's own include folder on the server holds an Eigen 3.3.90, which the compiler finds first)
#   eig     choice, accuracy and speed of the eigen solvers
# Inputs:  repo/, lib/cur, lib/ff302c3, data/ (simulate.R), build/Makevars (rebuild_suez.sh), tools/asan (stage asan),
#   build/linux/mac_*.rds (stage docs; made on the Mac by "ref" below).
# Outputs: out/linux_checks.txt (summary; a rerun stage replaces its own section), logs/linux/, build/linux/.
# How to run (on the server, in tmux, 2-3 h on a busy server; it stays on the cores of CORES, default 6,7):
#   bash /path/to/suez_bench/scripts/linux_checks.sh [stage ...]     # no stage = all
#   tools/asan: CONDA_REGISTER_ENVS=false mamba create --override-channels -c conda-forge --no-deps -p tools/asan libsanitizer=12
#   macOS reference: bash linux_checks.sh ref <suez source> <library with that build> <output dir>
# ---------------------------------------------------------------------------------
write_r() { cat > "$1" <<'R'
a = commandArgs(TRUE); mode = a[1]; lib = a[2]; out = a[3]; arg = a[-(1:3)]
if (mode != "cmp") {
  suppressPackageStartupMessages({ library(suez, lib.loc = lib); library(doMC); library(data.table) })
  stopifnot(startsWith(normalizePath(find.package("suez")), normalizePath(lib)))
  registerDoMC(2); setDTthreads(1)
}
blas = function(n) RhpcBLASctl::blas_set_num_threads(n)
say = function(...) cat(sprintf(...), "\n", sep = "")
# largest differences of two results (tables are matched by gene and SNP; p-values as -log10)
delta = function(x, y, what = "") {
  if (is.list(x) && !is.data.frame(x)) { for (n in names(x)) delta(x[[n]], y[[n]], paste0(what, "/", n)); return(invisible()) }
  if (identical(x, y)) return(say("  %s: identical", what))
  if (is.null(x) || is.null(y)) return(say("  %s: missing on one side", what))
  if (is.data.frame(x) && all(c("gene", "cis_snp") %in% names(x))) {
    kx = paste(x$gene, x$cis_snp); ky = paste(y$gene, y$cis_snp); k = intersect(kx, ky)
    say("  %s: %d and %d rows, %d in common; columns only on one side: %s", what, nrow(x), nrow(y), length(k),
        paste(c(setdiff(names(x), names(y)), setdiff(names(y), names(x))), collapse = " "))
    x = x[match(k, kx), ]; y = y[match(k, ky), ]
    for (n in setdiff(intersect(names(x), names(y)), c("gene", "cis_snp"))) {
      u = x[[n]]; v = y[[n]]; if (identical(u, v)) next
      lg = startsWith(n, "p_"); if (lg) { u = -log10(u); v = -log10(v) }
      d = abs(u - v); say("    %-18s max |diff| %.2g, rows > 1e-6: %d, NA on one side: %d", paste0(if (lg) "-log10 ", n), max(c(0, d), na.rm = TRUE), sum(d > 1e-6, na.rm = TRUE), sum(is.na(u) != is.na(v)))
    }
  } else if (is.numeric(x) && length(x) == length(y))
    say("  %s: max |diff| %.2g (largest value %.2g)", what, max(abs(x - y), na.rm = TRUE), max(abs(x), na.rm = TRUE))
  else say("  %s: different (%s)", what, paste(utils::head(all.equal(x, y), 2), collapse = "; "))
}
if (mode == "cmp") { x = readRDS(lib); y = readRDS(out); delta(x, y); quit() }

mat = function(f) { x = fread(f); m = as.matrix(x[, -1]); rownames(m) = x[[1]]; m }
load_sc = function(sc, ng) {
  d = function(f) file.path("data", sc, f)
  g = fread(d("genes.tsv"))[subset == 1]; set.seed(1); g = g[sort(sample(.N, min(.N, ng)))]
  s = as.data.frame(fread(d("samples.tsv"))); sn = fread(d("snps.tsv"))[gene %in% g$gene]
  L = list(Yall = mat(d("expr.tsv.gz")), G = mat(d("geno.tsv.gz"))[sn$snp, ], s = s,
    gl = data.frame(geneid = g$gene, chr = g$chr, left = g$start, right = g$end),
    sl = data.frame(snpid = sn$snp, chr = sn$chr, pos = sn$pos), anno = data.frame(individual = s$donor, condition = s$condition),
    kin = if (file.exists(d("kinship.tsv"))) mat(d("kinship.tsv")))
  L$Y = L$Yall[g$gene, ]; cv = grep("^cov_", names(s)); if (length(cv)) L$cov = as.matrix(s[cv]); if (!is.null(L$kin)) L$K = L$kin[s$donor, s$donor]; L
}
map = function(L, ..., anno = L$anno, norm = "none", boot = "boot") { set.seed(7)
  map_interaction_qtl(L$Y, L$G, L$gl, L$sl, anno, normalization_approach = norm, permutation_approach = boot, cisdist = 1e5, ...) }
load_la = function() {   # the vignette's admixed example, log2 CPM without edgeR
  f = function(x) file.path("repo/inst/extdata/admixed", x)
  la = read_tractor(f("cohort"), ancestry_names = c("AFR", "EUR")); s = read.delim(f("samples.tsv")); g = read.delim(f("genes.tsv"))
  n = as.matrix(read.delim(f("counts.tsv.gz"), row.names = 1, check.names = FALSE)); Z = scale(t(la$dosage$AFR + la$dosage$EUR))
  list(la = la, Y = log2(t(t(n + 0.5) / colSums(n)) * 1e6), anno = data.frame(individual = s$individual, condition = s$condition),
       gl = data.frame(geneid = g$gene_id, chr = g$chr, left = g$start, right = g$end),
       K = (tcrossprod(Z) / ncol(Z))[s$individual, s$individual], cov = cbind(AFR = (colMeans(la$hapcount$AFR) / 2)[s$individual])) }
map_la = function(A, ...) { set.seed(7)
  map_interaction_qtl(A$Y, NULL, A$gl, A$la$snploc, A$anno, local_ancestry = A$la, covariates = A$cov, cisdist = 1e5, ...) }

if (mode == "readme") {          # arg: README.md
  L = readLines(arg[1]); b = grep("^```", L); b = b[b > grep("^## Quick start", L)]; code = L[(b[1] + 1):(b[2] - 1)]
  dir.create(w <- tempfile()); old = setwd(w); txt = capture.output(for (e in parse(text = code)) { r = withVisible(eval(e, globalenv())); if (r$visible) print(r$value) }); setwd(old)
  saveRDS(list(s = step1$optimized_fit$par$s, s_factors = step1$optimized_fit$par$s_adjustable, cov = step1$cov_suez, res = res), out)
  writeLines(L[(b[3] + 1):(b[4] - 1)], paste0(out, ".doc")); writeLines(tail(txt, 4), paste0(out, ".run"))
}
if (mode == "vignette") {        # arg: suez.Rmd, [suez.html, [rds whose log2 CPM and learned covariances are used instead]]
  options(width = 75); if (!exists("normLibSizes", asNamespace("edgeR"))) normLibSizes = edgeR::calcNormFactors   # edgeR < 4
  ref = if (length(arg) > 2) readRDS(arg[3]); r = tempfile(); knitr::purl(arg[1], r, quiet = TRUE); pdf(NULL)
  run = function(e) { v = withVisible(eval(e, globalenv())); if (v$visible) print(v$value)
    n = if (is.call(e) && identical(e[[1]], as.name("=")) && is.name(e[[2]])) as.character(e[[2]]) else ""
    if (!is.null(ref) && n %in% c("logcpm", "logcpm_a")) assign(n, ref[[n]], globalenv())
    if (!is.null(ref) && n %in% c("step1", "step1_a")) { x = get(n, globalenv()); x$cov_suez = ref[[sub("step1", "cov", n)]]; assign(n, x, globalenv()) } }
  txt = capture.output(for (e in parse(r)) run(e))
  keep = c("logcpm", "logcpm_a", "res", "res_a", "eqtl", "reqtl"); o = mget(keep, globalenv())
  o$s = step1$optimized_fit$par$s; o$cov = step1$cov_suez; o$cov_a = step1_a$cov_suez; saveRDS(o, out)
  noise = function(x) x[!grepl("Checkpoint dir|Performing initial", x)]
  writeLines(noise(txt), paste0(out, ".run"))
  if (length(arg) > 1) { h = paste(readLines(arg[2], warn = FALSE), collapse = "\n"); p = regmatches(h, gregexpr("(?s)<pre[^>]*>.*?</pre>", h, perl = TRUE))[[1]]
    p = unlist(strsplit(gsub("<[^>]+>", "", p), "\n")); p = p[grepl("^#(&gt;|>)", p)]
    p = gsub("&quot;", "\"", gsub("&#39;", "'", gsub("&lt;", "<", gsub("&gt;", ">", p)))); writeLines(noise(sub("^#> ?", "", p)), paste0(out, ".doc")) }
}
if (mode == "designs") {         # the same calls with any build
  g1 = load_sc("G1", 60); g2 = load_sc("G2_icc60", 60); g3 = load_sc("G3", 40); g4 = load_sc("G4", 60); g5 = load_sc("G5", 60); g6 = load_sc("G6_n20", 200); A = load_la()
  o = list(); blas(1)
  o$G1 = map(g1); o$G2 = map(g2); o$G2_qq_maf = map(g2, norm = "qq", maf_threshold = 0.1); o$G2_permute = map(g2, boot = "permute")
  o$G3 = map(g3); o$G4_covariates = map(g4, covariates = g4$cov); o$G4_not_projected = map(g4, covariates = g4$cov, project_covariates = FALSE)
  o$G5_default = map(g5, covariates = g5$cov); o$G5_grm = map(g5, sample_kernel = g5$K, covariates = g5$cov)
  an = g4$anno; an$condition = as.numeric(factor(an$condition)); o$G4_numeric = map(g4, anno = an)
  an$condition = splines::ns(an$condition + g4$cov[, "cov_age"] / 100, df = 3); o$G4_spline = map(g4, anno = an)
  m = g2; set.seed(3); m$G[sample(length(m$G), length(m$G) * 0.03)] = NA; o$G2_missing_genotypes = map(m)
  o$G6_n20 = map(g6)
  k = g4$s$donor %in% unique(g4$s$donor)[1:30]; f = g4; f$Y = g4$Y[, k]; f$G = g4$G[, unique(g4$s$donor)[1:30]]   # few carriers, missing conditions
  o$G4_30_donors = map(f, anno = g4$anno[k, ])
  o$LA_default = map_la(A); o$LA_grm = map_la(A, sample_kernel = A$K); o$LA_grm_not_projected = map_la(A, sample_kernel = A$K, project_covariates = FALSE)
  set.seed(1); t = load_sc("G6_n40", 60); o$learned_cov_G6_n40 = learn_covariance(t$Yall, t$anno, P = 10)$cov_suez
  o$G6_n40_same_learned_kernel = map(t, sample_kernel = if (length(arg)) readRDS(arg[1])$learned_cov_G6_n40 else o$learned_cov_G6_n40)
  saveRDS(o, out)
}
if (mode == "speed") {
  registerDoMC(1); blas(1); g2 = load_sc("G2_icc60", 1200); g5 = load_sc("G5", 1200)
  cat(sprintf("%.1f", c(system.time(map(g2, boot = "none"))[[3]], system.time(map(g5, sample_kernel = g5$K, boot = "none"))[[3]])))
}
if (mode == "par") {
  g4 = load_sc("G4", 40); g5 = load_sc("G5", 40); A = load_la(); A$gl = A$gl[1:40, ]
  runs = list(default_boot = function() map(g4, covariates = g4$cov), grm_boot = function() map(g5, sample_kernel = g5$K, covariates = g5$cov),
              grm_permute = function() map(g5, sample_kernel = g5$K, boot = "permute"), local_ancestry_grm = function() map_la(A, sample_kernel = A$K))
  same = function(w, t, b, f, dopar = FALSE) { if (dopar) doParallel::registerDoParallel(w) else registerDoMC(w); options(suez.threads = t); blas(b); f() }
  for (n in names(runs)) { f = runs[[n]]; ref1 = NULL
    for (b in c(1, 2, 8)) { ref = same(1, 1, b, f); k = if (b == 1) c(1, 2, 4, 8) else c(1, 4); z = expand.grid(w = k, t = k)
      ok = sapply(seq_len(nrow(z)), function(i) identical(same(z$w[i], z$t[i], b, f), ref))
      say("%s: %s, %d BLAS thread(s): %d of %d combinations of workers and suez.threads identical (%d rows); doParallel backend identical: %s",
          if (all(ok)) "PASS" else "DIFF", n, b, sum(ok), nrow(z), nrow(ref), identical(same(4, 1, b, f, TRUE), ref))
      if (b == 1) ref1 = ref else { say("  %d BLAS threads against 1:", b); delta(ref, ref1, n) } } }
}
if (mode == "learn") {           # arg: scenarios
  res = list()
  for (sc in arg) { L = load_sc(sc, 40)
    fit = function(b, s, ...) { blas(b); set.seed(s); learn_covariance(L$Yall, L$anno, kinship_matrix = L$kin, P = 10, ...) }
    tm = system.time({ r = fit(1, 1) })[[3]]; k = function(x) x$cov_suez; m = max(abs(k(r)))
    say("%s (%d samples): return code %d, log-likelihood %.6f, about %.0f s", sc, nrow(L$anno), r$optimized_fit$return_code, r$optimized_fit$value, tm)
    say("  1 BLAS thread: set.seed(2) identical %s; seed = 99 identical %s", identical(k(fit(1, 2)), k(r)), identical(k(fit(1, 1, seed = 99)), k(r)))
    step2 = function(x) { blas(1); map(L, sample_kernel = k(x), covariates = L$cov, boot = "none") }
    vs = function(x, y) { p = step2(x); q = step2(y); d = function(n) max(abs(log10(q[[n]] / p[[n]])))
      sprintf("log-likelihood %+.2g, max |diff| of cov_suez %.2g (largest value %.2g), -log10 p eQTL %.2g, interaction %.2g",
              y$optimized_fit$value - x$optimized_fit$value, max(abs(k(y) - k(x))), m, d("p_geno"), d("p_interact")) }
    res[[sc]] = list(cov = k(r), p = step2(r))
    for (b in c(2, 4, 8)) { x = fit(b, 1); say("  %d BLAS threads: repeated run identical %s; vs 1 thread: %s", b, identical(k(fit(b, 1)), k(x)), vs(r, x)) }
    tight = function(b) fit(b, 1, tol_rel_obj = 100, tol_rel_grad = 1e5, iter = 20000)   # rstan's defaults: 1e4, 1e7, 2000
    tm = system.time({ x = tight(1) })[[3]]; y = tight(8)
    say("  stricter stopping rule (tol_rel_obj 100, tol_rel_grad 1e5), return codes %d and %d, about %.0f s: 8 vs 1 BLAS threads: %s", x$optimized_fit$return_code, y$optimized_fit$return_code, tm, vs(x, y))
    say("  stricter vs default rule, 1 BLAS thread: %s", vs(r, x)) }
  saveRDS(res, out)
}
if (mode == "eig") {
  say("eigen_solver(): %s; LAPACK %s", suez:::eigen_solver(), La_library())
  for (n in c(400, 1000, 2000)) { set.seed(n); Z = scale(matrix(rbinom(n / 2 * 3000, 2, 0.3), n / 2)); i = rep(1:(n / 2), 2); K = (tcrossprod(Z) / 3000)[i, i] + 0.3 * outer(i, i, "==")
    v = NULL
    for (s in c("eigen", "lapack")) for (b in if (s == "eigen") 1 else 1:2) { options(suez.eigen_solver = s); blas(b)
      t = system.time(e <- suez:::kernel_contrast_eigen(K))[[3]]; C = diag(n) - 1 / n; if (is.null(v)) v = e$values
      say("  n = %d, %s, %d BLAS thread(s): %.2f s, max |U L U' - K| %.1e, max |U'U - I| %.1e, max |eigenvalue - Eigen's| %.1e", n, s, b, t,
          max(abs(tcrossprod(e$vectors * rep(e$values, each = n), e$vectors) - C %*% K %*% C)), max(abs(crossprod(e$vectors) - diag(n - 1))), max(abs(e$values - v))) } }
  L = load_sc("G5", 60); blas(1); r = lapply(c("eigen", "lapack"), function(s) { options(suez.eigen_solver = s); map(L, sample_kernel = L$K, covariates = L$cov) })
  say("G5 with the GRM (400 samples), Eigen against LAPACK:"); delta(r[[1]], r[[2]], "G5_grm")
}
R
}

if [ "$1" = ref ]; then   # macOS reference
  mkdir -p "$4"; write_r "$4/checks.R"; Rscript "$4/checks.R" readme "$3" "$4/mac_readme.rds" "$2/README.md" && Rscript "$4/checks.R" vignette "$3" "$4/mac_vignette.rds" "$2/vignettes/suez.Rmd"; exit
fi
B=/path/to/suez_bench; cd $B || exit 1
[ -n "$PINNED" ] || PINNED=1 exec taskset -c ${CORES:-6,7} bash "$0" "$@"
W=$B/build/linux; LG=$B/logs/linux; SUM=$B/out/linux_checks.txt; mkdir -p $W/lib $LG $W/sections
write_r $W/checks.R; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MAKEFLAGS=-j2
FLAGS='-Wno-ignored-attributes -Wno-deprecated-declarations'
chk() { Rscript $W/checks.R "$@"; }
build() {   # build <label>: repo/ with $W/Makevars.<label> (lines on stdin)
  cat > $W/Makevars.$1; mkdir -p $W/lib/$1; rm -rf $W/src_$1; rsync -a --exclude='*.o' --exclude='*.so' --exclude=.git --exclude=/bench repo/ $W/src_$1/
  (cd $W && R_MAKEVARS_USER=$W/Makevars.$1 R CMD INSTALL --no-lock --no-docs --no-test-load --library=$W/lib/$1 src_$1) > $LG/install_$1.log 2>&1 && echo "build $1: ok" || { echo "build $1: FAILED"; tail -5 $LG/install_$1.log; }
  echo "  compiler warnings from lmm.cpp / init.cpp: $(grep -E '^(lmm|init)\.cpp:.*warning:' $LG/install_$1.log | sort -u | tee $LG/warnings_$1.txt | wc -l)"
}
run_tests() {   # run_tests <label> <library> [NAME=value ...]
  local l=$1 lib=$2 t n f st; shift 2
  for t in repo/tests/*.R build/linux/model_checks_guarded.R; do n=$(basename $t .R); f=$LG/test_${l}_$n.log; d=$(mktemp -d $W/t.XXXX)
    (cd $d && env R_LIBS=$lib "$@" Rscript -e "stopifnot(startsWith(find.package('suez'), '$lib'))" -e "source('$B/$t')") > $f 2>&1; st=$?; rm -rf $d
    echo "$l $n: exit $st, $(grep -c '^PASS' $f) PASS, $(grep -c '^FAIL' $f) FAIL, $(grep -cE 'runtime error|ERROR: AddressSanitizer|Assertion.*failed' $f) sanitizer/assertion reports"; done
}
# model_checks.R stops at its own reference gls_ref(), which evaluates h = 1 with eigenvalues that are exactly 0 (weights 1 / 0);
# the copy skips that point, so that the remaining checks run too
sed 's|fit = function(h) { W = 1 / (h \* lam + 1 - h); A|fit = function(h) { W = 1 / (h * lam + 1 - h); if (any(!is.finite(W))) return(list(l = -Inf)); A|' repo/tests/model_checks.R > $W/model_checks_guarded.R
[ "$(diff repo/tests/model_checks.R $W/model_checks_guarded.R | grep -c '^>')" = 1 ] || { echo "guard not applied"; exit 1; }
stage_tests() { run_tests blas1 $B/lib/cur; run_tests blas8 $B/lib/cur OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8; }
stage_assert() {
  echo "CXX17FLAGS = -g -O2 -Wall -Wextra -Wno-unused-parameter -D_GLIBCXX_ASSERTIONS -UEIGEN_NO_DEBUG -UNDEBUG $FLAGS" | build assert; run_tests assert $W/lib/assert; }
stage_asan() {
  local S=$B/tools/asan/lib
  printf '%s\n' "CXX17 = /opt/rh/gcc-toolset-12/root/usr/bin/g++" "CXX17FLAGS = -g -O1 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-sanitize=vptr -D_GLIBCXX_ASSERTIONS $FLAGS" \
    "LDFLAGS = -L$S -Wl,-rpath,$S -L/opt/R/4.1.2/lib/R/lib" | LD_LIBRARY_PATH=$S build asan
  run_tests asan $W/lib/asan LD_PRELOAD="$S/libasan.so $S/libubsan.so /usr/lib64/libstdc++.so.6" ASAN_OPTIONS=detect_leaks=0:detect_odr_violation=0 UBSAN_OPTIONS=print_stacktrace=1; }
stage_check() {
  export R_MAKEVARS_USER=$B/build/Makevars _R_CHECK_CRAN_INCOMING_=FALSE; rm -rf $W/check; mkdir -p $W/check
  rsync -a --exclude='*.o' --exclude='*.so' --exclude=/bench repo/ $W/check/suez/; cd $W/check
  R CMD build suez > $LG/build_vignette.log 2>&1 && echo "R CMD build: ok" || { echo "R CMD build: FAILED"; grep -iE -A3 'error|could not' $LG/build_vignette.log | head -8; }
  [ -f suez_0.6.0.tar.gz ] || { R CMD build --no-build-vignettes suez > $LG/build.log 2>&1 && echo "R CMD build --no-build-vignettes: ok"; }
  R CMD check --no-manual suez_0.6.0.tar.gz > $LG/check.log 2>&1; echo "R CMD check --no-manual: exit $?"; grep -E '(WARNING|NOTE|ERROR)$|^Status' $LG/check.log
  # the same with the two causes of the errors removed from the copy: the guard above, and edgeR's old name of normLibSizes
  cp $W/model_checks_guarded.R suez/tests/model_checks.R; sed -i 's/normLibSizes(/calcNormFactors(/g' suez/vignettes/suez.Rmd; rm -f suez_0.6.0.tar.gz
  R CMD build suez > $LG/build_fixed.log 2>&1; echo "copy with both fixes: R CMD build exit $?"
  R CMD check --no-manual suez_0.6.0.tar.gz > $LG/check_fixed.log 2>&1; echo "copy with both fixes: R CMD check --no-manual exit $?"; grep -E '(WARNING|NOTE|ERROR)$|^Status' $LG/check_fixed.log
  cd $B; unset R_MAKEVARS_USER; }
stage_docs() {
  chk readme lib/cur $W/lin_readme.rds repo/README.md; echo "README quick start, printed table: $(diff $W/lin_readme.rds.doc $W/lin_readme.rds.run > $LG/readme.diff && echo identical || { echo different; cat $LG/readme.diff; })"
  chk vignette lib/cur $W/lin_vignette.rds repo/vignettes/suez.Rmd repo/doc/suez.html > $LG/vignette.log 2>&1 || tail -5 $LG/vignette.log
  echo "vignette, printed output (this edgeR: $(Rscript -e 'cat(as.character(packageVersion("edgeR")))')):"; diff -b $W/lin_vignette.rds.doc $W/lin_vignette.rds.run && echo "  identical"
  [ -f $W/mac_vignette.rds ] || { echo "no macOS reference"; return; }
  chk vignette lib/cur $W/lin_vignette_mac1.rds repo/vignettes/suez.Rmd repo/doc/suez.html $W/mac_vignette.rds >> $LG/vignette.log 2>&1
  echo "vignette, printed output with the learned covariances of the macOS run (step 2 only):"; diff -b $W/lin_vignette_mac1.rds.doc $W/lin_vignette_mac1.rds.run && echo "  identical"
  echo "full precision against the macOS run, README:"; chk cmp $W/lin_readme.rds $W/mac_readme.rds
  echo "vignette:"; chk cmp $W/lin_vignette.rds $W/mac_vignette.rds
  echo "vignette with the learned covariances of the macOS run (step 2 only):"; chk cmp $W/lin_vignette_mac1.rds $W/mac_vignette.rds; }
stage_par() { chk par lib/cur -; }
stage_old() { chk designs lib/ff302c3 $W/des_old.rds; chk designs lib/cur $W/des_cur.rds $W/des_old.rds; chk cmp $W/des_cur.rds $W/des_old.rds; }
stage_learn() { chk learn lib/cur $W/learn1.rds G6_n40 G7 G5 G2_icc60; chk learn lib/cur $W/learn2.rds G6_n40 G7 > /dev/null
  Rscript -e "a = readRDS('$W/learn1.rds'); b = readRDS('$W/learn2.rds'); cat('second R process, 1 BLAS thread, identical:', identical(a[names(b)], b), '\n')"; }
stage_eigen34() {
  local E=$(Rscript -e 'cat(system.file("include", package = "RcppEigen"))')
  for d in $(R RHOME)/include $E; do echo "$d: Eigen $(grep -hoP 'define EIGEN_(WORLD|MAJOR|MINOR)_VERSION \K[0-9]+' $d/Eigen/src/Core/util/Macros.h | paste -sd.)"; done
  printf '%s\n' "CXX17 = g++ -I$E" "CXX17FLAGS = -g -O2 $FLAGS" | build eigen34
  chk designs $W/lib/eigen34 $W/des_e34.rds $W/des_old.rds; chk cmp $W/des_e34.rds $W/des_cur.rds
  for i in 1 2; do for l in lib/cur $W/lib/eigen34; do echo "$l, seconds for the subset genes of G2_icc60 without and with the GRM of G5 (1 core): $(chk speed $l - | tail -1)"; done; done; }
stage_eig() { chk eig lib/cur -; }
ALL="tests assert asan check docs par old eigen34 learn eig"
for s in ${@:-$ALL}; do
  { echo "== $s ($(date '+%F %H:%M'))"; stage_$s 2>&1 | grep --line-buffered -vE '^(Checkpoint dir|Performing initial)'; } > $W/sections/$s.txt
  { echo "suez $(Rscript -e 'cat(as.character(packageVersion("suez", lib.loc="lib/cur")))'), $(R --version | head -1), $(g++ --version | head -1), $(Rscript -e 'cat(La_library())')"
    for x in $ALL; do cat $W/sections/$x.txt 2>/dev/null; done; } > $SUM
done
