# ---- Mixed-model benchmark: SAIGE-QTL and CASTIE ---------------------------------
# Makes: SAIGE-QTL eQTL tests (p) and, with CASTIE (the authors' tool for context-dependent eQTLs), genotype x
#   condition tests (p_int) of one simulated scenario.
# Inputs:  data/<scenario>/ (simulate.R); tools/saigeqtl/saigeqtl.sif (docker wzhou88/saigeqtl, 0.3.6.1) and castie.sif
#   (docker yijia0802/castie, 0.2.5.9); plink 1.9 and singularity on the PATH.
# Outputs: <out> (gene, snp, beta, se, p, p_int); beta per ALT allele: log rate (cell, castie) or phenotype units (quant).
#   <out without .tsv.gz>.genes.tsv: per gene: step 1 status, tau_e, tau_g, variance ratio, ACAT gene p (step 3), seconds.
#   mode  cell   = SAIGE-QTL, Poisson mixed model on cells, donor random effect (C*)
#         castie = CASTIE, the same model + G x condition test (C2*)
#         quant  = SAIGE-QTL with --traitType=quantitative on the samples of expr.tsv.gz (G*); not a documented eQTL use
#   genes all (default) or subset (genes.tsv subset = 1)
# Options follow the SAIGE-QTL step 1-3 pages, the CASTIE tutorial and RajLabMSSM/SAIGEQTL-pipeline. Deviations:
#   1 no MAC filter in step 2 (documented: MAC >= 20), so that every tool tests the same SNPs;
#   2 step 1 fails in 0.3.6.1 without a donor-level covariate: scenarios without one get donor_cov, N(0,1) noise per donor;
#   3 the tools' own scripts are sourced in forks of one R session per core instead of one container start per step and gene
#     (about 5 s each). --check runs 5 genes both ways and compares.
#   A gene whose step 1 fails is run again with --tol=0.00001, as the SAIGE-QTL FAQ advises (status SUCCESS_retry).
# Not possible with 0.3.6.1: quant with one sample per donor (G1: step 1 stops, "index out of bounds") and 20 donors (G6_n20:
#   step 1 needs markers with MAC >= 20).
# How to run (on the server, from /path/to/suez_bench):
#   bash scripts/timed.sh C1 saigeqtl cell 2 Rscript scripts/run_saigeqtl.R C1 cell 2 out/C1/saigeqtl__cell.tsv.gz [subset]
#   Rscript scripts/run_saigeqtl.R --check C1 cell
# ---------------------------------------------------------------------------------
a = commandArgs(TRUE)
if (a[1] == "--worker") {              # inside the container: a[2] = job list (gene, step, script, output, arguments), a[3] = report, a[4] = image
  jobs = strsplit(readLines(a[2]), "\t"); unlockBinding("commandArgs", baseenv())
  suppressPackageStartupMessages(library(if (grepl("castie", a[4])) "CASTIE" else "SAIGEQTL", character.only = TRUE))
  quit = q = function(...) stop("quit")
  step = function(j) {                 # runs in a fork of this session: step 2 keeps its output file open in C++
    assign("commandArgs", function(trailingOnly = FALSE) j[-(1:5)], envir = baseenv())
    con = file(paste0(j[4], ".log"), "w"); sink(con); sink(con, type = "message"); set.seed(1)
    err = tryCatch({ source(j[3], local = new.env(parent = globalenv())); "" }, error = conditionMessage)
    while (sink.number() > 0) sink(); sink(type = "message"); close(con)
    if (j[2] %in% c("1", "1b")) {
      th = if (file.exists(j[4])) { e = new.env(); load(j[4], e); get(ls(e)[1], e)$theta } else c(NA, NA)
      st = grep("Convergence Status", tryCatch(readLines(sub("rda$", "status.txt", j[4])), error = function(e) "", warning = function(e) ""), value = TRUE)
      cat(sprintf("%s\t%s\t%g\t%g\n", j[1], if (length(st)) paste0(sub(".*: ", "", st), if (j[2] == "1b") "_retry") else if (file.exists(j[4])) "SUCCESS" else paste("FAILED", gsub("\\s+", " ", err)), th[1], th[2]), file = a[3], append = TRUE)
    }
    base::quit(save = "no")            # a normal exit, which writes the buffered C++ output; mcparallel's own exit does not
  }
  for (j in jobs) {
    if (j[2] == "1") { t0 = proc.time()[["elapsed"]]; unlink(j[4]) } else if (if (j[2] == "1b") file.exists(j[4]) else !file.exists(j[5])) next   # j[5]: file it needs
    dir.create(tempdir(), showWarnings = FALSE); suppressWarnings(parallel::mccollect(parallel::mcparallel(step(j), mc.set.seed = FALSE)))
    if (j[2] == "2") { unlink(j[5]); cat(sprintf("%s\tseconds\t%.2f\t%g\n", j[1], proc.time()[["elapsed"]] - t0, NA), file = a[3], append = TRUE) }
  }
  base::quit(save = "no")
}
suppressPackageStartupMessages(library(data.table)); setDTthreads(1)
check = a[1] == "--check"; if (check) a = a[-1]
sc = a[1]; mode = a[2]; cores = if (check) 1L else as.integer(a[3]); out = a[4]
stopifnot(mode %in% c("cell", "castie", "quant"), xor(mode == "quant", grepl("^C", sc)))
root = getwd(); d = function(f) file.path(root, "data", sc, f); W = file.path(root, "tmp_saigeqtl", paste(sc, mode, Sys.getpid(), sep = "_"))
dir.create(W, recursive = TRUE); w = function(...) file.path(W, paste0(...))
s = fread(d("samples.tsv")); genes = fread(d("genes.tsv")); snps = fread(d("snps.tsv"))
if (check) genes = genes[1:5] else if (length(a) > 4) { stopifnot(a[5] %in% c("all", "subset")); if (a[5] == "subset") genes = genes[subset == 1] }
Y = fread(d(if (mode == "quant") "expr.tsv.gz" else "counts.tsv.gz")); Y = Y[match(genes$gene, gene)]; stopifnot(identical(names(Y)[-1], s$sample))

## phenotype files (50 genes each), cis regions, step 1 markers: 3,000 LD-pruned SNPs with MAC >= 20
set.seed(1); donors = unique(s$donor); base = data.table(sample = s$sample, donor = s$donor)
dcov = grep("^cov_", names(s), value = TRUE)
if (length(dcov)) base = cbind(base, s[, ..dcov]) else { dcov = "donor_cov"; base[, donor_cov := rnorm(length(donors))[match(donor, donors)]] }
ccov = character(); for (k in setdiff(sort(unique(s$condition)), "c1")) { ccov = c(ccov, paste0("cond_", k)); base[, (paste0("cond_", k)) := as.integer(s$condition == k)] }
if (mode != "quant") base[, log_lib := log(s$libsize)]
part = (seq_len(nrow(genes)) - 1) %/% 50
for (i in unique(part)) { x = t(as.matrix(Y[part == i, -1])); colnames(x) = Y$gene[part == i]; fwrite(cbind(base, x), w("ph", i, ".tsv"), sep = "\t") }
stopifnot(abs(genes$end - genes$start) == 1000)
for (i in seq_len(nrow(genes))) cat(sprintf("%d\t%d\t%d\n", genes$chr[i], as.integer(genes$start[i] - 1e5), as.integer(genes$end[i] + 1e5)), file = w(genes$gene[i], ".reg"))
pl = function(...) stopifnot(system2("plink", c("--bfile", d("geno"), "--keep-allele-order", ...), stdout = FALSE, stderr = FALSE) == 0)
pl("--mac", 20, "--indep-pairwise", 50, 5, 0.2, "--out", w("pr")); pr = readLines(w("pr.prune.in"))
writeLines(sample(pr, min(3000, length(pr))), w("keep")); pl("--extract", w("keep"), "--make-bed", "--out", w("s1"))
for (i in unique(part)) { writeLines(snps[gene %in% genes$gene[part == i], snp], w("keep")); pl("--extract", w("keep"), "--make-bed", "--out", w("geno", i)) }   # step 2 reads only the SNPs of 50 genes

## jobs
castie = mode == "castie"; sif = file.path(root, "tools/saigeqtl", if (castie) "castie.sif" else "saigeqtl.sif"); X = "/app/extdata/"
covs = paste(c(dcov, ccov), collapse = ",")
jobs = lapply(seq_len(nrow(genes)), function(i) { g = genes$gene[i]; rda = w(g, ".rda"); as = w(g, ".txt")
  s1 = c("--useSparseGRMtoFitNULL=FALSE", "--useGRMtoFitNULL=FALSE", paste0("--phenoFile=", w("ph", part[i], ".tsv")), paste0("--phenoCol=", g),
         paste0("--covarColList=", covs), paste0("--sampleCovarColList=", paste(dcov, collapse = ",")), "--sampleIDColinphenoFile=donor",
         paste0("--traitType=", if (mode == "quant") "quantitative" else "count"), if (mode != "quant") "--offsetCol=log_lib",
         if (castie) paste0("--dynamicCovarColList=", paste(ccov, collapse = ",")), paste0("--outputPrefix=", w(g)),
         "--skipVarianceRatioEstimation=FALSE", "--isRemoveZerosinPheno=FALSE", "--isCovariateOffset=FALSE", "--isCovariateTransform=TRUE",
         "--skipModelFitting=FALSE", paste0("--tol=", if (castie) "0.00001" else "0.02"), paste0("--plinkFile=", w("s1")), "--IsOverwriteVarianceRatioFile=TRUE")
  s2 = c(paste0("--", c("bed", "bim", "fam"), "File=", w("geno", part[i], "."), c("bed", "bim", "fam")), paste0("--SAIGEOutputFile=", as), paste0("--chrom=", genes$chr[i]),
         "--minMAF=0", "--minMAC=0.5", "--LOCO=FALSE", paste0("--GMMATmodelFile=", rda), "--SPAcutoff=2", paste0("--varianceRatioFile=", w(g, ".varianceRatio.txt")),
         paste0("--rangestoIncludeFile=", w(g, ".reg")), "--markers_per_chunk=10000", if (castie) c("--pval_cutoff_for_gxe=1", "--output_format=txt"))
  s3 = c(paste0("--assocFile=", as), paste0("--geneName=", g), paste0("--genePval_outputFile=", w(g, ".acat")))
  rbind(c(g, 1, paste0(X, "step1_fitNULLGLMM_qtl.R"), rda, "-", paste(s1, collapse = "\t")),
        c(g, "1b", paste0(X, "step1_fitNULLGLMM_qtl.R"), rda, "-", paste(sub("--tol=.*", "--tol=0.00001", s1), collapse = "\t")),   # only if step 1 failed
        c(g, 2, paste0(X, "step2_tests_qtl.R"), as, rda, paste(s2, collapse = "\t")),
        if (!castie) c(g, 3, paste0(X, "step3_gene_pvalue_qtl.R"), w(g, ".acat"), as, paste(s3, collapse = "\t"))) })
box = paste("singularity exec --cleanenv --env TZ=UTC,OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1 -B", root, sif)   # without TZ, sessionInfo() in the tools starts 500 processes
file.copy(file.path(root, "scripts/run_saigeqtl.R"), w("worker.R"))
run = function(k) {
  writeLines(apply(do.call(rbind, jobs[seq(k, length(jobs), cores)]), 1, paste, collapse = "\t"), w("jobs", k))
  rs = if (castie) "Rscript" else "bash -c 'cd /app && exec pixi run --frozen Rscript \"$@\"' _"
  system(paste(box, rs, w("worker.R"), "--worker", w("jobs", k), w("report", k), basename(sif), ">", w("worker", k, ".log"), "2>&1"))
}
t0 = proc.time()[["elapsed"]]; rc = unlist(parallel::mclapply(seq_len(cores), run, mc.cores = cores)); if (any(rc != 0)) stop("worker failed, see ", W)
collect = function(ext) rbindlist(lapply(genes$gene, function(g) if (file.exists(w(g, ext))) cbind(gene = g, fread(w(g, ext)))), fill = TRUE)
r = collect(".txt"); if (!nrow(r)) stop("no results, see ", W)
i = match(paste(r$gene, r$MarkerID), paste(snps$gene, snps$snp))
stopifnot(!anyNA(i), r$Allele2 == snps$alt[i], abs(r$AF_Allele2 - snps$alt_freq[i]) < .001)          # effect allele = ALT
num = function(x) suppressWarnings(as.numeric(x))
r = r[, .(gene, snp = MarkerID, beta = num(BETA), se = num(SE), p = num(p.value), p_int = if (castie) num(pval_ge) else NA_real_)]

if (check) {                                                       # the same genes with one container start per step
  cli = rbindlist(lapply(jobs, function(j) { j = j[j[, 2] %in% 1:2, ]; unlink(j[, 4])
    for (k in 1:2) system(paste(box, basename(j[k, 3]), paste(shQuote(strsplit(j[k, 6], "\t")[[1]]), collapse = " "), "> /dev/null 2>&1"))
    x = fread(j[2, 4]); data.table(p = num(x$p.value), b = num(x$BETA)) }))
  cat("largest |log10 p| difference", max(abs(log10(cli$p) - log10(r$p))), " beta", max(abs(cli$b - r$beta)), "\n")
  stopifnot(max(abs(log10(cli$p) - log10(r$p))) < 1e-6); unlink(W, recursive = TRUE); cat("check ok\n"); quit(save = "no")
}
acat = function(p) { p = p[is.finite(p)]; .5 - atan(mean(tan((.5 - pmin(pmax(p, 1e-300), 1 - 1e-15)) * pi))) / pi }   # as step 3 (Cauchy combination)
rep = rbindlist(lapply(list.files(W, "^report", full.names = TRUE), fread, header = FALSE, sep = "\t", fill = TRUE))
fit = rep[V2 != "seconds", .(gene = V1, status = V2, tau_e = V3, tau_g = V4)][, .SD[.N], by = gene]   # .N: the retry, if any
fit = merge(fit, rep[V2 == "seconds", .(gene = V1, seconds = V3)], by = "gene", all.x = TRUE)
fit = merge(fit, r[, .(acat_p = acat(p), acat_p_int = if (castie) acat(p_int) else NA_real_), by = gene], by = "gene", all.x = TRUE)
vr = rbindlist(lapply(genes$gene, function(g) if (file.exists(w(g, ".varianceRatio.txt"))) fread(w(g, ".varianceRatio.txt"))[V2 == "null", .(gene = g, var_ratio = V1[.N])]))
fit = merge(fit, vr, by = "gene", all.x = TRUE)
if (!castie) { o = collect(".acat"); pc = tail(names(o), 1); cat("step 3 columns:", names(o), "\n"); fit[, step3_p := num(o[[grep("ACAT", names(o), value = TRUE)[1]]])[match(gene, o$gene)]] }
fwrite(fit, sub("\\.tsv\\.gz$", ".genes.tsv", out), sep = "\t", na = "NA", quote = FALSE); fwrite(r, out, sep = "\t", na = "NA", quote = FALSE)
cat(sprintf("steps 1-3: %.0f s, %d genes, %d with results, %d tests\n", proc.time()[["elapsed"]] - t0, nrow(genes), uniqueN(r$gene), nrow(r))); print(fit[, .N, by = status])
unlink(W, recursive = TRUE)
