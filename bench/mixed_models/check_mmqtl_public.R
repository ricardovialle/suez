# ---- Mixed-model benchmark: behaviour checks of the three mmQTL binaries --------
# Makes: tests of what MMQTL26_DAK, MMQTL26a (public pipeline) and the binary installed on the server do on the same input:
#   han / fixed / wide: does --Han, -A fixed or the correlation window (-B) change the output; pheno_order: phenotype
#   columns shuffled (matched by name?); grm_order: GRM rows and columns shuffled (matched by name? it has no names);
#   rename: the donors of the last condition get new names in the genotype and phenotype files (are shared donors found by
#   name or only through the correlation of z?); flip: A1 and A2 swapped in the .bim files (sign and allele of beta).
# Inputs:  data/<scenario>/ through run_mmqtl_public.R (extra = prep); tools/mmqtl/.
# Outputs: out/mmqtl_public_checks/<scenario>.tsv.gz: gene, Variant, bin, test and mmQTL's own columns;
#          <scenario>_cor.tsv: the between-condition correlation matrix that each run used;
#          <scenario>_summary.tsv: largest absolute difference of every column from the base run of the same binary, and of
#          the base run from the base run of dak.
# How to run (on the server, from /path/to/suez_bench): Rscript scripts/check_mmqtl_public.R G3 8     (scenario, genes)
# ---------------------------------------------------------------------------------
suppressPackageStartupMessages(library(data.table)); setDTthreads(1); Sys.setenv(OMP_NUM_THREADS = 1)
a = commandArgs(TRUE); sc = a[1]; ng = as.integer(a[2]); root = getwd(); od = file.path(root, "out/mmqtl_public_checks"); dir.create(od, FALSE)
p = system2("Rscript", c("scripts/run_mmqtl_public.R", sc, "dak native 1 x.tsv.gz subset,prep"), stdout = TRUE); n = length(p)
w = trimws(p[n - 1]); opt = strsplit(trimws(p[n]), " ")[[1]]; stopifnot(startsWith(w, file.path(root, "work/mmqtlpub_")), dir.exists(w)); setwd(w)
exe = c(dak = "public_3ea1ee0/scripts/MMQTL26_DAK", "26a" = "public_3ea1ee0/scripts/MMQTL26a", v1.5.0 = "MMQTL26")
tab = function(x, f, ...) fwrite(as.data.table(x), f, sep = "\t", quote = FALSE, ...)
anno = fread("anno"); anno = anno[V1 == V1[1]][round(seq(1, .N, length.out = ng))]; Z = readLines("Z1"); if (anno$V1[1] != 1) stop("chr 1 expected")
phe = readLines("P"); K = length(phe); set.seed(1)
for (k in 1:K) {
  y = fread(phe[k]); tab(y[, c(1, sample(2:ncol(y))), with = FALSE], paste0("ophe", k)); id = names(y)[-1]
  m = as.matrix(fread(paste0("grm", k))); i = sample(nrow(m)); tab(m[i, i], paste0("ogrm", k), col.names = FALSE)
  for (e in c("bed", "bim", "fam")) { file.copy(paste0(Z[k], ".", e), paste0("r", k, ".", e)); file.copy(paste0(Z[k], ".", e), paste0("f", k, ".", e)) }
  b = fread(paste0(Z[k], ".bim")); tab(b[, .(V1, V2, V3, V4, V6, V5)], paste0("f", k, ".bim"), col.names = FALSE)
  if (k == K) { f = fread(paste0(Z[k], ".fam")); f[, `:=`(V1 = sub("D", "E", V1), V2 = sub("D", "E", V2))]; tab(f, paste0("r", k, ".fam"), col.names = FALSE); setnames(y, id, sub("D", "E", id)) }
  tab(y, paste0("rphe", k))
}
for (x in c("ophe", "ogrm", "rphe", "r", "f")) writeLines(file.path(w, paste0(x, 1:K)), paste0("L", x))
set = function(o, key, v) { o[match(key, o) + 1] = v; o }
tests = list(base = opt, han = setdiff(opt, "--Han"), fixed = set(opt, "-A", "fixed"), wide = c("-B", "10000000", opt),
             pheno_order = set(opt, "-P", "Lophe"), grm_order = set(opt, "-R", "Logrm"), rename = set(opt, "-P", "Lrphe"), flip = opt)
geno = c(rename = "Lr", flip = "Lf"); cr = list()
r = rbindlist(lapply(names(exe), function(b) rbindlist(lapply(names(tests), function(t) rbindlist(lapply(anno$V4, function(g) {
  unlink(g, recursive = TRUE); system2(file.path(root, "tools/mmqtl", exe[[b]]), c("-Z", if (t %in% names(geno)) geno[[t]] else "Z1", "-gene", g, tests[[t]]), stdout = "log", stderr = "log")
  f = file.path(g, "test_peak_1_statistical_signal"); if (!file.exists(f)) { cat("no output:", b, t, g, tail(readLines("log", warn = FALSE), 1), "\n"); return(NULL) }
  cr[[length(cr) + 1]] <<- data.table(bin = b, test = t, gene = g, fread(paste0(f, "_summary_correlation")))
  data.table(gene = g, bin = b, test = t, fread(f, colClasses = list(character = "Allele"))) }))))))
setwd(root); num = setdiff(names(r), c("gene", "Variant", "bin", "test", "Allele"))
dif = function(x, ref) { j = merge(x, ref, by = c("gene", "Variant"), suffixes = c("", ".b")); as.data.table(c(list(n = nrow(j), same_allele = sum(j$Allele == j$Allele.b)),
  sapply(num, function(v) max(abs(j[[v]] - j[[paste0(v, ".b")]])), simplify = FALSE), list(abs_Random_Z = max(abs(abs(j$Random_Z) - abs(j$Random_Z.b))), r_beta0 = cor(j$beta_tissue_0, j$beta_tissue_0.b)))) }
sm = rbind(r[test != "base", dif(.SD, r[bin == .BY$bin & test == "base"]), by = .(bin, test)],
           r[test == "base" & bin != "dak", dif(.SD, r[bin == "dak" & test == "base"]), by = .(bin, test)][, test := "base_vs_dak"])
fwrite(r, sprintf("%s/%s.tsv.gz", od, sc), sep = "\t"); fwrite(rbindlist(cr), sprintf("%s/%s_cor.tsv", od, sc), sep = "\t"); fwrite(sm, sprintf("%s/%s_summary.tsv", od, sc), sep = "\t")
print(sm); unlink(w, recursive = TRUE)
