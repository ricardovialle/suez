# Checks of map_interaction_qtl's inputs and files (run by R CMD check, or Rscript tests/input_checks.R):
#   1. individual ids as character, factor or integer give the same results (matched by name, never by position)
#   2. wrong inputs stop with a message instead of returning wrong or empty results
#   3. checkpoints: resume with number-like ids, no partial files, the caller's message sink is kept
#   4. a SNP without calls with maf_threshold > 0; an unused factor level
#   5. genotype x condition columns that are only jointly collinear (rare genotype, spline): df, p and curves against lm,
#      with and without projected covariates and threads
#   6. direct calls of the C++ fits with wrong sizes stop
#   7. read_tractor: ancestry numbers from the file names, SNP ids of round positions
#   8. a worker that is killed loses its own genes only
suppressPackageStartupMessages({ library(suez); library(doMC) })
registerDoMC(1)
fails = 0
check = function(name, ok, detail = "") {
  cat(if (isTRUE(ok)) "PASS" else "FAIL", name, detail, "\n")
  if (!isTRUE(ok)) fails <<- fails + 1
}
err = function(expr) tryCatch({ expr; "" }, error = conditionMessage)

set.seed(12)
nd = 60; ns = 20; ids = as.character(sample(1000, nd)); ind = rep(ids, each = 2); N = 2 * nd
G = matrix(rbinom(ns * nd, 2, 0.4), ns, dimnames = list(paste0("s", 1:ns), ids))
sl = data.frame(snpid = rownames(G), chr = "1", pos = 1:ns); gl = data.frame(geneid = c("g1", "g2"), chr = "1", left = 5, right = 6)
Y = matrix(rnorm(2 * N), 2, dimnames = list(gl$geneid, NULL)); an = data.frame(individual = ind, condition = rep(c("a", "b"), nd))
run = function(input = Y, genotype = G, anno = an, geneloc = gl, snploc = sl, ...)
  { force(anno); set.seed(1); map_interaction_qtl(input, genotype, geneloc, snploc, anno, cisdist = 1e3, ...) }
r = run()
check("factor and integer individual ids = character ids", nrow(r) == 2 * ns &&
      identical(r, run(anno = transform(an, individual = factor(ind, levels = sample(ids))))) &&
      identical(r, run(anno = transform(an, individual = as.integer(ind)))))

bad = c(
  "not column names" = err(run(genotype = G[, -1])),
  "not column names" = err(run(genotype = unname(G))),
  "matrix or a TabixFile" = err(run(genotype = as.data.frame(G))),
  "120 samples" = err(run(anno = an[-1, ])),
  "input must not contain NA" = err(run(input = replace(Y, 3, NA))),
  "must not contain NA" = err(run(anno = transform(an, condition = replace(rnorm(N), 4, NA)))),
  "permutation_approach" = err(run(permutation_approach = "bootstrap")),
  "duplicates" = err(run(geneloc = rbind(gl, gl))))
check("wrong inputs stop with a message", all(mapply(grepl, names(bad), bad)), paste(names(bad)[!mapply(grepl, names(bad), bad)], collapse = "; "))

big = replace(ids, 1, "100000"); bi = rep(big, each = 2)   # as.character(100000) is "1e+05"
check("numeric ids are matched in full", identical(r, run(genotype = `colnames<-`(G, big), anno = transform(an, individual = as.numeric(bi)))))
check("SNPs without a position and NA in other genes are skipped", nrow(run(snploc = transform(sl, pos = replace(pos, 2, NA)))) == 2 * (ns - 1) &&
      identical(r, run(input = rbind(Y, other = NA))))
fc = function(k) { a = an; a$condition = factor(a$condition); contrasts(a$condition) = k; run(anno = a, curve_at = if (k == "contr.sum") c(1, -1) else c(0, 1)) }
u = fc("contr.sum"); v = fc("contr.treatment"); cu = grep("^beta_curve", names(u))
check("contrasts of a factor are kept", isTRUE(all.equal(unname(as.list(u[cu])), unname(as.list(v[cu])), tolerance = 1e-5)))

d = tempfile(); g2 = gl; g2$geneid = c("1e5", "10:20:30"); Y2 = Y; rownames(Y2) = g2$geneid
G2 = G; rownames(G2) = 1:ns; s2 = transform(sl, snpid = 1:ns)
a = run(Y2, G2, geneloc = g2, snploc = s2, checkpoint_dir = d)
b = run(Y2, G2, geneloc = g2, snploc = s2, checkpoint_dir = d)
check("resume keeps number-like ids and the values", isTRUE(all.equal(a, b)) && is.character(b$gene) && is.character(b$cis_snp))
check("one finished file per gene", identical(sort(list.files(d, all.files = TRUE, no.. = TRUE)), sort(paste0(g2$geneid, ".txt.gz"))))
f = tempfile(); con = file(f, "wt"); sink(con, type = "message"); invisible(run()); kept = sink.number(type = "message") == as.integer(con)
sink(type = "message"); close(con)
check("the caller's message sink is kept", kept)
fw = local({ w = NULL; dd = tempfile(); dir.create(dd); dir.create(file.path(dd, "g1.txt.gz"))   # g1 cannot be read or written
  x = withCallingHandlers(run(checkpoint_dir = dd), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  list(w = w, genes = unique(x$gene)) })
check("a failed gene is reported", any(grepl("1 gene\\(s\\) failed", fw$w)) && identical(fw$genes, "g2"))

G3 = G; G3[3, ] = NA
check("a SNP without calls does not remove the gene (maf_threshold > 0)", nrow(run(genotype = G3, maf_threshold = 0.05)) == 2 * (ns - 1))
lv = function(l) run(anno = transform(an, condition = factor(condition, levels = l)))
check("unused factor levels are ignored", identical(lv(c("a", "b")), lv(c("z", "a", "b"))) && identical(lv(c("a", "b")), lv(c("a", "b", "z"))))

# 5. one sample per individual (OLS): exact reference by lm on the columns of full rank
n5 = 80; i5 = paste0("i", 1:n5); age = runif(n5, 50, 90); B = splines::ns(age, df = 3); cv = matrix(rnorm(n5 * 4), n5)
G5 = rbind(t(sapply(3:8, function(k) { g = rep(0, n5); g[sample(n5, k)] = 2; g })), matrix(rbinom(6 * n5, 2, 0.3), 6))
G5[2, ] = 0; same = order(age)[c(20, 21, 22, 23)]; age[same] = age[same[1]]; B = splines::ns(age, df = 3); G5[2, same] = 2   # one age: no interaction
dimnames(G5) = list(paste0("r", 1:12), i5); y5 = matrix(rnorm(n5), 1, dimnames = list("g", NULL))
an5 = data.frame(individual = i5); an5$condition = B
r5 = function(...) map_interaction_qtl(y5, G5, data.frame(geneid = "g", chr = "1", left = 5, right = 6), data.frame(snpid = rownames(G5), chr = "1", pos = 1:12),
  an5, normalization_approach = "none", permutation_approach = "none", cisdist = 100, covariates = cv, curve_at = predict(B, c(60, 80)), ...)
ref = t(apply(G5, 1, function(g) { m1 = lm(y5[1, ] ~ B + cv + g); m2 = lm(y5[1, ] ~ B + cv + g + g:B); df = m2$rank - m1$rank
  c(df, if (df) anova(m1, m2)[2, "Pr(>F)"] else NA) }))
p5 = r5(); u5 = r5(project_covariates = FALSE); options(suez.threads = 2); t5 = r5(); options(suez.threads = NULL)
same5 = function(x) identical(x$df_interact, as.integer(ref[, 1])) && identical(is.na(x$p_interact), unname(is.na(ref[, 2]))) &&
  max(abs(log(x$p_interact / ref[, 2])), na.rm = TRUE) < 1e-6 && identical(is.na(x$beta_curve_1), unname(ref[, 1] < 3))
check("jointly collinear G x condition columns: df, p, curves = lm", any(ref[, 1] == 0) && any(ref[, 1] %in% 1:2) && any(ref[, 1] == 3) && same5(p5) && same5(u5),
      sprintf("(df %s)", paste(ref[, 1], collapse = " ")))
check("the same on 2 threads", identical(p5, t5))

# condition written in other ways: year and year^2 = centred; a constant column = without it; I()
f5 = function(cond, at = NULL, ...) { a = an5; a$condition = cond
  map_interaction_qtl(y5, G5, data.frame(geneid = "g", chr = "1", left = 5, right = 6), data.frame(snpid = rownames(G5), chr = "1", pos = 1:12), a,
                      normalization_approach = "none", permutation_approach = "none", cisdist = 100, curve_at = at, ...) }
yr = sample(2018:2021, n5, TRUE); z = yr - 2019.5; h = 2018:2021
w1 = f5(cbind(yr, yr^2), cbind(h, h^2)); w2 = f5(cbind(z, z^2), cbind(h - 2019.5, (h - 2019.5)^2)); bc = !grepl("mu_curve", names(w1))
dmu = as.matrix(w1[grep("^mu_curve", names(w1))]) - as.matrix(w2[grep("^mu_curve", names(w2))])   # another zero point: a shift
check("year and year^2 = centred", isTRUE(all.equal(unname(w1[bc]), unname(w2[bc]), tolerance = 1e-5)) && max(abs(dmu - dmu[, 1])) < 1e-6)
hc = matrix(rbinom(12 * n5, 2, 0.4), 12, dimnames = dimnames(G5)); d1 = pmin(G5, hc)
la5 = function(cond) { a = an5; a$condition = cond; map_interaction_qtl(y5, NULL, data.frame(geneid = "g", chr = "1", left = 5, right = 6),
  data.frame(snpid = rownames(G5), chr = "1", pos = 1:12), a, normalization_approach = "none", permutation_approach = "none", cisdist = 100,
  local_ancestry = list(dosage = list(A = d1, B = G5 - d1), hapcount = list(A = hc, B = 2 - hc))) }
l1 = la5(cbind(yr, yr^2)); l2 = la5(cbind(z, z^2)); l1$l_interact_shared[is.na(l1$p_interact_het)] = l2$l_interact_shared[is.na(l2$p_interact_het)]
check("the same with local ancestry", isTRUE(all.equal(l1, l2, tolerance = 1e-5)))   # (l_interact_shared has no test there: depends on the origin)
check("a constant condition column is ignored; I()", isTRUE(all.equal(f5(cbind(0.3, age)), f5(age), tolerance = 1e-6)) && identical(f5(I(B)), f5(B)))
dose = rep(c(0, 0.1, 0.2), length.out = n5); G6 = G5; G5[1, ] = 0; G5[1, sample(which(dose == 0.1), 5)] = 1
x6 = f5(dose); check("carriers of one dose: no interaction test", x6$df_interact[1] == 0 && is.na(x6$p_interact[1])); G5 = G6
s6 = lapply(c(TRUE, FALSE), function(p) f5(age, covariates = cbind(5 * G5[7, ] + 3), project_covariates = p)[7, ])
check("SNP in the span of the covariates: no effect", all(sapply(s6, function(x) is.na(x$beta_geno) && is.na(x$se_geno))))

e = suez:::zz_contrast_basis(ind); D = matrix(rnorm(N * 3), N); Uy = drop(as.matrix(suez:::crossprod_U(e$U, cbind(Y[1, ]))))
fg = function(Uy, G, C = matrix(0, N, 0), X = matrix(0, 0, 0)) err(.Call(suez:::suez_fit_gene, e$U, e$values, Uy, X, G, C, TRUE, FALSE))
check("C++ fits: valid sizes run, wrong sizes stop", fg(Uy, D) == "" && grepl("rotated by U", fg(Y[1, ], D)) && grepl("one row per sample", fg(Uy, D[-1, ])) &&
      grepl("one row per sample", fg(Uy, D, matrix(1, 5, 1))) && grepl("rows", err(.Call(suez:::suez_sp_crossprod, e$U, D[-1, ]))))

d7 = tempfile(); dir.create(d7); src = system.file("extdata", "admixed", package = "suez")
for (k in 0:1) for (ty in c("dosage", "hapcount")) file.copy(file.path(src, sprintf("cohort.anc%d.%s.txt.gz", k, ty)), file.path(d7, sprintf("x.anc%d.%s.txt.gz", k + 1, ty)))
check("read_tractor: names from the file numbers", identical(names(read_tractor(file.path(d7, "x"))$dosage), c("anc1", "anc2")))
file.copy(file.path(d7, "x.anc1.dosage.txt.gz"), file.path(d7, "x.anc1.dosage.txt")); file.copy(file.path(d7, "x.anc1.hapcount.txt.gz"), file.path(d7, "x.anc1.hapcount.txt"))
check("read_tractor: .txt and .txt.gz of one ancestry stop", grepl("once", err(read_tractor(file.path(d7, "x")))))

unlink(file.path(d7, c("x.anc1.dosage.txt", "x.anc1.hapcount.txt")))
for (g in list.files(d7, full.names = TRUE)) { x = strsplit(readLines(g), "\t"); x[[2]][2:3] = c("100000", "."); con = gzfile(g, "w"); writeLines(sapply(x, paste, collapse = "\t"), con); close(con) }
check("read_tractor: round positions in ids", grepl(":100000:", read_tractor(file.path(d7, "x"))$snploc$snpid[1]))

if (.Platform$OS.type == "unix") {
  registerDoMC(2); main = Sys.getpid(); lp = suez:::lrt_p; w = NULL
  utils::assignInNamespace("lrt_p", function(...) { if (Sys.getpid() != main && get("gene", parent.frame()) == "g2") tools::pskill(Sys.getpid(), 9); lp(...) }, "suez")
  x = withCallingHandlers(run(), warning = function(e) { w <<- c(w, conditionMessage(e)); invokeRestart("muffleWarning") })
  utils::assignInNamespace("lrt_p", lp, "suez"); registerDoMC(1)
  check("a killed worker loses its own genes only", identical(unique(x$gene), "g1") && any(grepl("1 gene\\(s\\) failed", w)))
}

cat(fails, "failure(s)\n")
if (fails > 0) stop(fails, " check(s) failed")
