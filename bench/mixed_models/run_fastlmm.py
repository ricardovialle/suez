# ---- Mixed-model benchmark: FaST-LMM --------------------------------------------
# Makes: FaST-LMM (Python package) tests of one scenario, gene by gene, every sample as its own individual.
#   test:   single = fastlmm.association.single_snp: Wald F(1, n-c-1), variance ratio fitted once per gene by REML without
#             the SNP; p_int = its interact_with_snp option for 2 conditions (the null has no SNP main effect: see note)
#           refit  = the ratio fitted again for every SNP by REML (LMM.findH2 of the package; single_snp cannot do it),
#             Wald F; p_int = the same with SNP x condition, SNP and condition in the null (2 conditions). Every fourth subset gene.
#           lrt    = LMM.findH2(REML=False) on the contrasts orthogonal to condition and covariates (the likelihood that suez
#             maximises), LR against F as suez does; p_int = joint SNP x condition test, any number of conditions. Every fourth subset gene.
#   kernel: default = same donor (Z Z', as suez); grm = kinship.tsv; loco = FaST-LMM's own kernel, standardised SNPs of the
#           other chromosomes (its default leave_out_one_chrom); learned = out/<scenario>/raw/K_learned.tsv.gz (run_gemma.R)
#   extra:  epc = 10 expression PCs as covariates (G7); pb = pseudobulk (C*); none
# Note: with interact_with_snp the package tests standardised SNP x standardised covariate and the SNP itself is in neither
#   model. Checked on G4 cut to two conditions (shared eQTLs): no visible inflation, because the two factors are centred.
# Inputs:  data/<scenario>/ (simulate.R); fastlmm 1.1.0 in tools/gemma_fastlmm/fastlmm.
# Outputs: <out> (gene, snp, beta, se, p, p_int; beta per ALT allele); out/<scenario>/raw/fastlmm__<test>_<kernel>[_<extra>].tsv.gz
#   (h2 per pair = share of the kernel after scaling it to mean diagonal 1, and log-likelihoods for refit and lrt).
# FaST-LMM has no MAF, missingness or collinearity filter, so all SNPs are tested. BLAS threads must be 1 (workers fork).
# How to run (on the server, from /path/to/suez_bench):
#   OMP_NUM_THREADS=1 bash scripts/timed.sh G2_icc60 fastlmm single 2 tools/gemma_fastlmm/fastlmm/bin/python \
#     scripts/run_fastlmm.py G2_icc60 single 2 out/G2_icc60/fastlmm__single.tsv.gz [kernel] [extra] [all|subset|<n>]
# ---------------------------------------------------------------------------------
import os, sys, time, logging, warnings
from multiprocessing import get_context
import numpy as np, pandas as pd
from scipy import stats
from pysnptools.snpreader import SnpData
from pysnptools.kernelreader import KernelData
from fastlmm.association import single_snp
from fastlmm.inference.lmm import LMM
logging.disable(logging.WARNING); warnings.filterwarnings("ignore")

sc, test, cores, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
kernel, extra, gset = (sys.argv[5:] + ["default", "none", "all"][len(sys.argv) - 5:])[:3]
assert test in ("single", "refit", "lrt") and kernel in ("default", "grm", "loco", "learned") and extra in ("none", "epc", "pb")
rd = lambda f, **k: pd.read_csv(f"data/{sc}/{f}", sep="\t", dtype={"chr": str}, **k)
pre = "pb_" if extra == "pb" else ""
s = rd(pre + "samples.tsv"); Y = rd(pre + "expr.tsv.gz", index_col=0); donor = s.donor.to_numpy(str)
assert list(Y.columns) == list(s["sample"])
G = rd("geno.tsv.gz", index_col=0)[donor].astype(float); genes = rd("genes.tsv").set_index("gene"); snps = rd("snps.tsv")
if gset == "subset" or test != "single": genes = genes[genes.subset == 1]
if test != "single": genes = genes[::4]                                    # slow: every fourth subset gene
if gset.isdigit(): genes = genes.head(int(gset))
cis = {g: d.snp.to_numpy(str) for g, d in snps.groupby("gene")}; n = len(s)
C = pd.get_dummies(s.condition, drop_first=True).values.astype(float)       # condition indicators, first level = reference
cov = s.filter(like="cov_").values.astype(float)
if extra == "epc": cov = np.c_[cov, rd("epcs.tsv").set_index("sample").loc[s["sample"]].values]
X = np.c_[C, cov]; X1 = np.c_[np.ones(n), X]; two = C.shape[1] == 1
iid = np.c_[s["sample"], s["sample"]].astype(str)

def snp_kernel(chrom):                                                     # what single_snp builds with leave_out_one_chrom=True
    Z = G.loc[snps.snp[snps.chr != chrom]].values.T; Z = Z - Z.mean(0); Z = Z / Z.std(0); return Z @ Z.T
if kernel == "loco": Ks = {c: snp_kernel(c) for c in genes.chr.unique()}
else: Ks = {None: (donor[:, None] == donor[None, :]).astype(float) if kernel == "default" else
            rd("kinship.tsv", index_col=0).loc[donor, donor].values if kernel == "grm" else
            pd.read_csv(f"out/{sc}/raw/K_learned.tsv.gz", sep="\t", header=None).values}
Ks = {c: K / (np.trace(K) / n) for c, K in Ks.items()}                      # single_snp does the same (DiagKtoN)
kern = lambda g: None if None in Ks else genes.chr[g]

def gene_single(g):
    snp = cis[g]; x = G.loc[snp].values.T
    arg = dict(test_snps=SnpData(iid, snp, x.copy()), pheno=SnpData(iid, ["y"], Y.loc[g].values[:, None]), leave_out_one_chrom=False, count_A1=True,
               K0=KernelData(iid, val=Ks[kern(g)].copy()), covar=SnpData(iid, [f"x{i}" for i in range(X.shape[1])], X) if X.shape[1] else None)
    r = single_snp(**arg).set_index("SNP").loc[snp]; sd = x.std(0)          # SnpWeight is per SD of the genotype
    p_int = single_snp(interact_with_snp=0, **arg).set_index("SNP").loc[snp].PValue.values if two else np.nan
    return pd.DataFrame(dict(gene=g, snp=snp, beta=r.SnpWeight.values / sd, se=r.SnpWeightSE.values / sd, p=r.PValue.values, p_int=p_int, h2=r.Nullh2.values))

def eig(K):                                                                # one eigen-decomposition for all genes
    m = LMM(); m.setK(K); return m.S, m.U
def fit(SU, X, y, REML):
    m = LMM(); m.S, m.U = SU; m.K = m.G = None; m.a2 = 0; m.setX(X); m.sety(y); return m, m.findH2(REML=REML)
def wald(SU, X, y):                                                        # last column of X; se from sigma2 (X'V^-1X)^-1, V = h2 K + (1 - h2) I
    m, f = fit(SU, X, y, True); w = 1 / (f["h2"] * m.S + 1 - f["h2"]); df = len(y) - X.shape[1]
    se = np.sqrt(f["sigma2"] * np.linalg.inv((m.UX * w[:, None]).T @ m.UX)[-1, -1]); b = f["beta"][-1]
    return b, se, stats.f.sf((b / se) ** 2, 1, df), f["h2"], -float(f["nLL"])
def gene_refit(g):
    y = Y.loc[g].values; SU = SUs[kern(g)]; r = []
    for i in cis[g]:
        x = G.loc[i].values; a = wald(SU, np.c_[X1, x], y); b = wald(SU, np.c_[X1, x, x * C[:, 0]], y) if two else [np.nan] * 5
        r.append((g, i, a[0], a[1], a[2], b[2], a[3], a[4], b[3], b[4]))
    return pd.DataFrame(r, columns="gene snp beta se p p_int h2 ll_reml h2_int ll_reml_int".split())
def gene_lrt(g):
    y = Q.T @ Y.loc[g].values; SU = SUs[kern(g)]; m = len(y); r = []
    f0 = fit(SU, np.zeros((m, 0)), y, False)[1]
    pF = lambda lr, d, q: stats.f.sf(np.expm1(max(lr, 0) / m) * (m - q) / d, d, m - q)
    for i in cis[g]:
        x = G.loc[i].values; f1 = fit(SU, Q.T @ x[:, None], y, False)[1]; q = 1 + C.shape[1]; l1 = -float(f1["nLL"]); l2 = h22 = p2 = np.nan
        if C.shape[1]:
            f2 = fit(SU, Q.T @ np.c_[x, x[:, None] * C], y, False)[1]; l2 = -float(f2["nLL"]); h22 = f2["h2"]; p2 = pF(2 * (l2 - l1), q - 1, q)
        r.append((g, i, f1["beta"][0], np.nan, pF(2 * (l1 + float(f0["nLL"])), 1, 1), p2, f0["h2"], f1["h2"], h22, -float(f0["nLL"]), l1, l2))
    return pd.DataFrame(r, columns="gene snp beta se p p_int h2_null h2 h2_int l0 l1 l2".split())

if test == "refit": SUs = {c: eig(K) for c, K in Ks.items()}
if test == "lrt":
    q, _ = np.linalg.qr(X1, mode="complete"); Q = q[:, np.linalg.matrix_rank(X1):]; SUs = {c: eig(Q.T @ K @ Q) for c, K in Ks.items()}
one = dict(single=gene_single, refit=gene_refit, lrt=gene_lrt)[test]
if __name__ == "__main__":
    t0 = time.time()
    with get_context("fork").Pool(cores) as pool: r = pd.concat(pool.map(one, genes.index, chunksize=1))
    print(f"genes_s {time.time() - t0:.2f}")
    assert len(r) == sum(len(cis[g]) for g in genes.index)
    os.makedirs(f"out/{sc}/raw", exist_ok=True); tag = "_".join([test, kernel] + ([extra] if extra != "none" else []))
    r.to_csv(f"out/{sc}/raw/fastlmm__{tag}.tsv.gz", sep="\t", index=False, na_rep="NA")
    r[["gene", "snp", "beta", "se", "p", "p_int"]].to_csv(out, sep="\t", index=False, na_rep="NA")
