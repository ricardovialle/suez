# Makes: FaST-LMM single_snp with all phenotypes and all SNPs in one call (one eigen-decomposition), against the benchmark's one call per gene; same kernel, covariates and p-values
# Inputs: data/<T>/, out/T1_g8/fastlmm__single_default_time_c1.tsv.gz. Outputs: printed. Run (server, /path/to/suez_bench): <fastlmm env>/bin/python review/fastlmm_all_genes.py T3
import sys,time,logging,warnings; t0=time.time()
import numpy as np, pandas as pd
from pysnptools.snpreader import SnpData; from pysnptools.kernelreader import KernelData; from fastlmm.association import single_snp
logging.disable(logging.WARNING); warnings.filterwarnings("ignore")
sc=sys.argv[1]; rd=lambda f,**k: pd.read_csv(f"data/{sc}/{f}",sep="\t",**k); s=rd("samples.tsv"); Y=rd("expr.tsv.gz",index_col=0); d=s.donor.to_numpy(str)
G=rd("geno.tsv.gz",index_col=0)[d].astype(float); sn=rd("snps.tsv"); iid=np.c_[s["sample"],s["sample"]].astype(str); n=len(s); C=pd.get_dummies(s.condition,drop_first=True).values.astype(float)
K=(d[:,None]==d[None,:]).astype(float); t1=time.time()
a=dict(pheno=SnpData(iid,Y.index.to_numpy(str),Y.values.T.copy()),leave_out_one_chrom=False,count_A1=True,K0=KernelData(iid,val=K),covar=SnpData(iid,["c2"],C))
r=single_snp(test_snps=SnpData(iid,G.index.to_numpy(str),G.values.T.copy()),**a); t2=time.time()
g=dict(zip(sn.snp,sn.gene)); r=r[r.SNP.map(g)==r.Pheno]; r.to_csv(f"verify_mixed/v_fast_{sc}.tsv.gz",sep="\t",index=False); t3=time.time()
x=single_snp(test_snps=SnpData(iid,G.index.to_numpy(str),G.values.T.copy()),interact_with_snp=0,**a); t4=time.time()
o=pd.read_csv(f"out/{sc}_g{'8' if sc=='T1' else '4'}/fastlmm__single_default_time_c1.tsv.gz",sep="\t").merge(r,left_on="snp",right_on="SNP")
print(f"{sc} load {t1-t0:.1f} main {t2-t1:.1f} interaction {t4-t3:.1f} total {time.time()-t0:.1f} rows {len(r)} max dlog10p vs per-gene run {np.abs(np.log10(o.p)-np.log10(o.PValue)).max():.2g} on {len(o)}")
