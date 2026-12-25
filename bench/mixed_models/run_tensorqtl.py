"""Mixed-model benchmark: tensorQTL 1.0.10 on the CPU.

Makes: tensorQTL cis results for one scenario and mode in the common format, or a gene-level permutation pass.
    tensorQTL is a linear regression without a random effect for repeated samples. p_int: in mode naive its own
    interaction test (map_nominal with interaction_df = condition dummies; it gives one p per term, so Bonferroni over
    the terms); in mode mean the eQTL of within-donor contrasts (see prep_lm.R). Mode one: none.
Inputs:  in_lm/<scenario>/<mode>/ (prep_lm.R, the same files as QTLtools), data/<scenario>/{geno.tsv.gz,snps.tsv}.
Outputs: nominal: OUT (set by timed.sh; default out/<scenario>/tensorqtl__<mode>.tsv.gz): gene, snp, beta, se, p, p_int
         perm:    out/<scenario>/perm/tensorqtl__<mode>.tsv.gz: gene, snp (best), p_nominal, p_perm, p_beta (map_cis, 1,000 as for
                  QTLtools (its default is 10,000), seed 1; eQTL phenotype only)
How to run (on the server, from /path/to/suez_bench):
    P=$HOME/miniforge3/envs/tensorqtl/bin/python
    bash scripts/timed.sh <scenario> tensorqtl <mode> <threads> $P scripts/run_tensorqtl.py <scenario> <mode> <threads>
    $P scripts/run_tensorqtl.py <scenario> <mode> <threads> perm
"""
import sys, os, glob, time, tempfile
os.environ['CUDA_VISIBLE_DEVICES'] = ''
import numpy as np, pandas as pd, torch, tensorqtl
from tensorqtl import cis
sc, mode, threads = sys.argv[1], sys.argv[2], int(sys.argv[3]); perm = sys.argv[4:] == ['perm']
torch.set_num_threads(threads); assert not torch.cuda.is_available()
I = f'in_lm/{sc}/{mode}'; t0 = time.perf_counter()
donors = pd.read_csv(f'{I}/donors.tsv', sep='\t', index_col=0)['donor']
geno = pd.read_csv(f'data/{sc}/geno.tsv.gz', sep='\t', index_col=0).astype(np.float32)[donors.values]; geno.columns = donors.index
variants = pd.read_csv(f'data/{sc}/snps.tsv', sep='\t', index_col=0, dtype={'chr': str})[['chr', 'pos']]; variants.columns = ['chrom', 'pos']
assert variants.index.equals(geno.index)

def table(name):
    f = f'{I}/{name}.cov'
    return pd.read_csv(f, sep='\t', index_col=0).T.astype(float).loc[geno.columns] if os.path.exists(f) else None

def pheno(name):   # BED columns after chr, start, end, id are gid and strand: read here because read_phenotype_bed expects samples there
    b = pd.read_csv(f'{I}/{name}.bed.gz', sep='\t', dtype={'#chr': str}, index_col='pid')
    pos = b[['#chr', 'start', 'end']].rename(columns={'#chr': 'chr'}); pos['start'] += 1
    return b[geno.columns].astype(np.float32), pos

def nominal(P, cov, inter=None):
    with tempfile.TemporaryDirectory(dir='in_lm') as tmp:
        try:
            cis.map_nominal(geno, variants, P[0], P[1], 'x', covariates_df=cov, interaction_df=inter, maf_threshold=0,
                            maf_threshold_interaction=0, window=100000, output_dir=tmp, write_top=False, verbose=False)
        except KeyError as e:   # 1.0.10 fails after the per-pair files are written when there is more than one term
            if inter is None or inter.shape[1] < 2 or str(e) != "'pval_i'": raise
        r = pd.concat([pd.read_parquet(f) for f in sorted(glob.glob(f'{tmp}/x.cis_qtl_pairs.*.parquet'))])
    return r.set_index(['phenotype_id', 'variant_id'])

E = pheno('eqtl'); cov = table('eqtl'); t1 = time.perf_counter()
if perm:
    r = cis.map_cis(geno, variants, E[0], E[1], covariates_df=cov, maf_threshold=0, nperm=1000, window=100000, seed=1, verbose=False)
    os.makedirs(f'out/{sc}/perm', exist_ok=True)
    r = r.reset_index()[['phenotype_id', 'variant_id', 'pval_nominal', 'pval_perm', 'pval_beta']]
    r.columns = ['gene', 'snp', 'p_nominal', 'p_perm', 'p_beta']
    r.to_csv(f'out/{sc}/perm/tensorqtl__{mode}.tsv.gz', sep='\t', index=False, na_rep='NA')
else:
    r = nominal(E, cov)[['slope', 'slope_se', 'pval_nominal']]; r.columns = ['beta', 'se', 'p']; q = []
    if os.path.exists(f'{I}/interaction.tsv'):
        inter = pd.read_csv(f'{I}/interaction.tsv', sep='\t', index_col=0).astype(float).loc[geno.columns]
        x = nominal(E, table('naive_int'), inter); cols = [c for c in x.columns if c.startswith('pval_g-')] or ['pval_gi']
        assert len(cols) == inter.shape[1]; q = [x[c] for c in cols]
    for f in sorted(glob.glob(f'{I}/int*.bed.gz')):
        k = os.path.basename(f)[:-len('.bed.gz')]; q.append(nominal(pheno(k), table(k))['pval_nominal'])
    r['p_int'] = np.minimum(1, pd.concat(q, axis=1).min(axis=1) * len(q)) if q else np.nan
    r.index.names = ['gene', 'snp']
    r.reset_index().to_csv(os.environ.get('OUT', f'out/{sc}/tensorqtl__{mode}.tsv.gz'), sep='\t', index=False, na_rep='NA')
print(f'tensorqtl {tensorqtl.__version__} torch {torch.__version__} threads {threads} load_s {t1 - t0:.1f} run_s {time.perf_counter() - t1:.1f} rows {len(r)}')
