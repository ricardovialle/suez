#!/bin/bash
# Makes: one repeat of one timing per tool (same adapters and arguments as run_timings.sh), the FaST-LMM one-call run, and T3 with 6 genes x 4,000 SNPs instead of 120 x 200
# Inputs: data/, scripts/, tools/. Outputs: verify_mixed/v_time.tsv; tool files only under verify_mixed/root.
# Run (server): tmux -L verify new -d -s vt 'bash /path/to/suez_bench/review/timing_repeat.sh'
set -u; B=/path/to/suez_bench; mkdir -p $B/verify_mixed/root/data; cd $B/verify_mixed/root || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ln -sfn $B/scripts scripts; ln -sfn $B/tools tools; ln -sfn $B/lib lib; for d in $B/data/*; do ln -sfn $d data/${d##*/}; done; mkdir -p out in_lm work logs out/tmp
FP=tools/gemma_fastlmm/fastlmm/bin/python; TP=$HOME/miniforge3/envs/tensorqtl/bin/python; L=$B/verify_mixed/logs; mkdir -p $L; R=$B/verify_mixed/v_time.tsv
t() { local n=$1 load; shift; load=$(cut -d' ' -f1 /proc/loadavg); /usr/bin/time -f %e -o $L/$n.t "$@" > $L/$n.log 2>&1 < /dev/null; printf '%s\t%s\tload %s\t%s\n' $n $(tail -1 $L/$n.t) $load "$(grep -ohE '(step1_s|step2_s|genes_s|kernel_s|mmqtl_s|qtltools_s|run_s|fit_s|test_s|steps 1-3:) [0-9.]+' $L/$n.log | tr '\n' ' ')" >> $R; }
o() { mkdir -p out/$1; echo out/$1/$2.tsv.gz; }
if [ "${1:-a}" = a ]; then
t suez_T3 Rscript scripts/run_suez.R T3 default 1 $(o T3 suez__default); t suez_T3_grm Rscript scripts/run_suez.R T3 grm 1 $(o T3 suez__grm); t suez_T1 Rscript scripts/run_suez.R T1 default 1 $(o T1 suez__default)
t suez_T1_learned Rscript scripts/run_suez.R T1 learned 1 $(o T1 suez__learned)
t gemma_T3_g16 Rscript scripts/run_gemma.R T3_g16 1 $(o T3_g16 gemma__wald) default none all
t fastlmm_T3_g4 $FP scripts/run_fastlmm.py T3_g4 single 1 $(o T3_g4 fastlmm__single) default none all
t mmqtl_T3_g4 Rscript scripts/run_mmqtl.R T3_g4 direct 1 $(o T3_g4 mmqtl__direct) chrom; t mmqtl_T3_g4_grm Rscript scripts/run_mmqtl.R T3_g4 direct_grm 1 $(o T3_g4 mmqtl__direct_grm) chrom
t mmqtl_T1_g8_native Rscript scripts/run_mmqtl.R T1_g8 native 1 $(o T1_g8 mmqtl__native) chrom
t lme4_T3_g24 Rscript scripts/run_reference.R T3_g24 lme4 1 $(o T3_g24 reference__lme4) 10
t qtltools_T3 bash -c "Rscript scripts/prep_lm.R T3 mean && OUT=$(o T3 qtltools__mean) CHUNKS=1 bash scripts/run_qtltools.sh T3 mean"
t tensorqtl_T3 bash -c "Rscript scripts/prep_lm.R T3 mean && OUT=$(o T3 tensorqtl__mean) $TP scripts/run_tensorqtl.py T3 mean 1"
t suez_LA2 Rscript scripts/run_la.R LA2_one suez all cov 1 $(o LA2_one suez__all_cov); t tractor_LA2_16 Rscript scripts/run_la.R LA2_one tractor all cov 1 $(o LA2_one tractor__all_cov) 16
cd $B || exit 1; mkdir -p verify_mixed/saige
t saigeqtl_C1_g16 Rscript scripts/run_saigeqtl.R C1_g16 cell 1 verify_mixed/saige/C1_cell.tsv.gz all; t castie_C2_g16 Rscript scripts/run_saigeqtl.R C2_g16 castie 1 verify_mixed/saige/C2_castie.tsv.gz all
for s in T1 T2 T3; do t fastmulti_$s $FP review/fastlmm_all_genes.py $s; done
cd verify_mixed/root || exit 1
fi
if [ ! -s data/T3_dense/genes.tsv ]; then mkdir -p data/T3_dense; Rscript - <<'R'
library(data.table); s="data/T3/"; o="data/T3_dense/"; g=fread(paste0(s,"genes.tsv"))[1:6]; g[,`:=`(chr=1L,start=1:6*300000L,end=1:6*300000L+1000L,subset=1L)]; fwrite(g,paste0(o,"genes.tsv"),sep="\t")
n=fread(paste0(s,"snps.tsv")); k=nrow(n); i=(seq_len(k)-1L)%/%ceiling(k/6)+1L; n[,`:=`(chr=1L,gene=g$gene[i])][,pos:=as.integer(g$start[i]-95000+((seq_len(k)-1)%%ceiling(k/6))*45)]; fwrite(n,paste0(o,"snps.tsv"),sep="\t")
fwrite(fread(paste0(s,"expr.tsv.gz"))[match(g$gene,gene)],paste0(o,"expr.tsv.gz"),sep="\t"); for (f in c("geno.tsv.gz","samples.tsv","kinship.tsv")) file.symlink(normalizePath(paste0(s,f)),paste0(o,f))
R
fi
D=T3_dense; t dense_suez Rscript scripts/run_suez.R $D default 1 $(o $D suez__default); t dense_suez_grm Rscript scripts/run_suez.R $D grm 1 $(o $D suez__grm); t dense_gemma Rscript scripts/run_gemma.R $D 1 $(o $D gemma__wald) default none all
t dense_fastlmm $FP scripts/run_fastlmm.py $D single 1 $(o $D fastlmm__single) default none all; t dense_mmqtl Rscript scripts/run_mmqtl.R $D direct 1 $(o $D mmqtl__direct) chrom
echo done >> $R
