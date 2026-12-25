#!/bin/bash
# ---- Mixed-model benchmark: all GEMMA and FaST-LMM statistics runs --------------
# Makes: every GEMMA and FaST-LMM result of the G scenarios, and of the C scenarios as pseudobulk, then the metrics.
# Inputs:  data/ (simulate.R), scripts/{run_gemma.R,run_fastlmm.py,timed.sh,compare_lmm.R,summarise_lmm.R,metrics.R}, tools/gemma_fastlmm.
# Outputs: out/<scenario>/{gemma,fastlmm}__*.tsv.gz, out/<scenario>/raw/, lines in out/runs.tsv, out/metrics/.
#   A result that exists is not run again. 2 cores, 1 while the load average is above 8 (times are then not comparable).
# How to run (on the server, from /path/to/suez_bench, in tmux; hours):
#   bash scripts/run_gemma_fastlmm.sh > logs/run_gemma_fastlmm.log 2>&1
# ---------------------------------------------------------------------------------
cd /path/to/suez_bench || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; PY=tools/gemma_fastlmm/fastlmm/bin/python
cores() { awk '{print ($1 > 8) ? 1 : 2}' /proc/loadavg; }
G() { local sc=$1 k=${2:-default} x=${3:-none} set=${4:-all} m=wald n; [ $k != default ] && m=${m}_$k; [ $x != none ] && m=${m}_$x
  [ -s out/$sc/gemma__$m.tsv.gz ] && return; n=$(cores); bash scripts/timed.sh $sc gemma $m $n Rscript scripts/run_gemma.R $sc $n out/$sc/gemma__$m.tsv.gz $k $x $set; }
F() { local sc=$1 t=$2 k=${3:-default} x=${4:-none} set=${5:-all} m=$2 n; [ $k != default ] && m=${m}_$k; [ $x != none ] && m=${m}_$x
  [ -s out/$sc/fastlmm__$m.tsv.gz ] && return; n=$(cores); bash scripts/timed.sh $sc fastlmm $m $n $PY scripts/run_fastlmm.py $sc $t $n out/$sc/fastlmm__$m.tsv.gz $k $x $set; }
FULL="G2_icc0 G2_icc90 G6_n20 G4 G5 G2_icc60 G6_n40 G1"; SUB="G3 G7 G2_icc30 G3_hetvar"; PB="C1 C2 C2_dxc"   # SUB: common subset of genes
for s in $FULL; do G $s; done; for s in $SUB; do G $s default none subset; done
G G5 grm; G G7 default epc subset; G G7 learned none subset; for s in $PB; do G $s default pb subset; done
for s in G2_icc60 G4 G5 G6_n20; do G $s gk none subset; done
for s in $FULL $SUB; do F $s lrt; F $s refit; done; F G5 lrt grm; F G5 refit grm; F G7 lrt default epc; F G7 lrt learned
for s in $SUB G2_icc0 G2_icc90 G2_icc60 G1; do F $s single default none subset; done
F G7 single default epc subset; F G7 single learned none subset; for s in $PB; do F $s single default pb subset; done
for s in G2_icc60 G4 G5 G6_n20; do F $s single loco none subset; done
for s in G4 G6_n20 G5 G6_n40; do F $s single; done; F G5 single grm
O() { [ -s out/metrics/lmm_optimum_$1_$3.tsv ] || Rscript scripts/compare_lmm.R $1 $(cores) $2 ${4:-none} > logs/compare_lmm_$1_$3.log 2>&1; }
for s in $FULL $SUB; do O $s default default; done; O G5 grm grm; O G7 learned learned; O G7 default default_epc epc
Rscript scripts/summarise_lmm.R; Rscript scripts/metrics.R $FULL $SUB $PB; echo ALLDONE
