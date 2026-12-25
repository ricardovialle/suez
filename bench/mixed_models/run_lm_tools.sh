#!/bin/bash
# ---- Mixed-model benchmark: QTLtools and tensorQTL on every scenario ---------------
# Makes: input files, nominal results, permutation passes, the check against R's lm and the metrics for both tools.
# Inputs:  data/<scenario>/ (simulate.R), the binaries of install_qtltools.sh, the conda environment tensorqtl.
# Outputs: in_lm/<scenario>/<mode>/, out/<scenario>/{qtltools,tensorqtl}__<mode>.tsv.gz, out/<scenario>/perm/,
#          lines in out/runs.tsv, out/lm_tools_check.tsv, out/lm_tools_perm.tsv, out/metrics/<scenario>.tsv.
# How to run (on the server, in tmux, one core; no scenario = all G and C):
#   bash /path/to/suez_bench/scripts/run_lm_tools.sh [scenario ...] > logs/run_lm_tools.log 2>&1
# ---------------------------------------------------------------------------------
cd /path/to/suez_bench || exit 1; export OMP_NUM_THREADS=1; P=$HOME/miniforge3/envs/tensorqtl/bin/python
[ $# = 0 ] && set -- G1 G2_icc0 G2_icc30 G2_icc60 G2_icc90 G3 G3_hetvar G4 G5 G6_n20 G6_n40 G7 C1 C2 C2_dxc
for sc in "$@"; do
  case $sc in
    G1) modes=one ;; C1) modes=pb_one ;;                       # one sample per donor: all modes are the same
    C*) modes="pb_one pb_naive pb_mean" ;;
    G7|G2_icc60) modes="one naive mean one_pc naive_pc mean_pc" ;;   # PCs: hidden confounders (G7), and their cost without them
    *) modes="one naive mean" ;;
  esac
  for m in $modes; do
    Rscript scripts/prep_lm.R $sc $m || { echo "FAILED prep $sc $m"; continue; }
    bash scripts/timed.sh $sc qtltools $m 1 bash scripts/run_qtltools.sh $sc $m || echo "FAILED qtltools $sc $m"
    bash scripts/timed.sh $sc tensorqtl $m 1 $P scripts/run_tensorqtl.py $sc $m 1 || echo "FAILED tensorqtl $sc $m"
    bash scripts/run_qtltools.sh $sc $m perm > logs/${sc}__qtltools__${m}_perm.log 2>&1 || echo "FAILED qtltools perm $sc $m"
    $P scripts/run_tensorqtl.py $sc $m 1 perm > logs/${sc}__tensorqtl__${m}_perm.log 2>&1 || echo "FAILED tensorqtl perm $sc $m"
  done
  Rscript scripts/metrics.R $sc
done
Rscript scripts/check_lm_tools.R; echo finished
