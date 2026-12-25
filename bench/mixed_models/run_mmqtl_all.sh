#!/bin/bash
# ---- Mixed-model benchmark: all mmQTL runs --------------------------------------
# Makes: the mmQTL results of every scenario it applies to, on the common gene subset (genes.tsv subset = 1; one process
#   per gene is too slow for the full set), then the metrics and the check against suez.
# Inputs:  data/<scenario>/; scripts/{timed.sh,run_mmqtl.R,metrics.R,check_mmqtl.R}; suez and reference results in out/.
# Outputs: out/<scenario>/mmqtl__*.tsv.gz, out/runs.tsv, out/metrics/<scenario>.tsv, out/metrics/mmqtl_check.tsv
#   Runs already in out/ are skipped. Uses 1 core while the load average is above 8 (N = 2 otherwise).
# How to run (on the server, from /path/to/suez_bench, in tmux):
#   bash scripts/run_mmqtl_all.sh direct ; bash scripts/run_mmqtl_all.sh native
# ---------------------------------------------------------------------------------
cd /path/to/suez_bench || exit 1; export OMP_NUM_THREADS=1
run() {   # scenario mode [extra]: the result is named <mode>[_<extra>]
  local name=$2${3:+_$3}; [ -f out/$1/mmqtl__$name.tsv.gz ] && return
  local n=2; awk '{exit !($1 > 8)}' /proc/loadavg && n=1
  bash scripts/timed.sh $1 mmqtl $name $n nice -n 5 Rscript scripts/run_mmqtl.R $1 $2 $n out/$1/mmqtl__$name.tsv.gz subset${3:+,$3}
}
G="G2_icc0 G2_icc30 G2_icc60 G2_icc90 G3 G3_hetvar G4 G5 G6_n20 G6_n40 G7"
if [ "$1" = direct ]; then
  for s in G1 $G; do run $s direct; done; run G5 direct_grm; run G7 direct epc
else
  for s in $G G1; do run $s native; done; run G7 native epc
  for s in C1 C2 C2_dxc; do run $s native pb; done
fi
