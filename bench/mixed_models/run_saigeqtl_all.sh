#!/bin/bash
# ---- Mixed-model benchmark: SAIGE-QTL and CASTIE, all scenarios ------------------
# Makes: the statistics runs of run_saigeqtl.R, one after the other (1 core while the load average is above 8, else 2).
# Inputs:  data/<scenario>/; tools/saigeqtl/*.sif.   Outputs: out/<scenario>/saigeqtl__<mode>.{tsv.gz,genes.tsv}, out/runs.tsv.
# How to run (on the server, in tmux, from /path/to/suez_bench); each argument is scenario:mode:genes:
#   bash scripts/run_saigeqtl_all.sh C1:cell:all C2:castie:subset G4:quant:subset
# ---------------------------------------------------------------------------------
cd /path/to/suez_bench || exit 1
for x in "$@"; do IFS=: read -r sc mode set <<< "$x"
  n=$(awk '{print ($1 > 8) ? 1 : 2}' /proc/loadavg)
  bash scripts/timed.sh $sc saigeqtl $mode $n Rscript scripts/run_saigeqtl.R $sc $mode $n out/$sc/saigeqtl__$mode.tsv.gz $set
done
