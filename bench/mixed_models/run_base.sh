#!/bin/bash
# ---- Mixed-model benchmark: suez and the reference models on the G and C scenarios ----
# Makes: all suez and reference result files, then the metrics.
# Inputs:  data/<scenario>/ (simulate.R), lib/fix (rebuild_suez.sh).
# Outputs: out/<scenario>/{suez,reference}__<mode>.tsv.gz, out/runs.tsv, out/metrics/<scenario>.tsv.
# How to run (on the server, in tmux; at most 4 cores; no scenario = all G and C):
#   bash /path/to/suez_bench/scripts/run_base.sh [scenario ...]
# ---------------------------------------------------------------------------------
cd /path/to/suez_bench || exit 1; export OMP_NUM_THREADS=1; n=4
[ $# = 0 ] && set -- G1 G2_icc0 G2_icc30 G2_icc60 G2_icc90 G3 G3_hetvar G4 G5 G6_n20 G6_n40 G7 C1 C2 C2_dxc
suez() { bash scripts/timed.sh $sc suez $1 $n Rscript scripts/run_suez.R $sc $2 $n out/$sc/suez__$1.tsv.gz $3; }             # mode kernel [extra]
ref() { bash scripts/timed.sh $sc reference $1 $n Rscript scripts/run_reference.R $sc $2 $n out/$sc/reference__$1.tsv.gz $3 $4; }  # mode test [nsnp] [data]
for sc in "$@"; do
  case $sc in
    C*) suez pb default pb; suez cell default; ref exact exact 10 pb; ref gls gls; ref satt satt 2; ref glmer glmer 1 ;;
    G1) suez default default; ref exact exact; ref gls gls ;;                       # one sample per donor: no random effect to fit
    *)  suez default default; suez learned learned; ref gls gls; ref lme4 lme4; ref satt satt
        case $sc in G4|G5) ref kr kr 1 ;; *) ref exact exact ;; esac                # kr = exact when the design is balanced
        [ $sc = G5 ] && { suez grm grm; ref gls_grm gls 10 grm; }
        [ $sc = G7 ] && suez default_epc default epc ;;
  esac
  Rscript scripts/metrics.R $sc
done
