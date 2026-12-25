#!/bin/bash
# ---- Mixed-model benchmark: all local-ancestry runs --------------------------------
# Makes: every suez and Tractor run that tractor_validation.R reads (statistics; the timings are not final).
#   One sample per donor: suez and the official run_tractor.R on all SNPs, without and with covariates.
#   Repeated donors: suez; Tractor's model (tractor_lm) on all samples and on donor means; the official run_tractor.R on the
#   first 50 genes of both designs, to show that tractor_lm is the same.
# Inputs:  data/LA* (simulate_la.R). Outputs: out/LA*/{suez,tractor,tractor_lm}__<design>_<cov|none>.tsv.gz, out/runs.tsv.
# How to run (on the server, from /path/to/suez_bench, in tmux; about 2.2 h on one core of the busy server):
#   bash scripts/run_la.sh [cores, default 1]
# ---------------------------------------------------------------------------------
export OMP_NUM_THREADS=1; n=${1:-1}
r() { # scenario tool design cov [first n genes]
  bash scripts/timed.sh $1 $2 $3_$4 $n Rscript scripts/run_la.R $1 $2 $3 $4 $n out/$1/$2__$3_$4.tsv.gz $5; }
for sc in LA2_one LA3_one; do for c in cov none; do r $sc suez all $c; r $sc tractor_lm all $c; done; done
for sc in LA2_rep2 LA2_rep4 LA2_unbal LA3_rep2; do r $sc suez all cov; r $sc tractor_lm all cov; r $sc tractor_lm mean cov; done
for sc in LA2_one LA3_one; do for c in cov none; do r $sc tractor all $c; done; done
for sc in LA2_rep2 LA2_rep4 LA2_unbal LA3_rep2; do r $sc tractor all cov 50; r $sc tractor mean cov 50; done
