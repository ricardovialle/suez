#!/bin/bash
# ---- Mixed-model benchmark: timings ------------------------------------------------
# Makes: wall time and peak memory of every tool, one run at a time on an idle machine, three interleaved repetitions (one
#   for configurations that take more than 2 min, to keep the total near 2 h; column reps of results/timings.tsv).
#   T1, T2, T3 (200, 500, 1000 donors x 2 conditions; 120 genes x 200 SNPs), same-donor kernel and dense GRM: suez, mmQTL
#   (native, direct, public pipeline binary), GEMMA, FaST-LMM, lme4; linear models on donor means: QTLtools, tensorQTL
#   suez step 1 (learn_covariance) with the current and with rstan's default stopping rule: 400 and 1,000 samples
#   C1, C2 (cells): SAIGE-QTL, CASTIE, Poisson glmer, suez on cells and on pseudobulk
#   LA2_one, LA3_one (300 donors): run_tractor.R against suez local ancestry; tractor_speed.R: one phenotype x 10,000 SNPs
# Wall time is end to end for every tool: start-up, reading the common files of data/, writing the tool's own input files,
#   tests, writing the results. The time of the tests alone comes from each adapter's log (collect_results.R).
# The machine is shared: a run starts only when other processes use less than half a CPU, and is repeated when they use more
#   right after it. A stopped script continues where it was: finished repetitions are skipped.
# Slow tools run on evenly spaced genes: data/<T>_g<n>/ = links to the files of <T> and a shorter genes.tsv.
# Threads: OMP/OPENBLAS = 1; <cores> = R workers or one process per gene; QTLtools: --chunk; tensorQTL: torch threads.
# Inputs:  data/ (simulate.R, simulate_la.R), the run_*.{R,py,sh} adapters, timed.sh.
# Outputs: out/timings_raw.tsv (rep, the columns of timed.sh, log = copy of the adapter's log in logs/timings/).
# How to run (on the server, in tmux; about 3 h without waiting; use `tmux -L suezbench`, not the default server, which other work may share):
#   bash /path/to/suez_bench/scripts/run_timings.sh > /path/to/suez_bench/logs/run_timings.log 2>&1
#   dry run with 1 repetition of the configurations that match a pattern: bash scripts/run_timings.sh 1 'T1.*gemma'
# ---------------------------------------------------------------------------------
set -u; cd /path/to/suez_bench || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
reps=${1:-3} pat=${2:-.}; raw=${RAW:-out/timings_raw.tsv}; mkdir -p logs/timings
[ -s $raw ] || printf 'rep\tscenario\ttool\tmode\tcores\twall_s\tpeak_rss_mb\tn_tests\tstatus\tothers_cpu\tlog\n' > $raw
FP=tools/gemma_fastlmm/fastlmm/bin/python; TP=$HOME/miniforge3/envs/tensorqtl/bin/python

few() { # scenario n: data/<scenario>_g<n>, evenly spaced genes, all marked subset = 1
  local d=data/${1}_g$2 f; mkdir -p $d
  for f in data/$1/*; do [ "${f##*/}" = genes.tsv ] || ln -sfn "$PWD/$f" $d/; done
  awk -F'\t' -v OFS='\t' -v n=$2 'NR==FNR{N=NR-1; next} FNR==1{print; next} int((FNR-1)*n/N) > int((FNR-2)*n/N){$NF=1; print}' data/$1/genes.tsv data/$1/genes.tsv > $d/genes.tsv
}
others() { # CPUs in use now, over 3 s (between runs nothing of this script is running)
  local a b; a=$(awk '/^cpu /{print $2+$3+$4+$7+$8, $5+$6}' /proc/stat); sleep 3; b=$(awk '/^cpu /{print $2+$3+$4+$7+$8, $5+$6}' /proc/stat)
  awk -v a="$a" -v b="$b" -v n=$(nproc) 'BEGIN{split(a,x," "); split(b,y," "); u=y[1]-x[1]; i=y[2]-x[2]; printf "%.2f", n*u/(u+i)}'
}
wait_idle() { while [ "$(others | awk '{print ($1 < .5)}')" = 0 ]; do sleep 30; done; }
t() { # scenario tool mode cores command...   (the command sees $OUT)
  local key="$1 $2 $3 $4" line w log; [[ $key =~ $pat ]] || return
  w=$(awk -F'\t' -v k="$key" '$2" "$3" "$4" "$5==k && $6>120' $raw | wc -l); [ $w -gt 0 ] && return      # over 2 min: once
  awk -F'\t' -v r=$rep -v k="$key" '$1==r && $2" "$3" "$4" "$5==k{f=1} END{exit !f}' $raw && return
  wait_idle; load=$(others)
  line=$(bash scripts/timed.sh $1 $2 $3_time_c$4 $4 "${@:5}" | tail -1); log=logs/timings/$1__$2__$3__c${4}__r$rep.log
  cp logs/$1__$2__$3_time_c$4.log $log; echo "$rep $line"
  after=$(others); if awk -v x=$after 'BEGIN{exit !(x > .5)}'; then echo "  not kept: other processes use $after CPUs"; t "$@"; return; fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $rep $1 $2 $3 $4 $(cut -f5-8 <<< "$line") $load $log >> $raw
}
o() { echo "out/$1/$2__$3_time_c$4.tsv.gz"; }

for s in T1 T2 T3; do for n in 4 8 16 24; do few $s $n; done; done; for s in C1 C2; do few $s 16; few $s 40; done
for rep in $(seq $reps); do
  for T in T1 T2 T3; do
    case $T in T1) a=8 b=24;; *) a=4 b=8;; esac                         # genes for the per-gene tools on 1 and 8 cores
    e=$T; [ $T = T1 ] || e=${T}_g16                                     # GEMMA: one eigen-decomposition for all genes
    for c in 1 8; do [ $c = 1 ] && g=${T}_g$a || g=${T}_g$b
      for k in default grm; do
        t $T suez $k $c Rscript scripts/run_suez.R $T $k $c $(o $T suez $k $c)
        [ $k$c = grm8 ] && continue                                      # per-gene tools: every kernel is a dense matrix, same cost
        t $e gemma wald_$k $c Rscript scripts/run_gemma.R $e $c $(o $e gemma wald_$k $c) $k none all
        t $g fastlmm single_$k $c $FP scripts/run_fastlmm.py $g single $c $(o $g fastlmm single_$k $c) $k none all
        m=direct; [ $k = grm ] && m=direct_grm
        t $g mmqtl $m $c Rscript scripts/run_mmqtl.R $g $m $c $(o $g mmqtl $m $c) chrom
      done
      t $g mmqtl native $c Rscript scripts/run_mmqtl.R $g native $c $(o $g mmqtl native $c) chrom
      t $g mmqtl public_dak_native $c Rscript scripts/run_mmqtl_public.R $g dak native $c $(o $g mmqtl public_dak_native $c)
      t $g mmqtl public_dak_direct $c Rscript scripts/run_mmqtl_public.R $g dak direct $c $(o $g mmqtl public_dak_direct $c)
      t $T qtltools mean $c bash -c "Rscript scripts/prep_lm.R $T mean && CHUNKS=$c bash scripts/run_qtltools.sh $T mean"
      t $T tensorqtl mean $c bash -c "Rscript scripts/prep_lm.R $T mean && $TP scripts/run_tensorqtl.py $T mean $c"
      t ${T}_g24 reference lme4 $c Rscript scripts/run_reference.R ${T}_g24 lme4 $c $(o ${T}_g24 reference lme4 $c) 10
    done
  done
  for r in learned learned_loose; do t T1 suez $r 1 Rscript scripts/run_suez.R T1 $r 1 $(o T1 suez $r 1); done
  for c in 1 8; do [ $c = 1 ] && n=16 || n=40
    t C1_g$n saigeqtl cell $c Rscript scripts/run_saigeqtl.R C1_g$n cell $c $(o C1_g$n saigeqtl cell $c) all
    t C2_g$n saigeqtl castie $c Rscript scripts/run_saigeqtl.R C2_g$n castie $c $(o C2_g$n saigeqtl castie $c) all
    t C1_g$n reference glmer $c Rscript scripts/run_reference.R C1_g$n glmer $c $(o C1_g$n reference glmer $c) 1
    for s in C1 C2; do t $s suez cell $c Rscript scripts/run_suez.R $s default $c $(o $s suez cell $c)
      t $s suez pb $c Rscript scripts/run_suez.R $s default $c $(o $s suez pb $c) pb; done
    for s in LA2_one LA3_one; do t $s suez la $c Rscript scripts/run_la.R $s suez all cov $c $(o $s suez la $c)
      t $s tractor la $c Rscript scripts/run_la.R $s tractor all cov $c $(o $s tractor la $c) $n; done
  done
  [ $rep = 1 ] && [[ tractor_speed =~ $pat ]] && wait_idle && Rscript scripts/tractor_speed.R | tee logs/timings/tractor_speed__r$rep.log
done
rep=1; for r in learned learned_loose; do t T2 suez $r 1 Rscript scripts/run_suez.R T2 $r 1 $(o T2 suez $r 1); done
echo "all timings done"
