#!/bin/bash
# ---- Mixed-model benchmark: timing wrapper --------------------------------------
# Makes: runs one tool command and records its wall time and peak memory, the same way for every tool.
# Inputs:  a command that writes OUT = out/<scenario>/<tool>__<mode>.tsv.gz (gene, snp, beta, se, p, p_int); the
#          command sees OUT in its environment.
# Outputs: one line in out/runs.tsv (scenario, tool, mode, cores, wall_s, peak_rss_mb, n_tests, status; a rerun adds a
#          line, the last one counts); logs/<scenario>__<tool>__<mode>.log and .time (/usr/bin/time -v).
#          peak_rss_mb = the larger of GNU time's maximum RSS (one process) and the summed PSS of all processes of
#          the command, sampled every 0.5 s, so that forked workers are counted and shared pages are not counted twice.
# How to run (on the server, from /path/to/suez_bench):
#   bash scripts/timed.sh <scenario> <tool> <mode> <cores> <command ...>
# ---------------------------------------------------------------------------------
cd /path/to/suez_bench || exit 1
sc=$1 tool=$2 mode=$3 cores=$4; shift 4
mkdir -p out/$sc logs; export OUT=out/$sc/${tool}__$mode.tsv.gz; log=logs/${sc}__${tool}__$mode
[ -f "$OUT" ] && mv "$OUT" "$OUT.prev"          # a failed rerun must not leave the old result as if it were new
setsid /usr/bin/time -v -o $log.time "$@" > $log.log 2>&1 < /dev/null &
pid=$!; peak=0
while kill -0 $pid 2>/dev/null; do
  s=$(for q in $(pgrep -s $pid); do cat /proc/$q/smaps_rollup 2>/dev/null; done | awk '/^Pss:/{s+=$2} END{print s+0}')
  [ "$s" -gt "$peak" ] && peak=$s
  sleep 0.5
done
wait $pid; rc=$?
rss=$(awk -F': ' '/Maximum resident/{print $2}' $log.time); [ "${rss:-0}" -gt "$peak" ] && peak=$rss
wall=$(awk '/Elapsed/{n=split($NF,t,":"); s=0; for(i=1;i<=n;i++) s=s*60+t[i]; print s}' $log.time)
n=0; [ $rc = 0 ] && [ -f "$OUT" ] && n=$(($(zcat "$OUT" | wc -l) - 1))
status=ok; [ $rc != 0 ] && status=fail_$rc; [ $rc = 0 ] && [ "$n" -le 0 ] && status=no_output
( flock 9; [ -s out/runs.tsv ] || printf 'scenario\ttool\tmode\tcores\twall_s\tpeak_rss_mb\tn_tests\tstatus\n' > out/runs.tsv
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $sc $tool $mode $cores $wall $((peak / 1024)) $n $status | tee -a out/runs.tsv ) 9> out/.lock
[ $status = ok ]
