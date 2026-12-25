#!/bin/bash
# ---- Mixed-model benchmark: QTLtools ----------------------------------------------
# Makes: QTLtools cis results for one scenario and mode, in the common format, and a gene-level permutation pass.
#   QTLtools is a linear regression: no random effect for repeated samples, no genotype x condition interaction. p_int is
#   filled only in mode mean, where the interaction is an ordinary eQTL of a within-donor contrast (see prep_lm.R).
#   With --cov, QTLtools cis removes the covariates from the phenotype but not from the genotype, and the nominal p uses n - 2
#   degrees of freedom: its results then differ from lm and tensorQTL (check_lm_tools.R). They are reported as it gives them.
# Inputs:  in_lm/<scenario>/<mode>/ (prep_lm.R); tools/qtltools_src/bin/QTLtools (install_qtltools.sh).
# Outputs: nominal: OUT (set by timed.sh; default out/<scenario>/qtltools__<mode>.tsv.gz): gene, snp, beta, se, p, p_int
#          perm:    out/<scenario>/perm/qtltools__<mode>.tsv.gz: gene, snp (best), p_nominal, p_perm, p_beta (1,000
#                   permutations, seed 1, beta approximation; eQTL phenotype only)
# How to run (on the server, from /path/to/suez_bench):
#   bash scripts/timed.sh <scenario> qtltools <mode> 1 bash scripts/run_qtltools.sh <scenario> <mode>
#   bash scripts/run_qtltools.sh <scenario> <mode> perm
# QTLtools uses one thread; CHUNKS=8 in the environment runs its --chunk 1..8 in parallel (nominal pass, run_timings.sh).
# ---------------------------------------------------------------------------------
set -eo pipefail
sc=$1 mode=$2 what=${3:-nominal}; I=in_lm/$sc/$mode; Q=tools/qtltools_src/bin/QTLtools; w=$(mktemp -d in_lm/tmp.XXXXXX); trap 'rm -rf $w' EXIT
OUT=${OUT:-out/$sc/qtltools__$mode.tsv.gz}
cis() {                                                      # phenotype name, output, options
  local c=""; [ -f $I/$1.cov ] && c="--cov $I/$1.cov"
  set -- $2 --vcf $I/geno.vcf.gz --bed $I/$1.bed.gz $c --window 100000 "${@:3}"
  $Q cis "${@:2}" --chunk 0 1 --out $1.head                                        # QTLtools writes the header only as chunk 0
  if [ ${CHUNKS:-1} = 1 ]; then $Q cis "${@:2}" --out $1.body; else
    local p=() k; for k in $(seq $CHUNKS); do $Q cis "${@:2}" --chunk $k $CHUNKS --out $1.b$k & p+=($!); done; for k in "${p[@]}"; do wait $k; done
    for k in $(seq $CHUNKS); do cat $1.b$k; rm $1.b$k; done > $1.body
  fi
  cat $1.head $1.body > $1; rm $1.head $1.body
}
if [ $what = perm ]; then
  mkdir -p out/$sc/perm; cis eqtl $w/p --permute 1000 --seed 1
  awk -v OFS='\t' 'NR==1{for(i=1;i<=NF;i++) k[$i]=i; print "gene","snp","p_nominal","p_perm","p_beta"; next}
    {print $k["phe_id"],$k["var_id"],$k["nom_pval"],$k["adj_emp_pval"],$k["adj_beta_pval"]}' $w/p | gzip > out/$sc/perm/qtltools__$mode.tsv.gz
  exit
fi
t0=$(date +%s.%N); cis eqtl $w/eqtl --nominal 1 --std-err; m=0
for b in $I/int*.bed.gz; do [ -f $b ] || continue; m=$((m + 1)); n=$(basename $b .bed.gz); cis $n $w/$n --nominal 1 --std-err; done
echo "qtltools_s $(date +%s.%N | awk -v a=$t0 '{printf "%.2f", $1 - a}')"
# interaction files first (smallest p x number of contrasts), then the eQTL file
awk -v OFS='\t' -v m=$m 'FNR==1{f++; for(i=1;i<=NF;i++) k[$i]=i; if(f==m+1) print "gene","snp","beta","se","p","p_int"; next}
  {id=$k["phe_id"] OFS $k["var_id"]; p=$k["nom_pval"]}
  f<=m{if(!(id in q) || p+0<q[id]+0) q[id]=p; next}
  {x="NA"; if(m==1) x=q[id]; if(m>1){x=q[id]*m; if(x>1) x=1}; print id,$k["slope"],$k["slope_se"],p,x}' $(ls $w/int* 2>/dev/null) $w/eqtl | gzip > $OUT
