#!/bin/bash
# ---- Mixed-model benchmark: hardware and versions ---------------------------------
# Makes: the description of the machine and of the version of every tool, without host or user names.
# Inputs:  lib/fix, src_fix, tools/. Outputs: results/environment.txt
# How to run (on the server, from /path/to/suez_bench): bash scripts/environment.sh
# ---------------------------------------------------------------------------------
set -u; cd /path/to/suez_bench || exit 1; export TZ=UTC
FE=tools/gemma_fastlmm/fastlmm/bin/python; TE=$HOME/miniforge3/envs/tensorqtl/bin/python
pyv() { "$1" -c 'import sys, importlib.metadata as m; print("Python", sys.version.split()[0], *[p + " " + m.version(p) for p in sys.argv[1:]], sep=", ")' "${@:2}"; }
{
  echo "== Machine"
  lscpu | grep -E '^(Model name|CPU\(s\)|Thread|Core|L3|Virtualization type|Hypervisor)' | sed 's/  */ /g'
  awk '/MemTotal/{printf "RAM %.0f GB\n", $2/1048576}' /proc/meminfo; grep -h PRETTY /etc/os-release; echo "Linux $(uname -r)"
  echo "A virtual machine in the cloud; the 8 CPUs are 4 physical cores with 2 threads each. No GPU."
  echo; echo "== suez"
  echo "suez 0.6.0, commit 65bb05f (lib/fix); before the fix: lib/cur, commit e3ac4db, see suez_before_after_fix.tsv"
  g++ --version | head -1; echo "compiled with -O2 (a Makevars of the account had removed R's default -O2)"
  Rscript -e 'cat(R.version.string, "\n"); s = La_library(); cat("BLAS/LAPACK:", basename(s), La_version(), "\n"); for (p in c("suez", "rstan", "StanHeaders", "RcppEigen", "Rcpp", "RcppArmadillo", "data.table", "doMC", "lme4", "lmerTest", "pbkrtest", "readr", "limma", "genio", "peer")) cat(p, tryCatch(as.character(packageVersion(p, lib.loc = c("lib/fix", .libPaths()))), error = function(e) "not installed"), "\n")' 2>/dev/null
  echo; echo "== Other tools"
  echo "mmQTL 1.5.0 (MMQTL26), md5 $(md5sum < tools/mmqtl/MMQTL26 | cut -c1-32)"
  echo "mmQTL of github.com/RajLabMSSM/mmQTL-pipeline 3ea1ee0: MMQTL26_DAK md5 $(md5sum < tools/mmqtl/public_3ea1ee0/scripts/MMQTL26_DAK | cut -c1-32), MMQTL26a md5 $(md5sum < tools/mmqtl/public_3ea1ee0/scripts/MMQTL26a | cut -c1-32)"
  tools/gemma_fastlmm/gemma/bin/gemma 2>&1 | grep -m1 GEMMA
  echo "FaST-LMM: $(pyv $FE fastlmm pysnptools numpy scipy)"
  echo "tensorQTL (CPU): $(pyv $TE tensorqtl torch numpy pandas)"
  echo "QTLtools $(tools/qtltools_src/bin/QTLtools --version 2>&1 | sed -n 's/.*Version : //p' | head -1)"
  echo "SAIGE-QTL 0.3.6.1, image wzhou88/saigeqtl:latest, md5 of the .sif $(md5sum < tools/saigeqtl/saigeqtl.sif | cut -c1-32)"
  echo "CASTIE 0.2.5.9, image yijia0802/castie:Latest, md5 of the .sif $(md5sum < tools/saigeqtl/castie.sif | cut -c1-32)"
  echo "Tractor run_tractor.R 1.4.0, commit $(git -C tools/Tractor rev-parse --short HEAD)"
  singularity --version; plink --version 2>/dev/null; plink2 --version 2>/dev/null
  echo; echo "Threads in run_timings.sh: OMP, OPENBLAS and MKL = 1; tensorQTL: torch threads = cores."
} > results/environment.txt
if grep -n -i -e "$USER" -e "$(hostname -s)" results/environment.txt; then echo "names left in environment.txt"; exit 1; fi
