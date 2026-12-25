#!/bin/bash
# ---- Mixed-model benchmark: optimised suez builds -------------------------------
# Makes: suez 0.6.0 (lib/cur) and ff302c3 (lib/ff302c3) compiled with R's default "-g -O2". A ~/.R/Makevars that sets
#   CXX17FLAGS drops -O2 without a message (step 2 of G2_icc60, 4 cores: 39.1 s without -O2, 4.0 s with it); R_MAKEVARS_USER replaces that file for these builds only.
# Inputs:  repo/, src_old/ (not changed: the build uses copies without object files).
# Outputs: lib/cur/suez, lib/ff302c3/suez, build/, logs/rebuild_{cur,ff302c3}.log, logs/rebuild.txt.
# How to run (on the server): bash /path/to/suez_bench/scripts/rebuild_suez.sh
# ---------------------------------------------------------------------------------
cd /path/to/suez_bench || exit 1; mkdir -p build
echo 'CXX17FLAGS = -g -O2 -Wno-ignored-attributes -Wno-deprecated-declarations' > build/Makevars
export R_MAKEVARS_USER=$PWD/build/Makevars MAKEFLAGS=-j3
for x in cur:repo ff302c3:src_old; do
  l=${x%%:*}; rsync -a --exclude='*.o' --exclude='*.so' --exclude=.git --exclude=/bench ${x#*:}/ build/$l/
  R CMD INSTALL --no-docs --library=lib/$l build/$l > logs/rebuild_$l.log 2>&1; echo "$l exit $? $(date +%T)" >> logs/rebuild.txt
done
