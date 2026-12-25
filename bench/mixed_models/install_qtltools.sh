#!/bin/bash
# ---- Mixed-model benchmark: build QTLtools ---------------------------------------
# Makes: the QTLtools binary, compiled from its official repository (it is not on bioconda or conda-forge).
# Inputs:  github.com/qtltools/qtltools at the commit below (last commit of the default branch, reports version 1.3.1);
#          libraries and compiler from conda-forge/bioconda; libRmath from the R source on CRAN.
# Outputs: tools/qtltools_src/bin/QTLtools, tools/qtltools_env (conda), tools/rmath; log on the screen.
# How to run (on the server, in tmux, about 10 min):
#   bash /path/to/suez_bench/scripts/install_qtltools.sh > /path/to/suez_bench/logs/install_qtltools.log 2>&1
# ---------------------------------------------------------------------------------
set -eo pipefail
T=/path/to/suez_bench/tools; E=$T/qtltools_env; cd $T
export CONDA_PKGS_DIRS=$T/qtltools_pkgs R_MAKEVARS_USER=/dev/null
[ -d $E ] || ~/miniforge3/bin/mamba create -y -q -p $E --override-channels -c conda-forge -c bioconda \
  gxx_linux-64=12 gfortran_linux-64=12 libboost-devel=1.82 htslib gsl zlib bzip2 xz libcurl pcre2 icu make
export PATH=$E/bin:$PATH; CXX=$E/bin/x86_64-conda-linux-gnu-g++
if [ ! -f rmath/libRmath.a ]; then
  mkdir -p rmath; cd rmath; curl -sSfLO https://cran.r-project.org/src/base/R-4/R-4.4.3.tar.gz; tar xzf R-4.4.3.tar.gz; cd R-4.4.3
  ./configure CC=$E/bin/x86_64-conda-linux-gnu-gcc CXX=$CXX FC=$E/bin/x86_64-conda-linux-gnu-gfortran CFLAGS=-O2 \
    CPPFLAGS=-I$E/include LDFLAGS="-L$E/lib -Wl,-rpath,$E/lib" --with-x=no --with-readline=no --with-recommended-packages=no --disable-java --disable-nls
  make -C src/include; make -C src/nmath/standalone static
  cp src/nmath/standalone/libRmath.a src/include/Rmath.h ..; cd $T
fi
[ -d qtltools_src ] || git clone -q https://github.com/qtltools/qtltools qtltools_src
cd qtltools_src; git checkout -q 6e49f85f20c9f15044ae8c3399e9c22064cd16ce; mkdir -p obj bin
# shared libraries with rpath in place of the static .a files the Makefile expects; -O3 is the Makefile's own
make -j2 CXX="$CXX -std=c++14" RMATH_INC=$T/rmath HTSLD_INC=$E/include BOOST_INC=$E/include \
  LIB_FILES="$T/rmath/libRmath.a -L$E/lib -Wl,-rpath,$E/lib -lhts -lboost_iostreams -lboost_program_options"
bin/QTLtools 2>&1 | head -12 || true
