#!/bin/bash
# Makes: new conda environments for GEMMA (bioconda) and FaST-LMM (pip), nothing outside /path/to/suez_bench.
# Inputs:  none (bioconda, conda-forge, PyPI, GitHub). Got GEMMA 0.98.5 and fastlmm 1.1.0, pysnptools 1.1.0, numpy 2.4.6, scipy 1.17.1.
# Outputs: tools/gemma_fastlmm/{gemma,fastlmm} and src/ (sources, for reading).
# How to run (on the server): bash scripts/install_gemma_fastlmm.sh > logs/gemma_fastlmm_install.log 2>&1
T=/path/to/suez_bench/tools/gemma_fastlmm; cd $T
export CONDA_PKGS_DIRS=$T/pkgs PIP_CACHE_DIR=$T/pip TMPDIR=$T/tmp; mkdir -p tmp src
mamba create -y -p $T/gemma --override-channels -c conda-forge -c bioconda gemma; echo "gemma rc $?"
mamba create -y -p $T/fastlmm --override-channels -c conda-forge python=3.11 pip; echo "py rc $?"
$T/fastlmm/bin/python -m pip install fastlmm; echo "fastlmm rc $?"
$T/fastlmm/bin/python -m pip freeze
[ -d src/GEMMA ] || git clone -q https://github.com/genetics-statistics/GEMMA src/GEMMA
[ -d src/FaST-LMM ] || git clone -q --depth 1 https://github.com/fastlmm/FaST-LMM src/FaST-LMM
$T/gemma/bin/gemma | head -5; git -C src/GEMMA log -1 --format=%H; git -C src/GEMMA tag | tail -5; git -C src/FaST-LMM log -1 --format=%H
echo ALLDONE
