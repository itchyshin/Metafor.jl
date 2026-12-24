#!/bin/bash
# jl-merge-p100: paths-off rerun of the six p100 lanes. usage: run_off.sh <cfg dir> <VAR>   (VAR set to 0)
M=/Users/z3437171/local-scratch/lanes/jl-merge-p100; CFG=$1; VAR=$2
ENVP="/Users/z3437171/Dropbox/Github Local/metafor-py/planning/w5/jl-numderiv-postfix-13dec/env-scratch"
unset METAFOR_MV_VECLIB METAFOR_GLMM_VECLIB METAFOR_LS_VECLIB METAFOR_SEL_VECLIB
export $VAR=0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 JULIA_NUM_THREADS=2 JULIA_PKG_OFFLINE=true R_LIBS_SITE= R_LIBS=/Users/z3437171/metafor-work/Rlib-5.3-4 LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH=$M/$CFG JF_SRC=/Users/z3437171/local-scratch/lanes/jl-p100-a/clone/src/Metafor.jl CLONE=/Users/z3437171/local-scratch/lanes/jl-p100-a/clone
run() { K=$1; shift; cd $M/$CFG/$K || return; for sc in "$@"; do t0=$(date +%s)
  if [[ $sc == *.jl ]]; then /Users/z3437171/.juliaup/bin/julia --startup-file=no --project="$ENVP" $sc > off-$sc.log 2>&1; rc=$?; else python3 -B $sc > off-$sc.log 2>&1; rc=$?; fi
  echo "$CFG $VAR=0 $K $sc rc=$rc $(( $(date +%s) - t0 ))s" >> $M/RUN-OFF.txt; [ $rc -ne 0 ] && break; done; }
run rc4 run-jl-w2-result-classes.jl compare-jl-w2-result-classes.py
run mathelp run-jl-matrix-helpers.jl
run reporter run-jl-w2-text-formula-utils-r2.jl
run objects run-jl-w2-summary-sel-matreg-objects.jl
run listcoerc run-jl-w2-listrma-coercion-thin.jl
run fits run-jl-fits.jl
echo "$CFG done" >> $M/RUN-OFF.txt
