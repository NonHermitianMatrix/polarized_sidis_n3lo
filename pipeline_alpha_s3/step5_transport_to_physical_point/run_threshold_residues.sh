#!/bin/bash
# run_threshold_residues.sh (= x239c_job.sh with threshold_residues.wls) <P> <F1> <F2> ...: threshold residues (threshold_residues.wls) for the given families, P at a time; suffix as x206b_sum
# (_slnb if Kfam/F_sl_nb.m exists, else _sl); families without a transport result for that suffix are skipped.
cd /u/scratch/r/rushil/detector_test/nnlo; module load mathematica/15.0
P=$1; shift
for F in "$@"; do suf=_sl; [ -e Kfam/${F}_sl_nb.m ] && suf=_slnb; [ -e Kfam/${F}${suf}_tr200.m ] && echo "$F $suf"; done | \
  xargs -P $P -L 1 sh -c 'WolframKernel -noprompt -script threshold_residues.wls $0 $1 > logs_x01/x239_$0.log 2>&1'
