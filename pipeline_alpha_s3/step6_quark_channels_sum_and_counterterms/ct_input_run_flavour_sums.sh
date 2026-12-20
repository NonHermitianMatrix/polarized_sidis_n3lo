#!/bin/bash
# ct_input_run_flavour_sums.sh (2026-12-19, notes 245(h)): chain tags (x426), reweighted map (x210q), K of the flavour sums qall, allq (x212q) -> K1fc_q.m
module load mathematica/15.0
W=/u/scratch/r/rushil/detector_test/nnlo; cd $W
for s in x426_tag1 x210q_mapq x212q_K1q; do WolframKernel -noprompt -script $s.wls > logs_x01/$s.log 2>&1 || { echo "$s failed"; tail -5 logs_x01/$s.log; exit 1; }; tail -2 logs_x01/$s.log; done
