#!/bin/bash
# run_counterterm_one_loop_part_gluon_channels.sh (2026-12-19, notes 245(h)): omega_1 part of the gluon-channel counterterms (x221g) -> ct1g.m
module load mathematica/15.0
cd /u/scratch/r/rushil/detector_test/nnlo
WolframKernel -noprompt -script counterterm_one_loop_part_gluon_channels.wls > logs_x01/x221g.log 2>&1; echo "x221g exit $?"; tail -12 logs_x01/x221g.log | cut -c1-400
