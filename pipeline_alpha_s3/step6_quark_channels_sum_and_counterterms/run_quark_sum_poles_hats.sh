#!/bin/bash
# run_quark_sum_poles_hats.sh (2026-12-19, notes 244(ba)): quark sum, units, pole check, hats, family table with the J2-fixed F12/F16/F26 (v10).
R=/u/scratch/r/rushil/detector_test/nnlo; module load mathematica/15.0; cd $R || exit 1
WolframKernel -noprompt -script sum_families_quark_channels.wls 1/3 sum206_v10.m none v240 F21,F37 && WolframKernel -noprompt -script convert_sum_to_counterterm_units.wls sum206_v10.m sum206_v10_lc.m > logs_x01/x206h_v10.log 2>&1 && WolframKernel -noprompt -script pole_cancellation_check.wls sum206_v10_lc.m > logs_x01/x231c_v10lc.log 2>&1; WolframKernel -noprompt -script quark_channel_hats.wls sum206_v10_lc.m > logs_x01/x238c_v10lc.log 2>&1; WolframKernel -noprompt -script contribution_per_family.wls 0 > logs_x01/x316_nf0_v10.log 2>&1
echo x415 done
