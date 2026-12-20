#!/bin/bash
# run_one_loop_diagrams_and_integrands.sh <ch>: notes item 242, one-loop amplitudes (e51_gen1) then the raw one-loop integrands (x83_raw1, UU) of channel <ch>
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/as3_step0; ch=$1
f=e51_amps1_$ch.m; [ $ch = qq ] && f=e51_amps1.m
[ -s $f ] || E40_CH=$ch WolframKernel -noprompt -script generate_one_loop_diagrams.wls > ../nnlo/logs_x01/e51_$ch.log 2>&1
grep -h "PASS: e51\|FAIL\|with a physical" ../nnlo/logs_x01/e51_$ch.log
cd ../nnlo; E40_CH=$ch X81_SPIN=UU WolframKernel -noprompt -script one_loop_integrand_per_diagram.wls > logs_x01/x83_$ch.log 2>&1
tail -2 logs_x01/x83_$ch.log
