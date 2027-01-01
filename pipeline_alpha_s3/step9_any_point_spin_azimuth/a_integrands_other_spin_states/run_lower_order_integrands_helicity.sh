#!/bin/bash
# run_lower_order_integrands_helicity.sh: Runs the next two scripts.
# run_lower_order_integrands_helicity.sh <ch>: raw one-loop integrands (one_loop_integrand_helicity) and, for qq / gq / qg, raw Born integrands (born_integrand_helicity) of the helicity block HH, as run_lower_order_integrands_linear_gluon.sh
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; ch=$1
E40_CH=$ch X81_SPIN=HH WolframKernel -noprompt -script one_loop_integrand_helicity.wls > logs_x01/y30/raw1_${ch}_HH.log 2>&1; tail -1 logs_x01/y30/raw1_${ch}_HH.log
f=../as3_step0/e52_amps0_$ch.m; [ $ch = qq ] && f=../as3_step0/e52_amps0.m
if [ -s $f ]; then
  E40_CH=$ch X81_SPIN=HH WolframKernel -noprompt -script born_integrand_helicity.wls > logs_x01/y30/raw0_${ch}_HH.log 2>&1; tail -1 logs_x01/y30/raw0_${ch}_HH.log; fi
