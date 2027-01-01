#!/bin/bash
# run_lower_order_integrands_linear_gluon.sh: Runs the next two scripts.
# run_lower_order_integrands_linear_gluon.sh <ch> <LI|LO>: raw one-loop integrands (one_loop_integrand_linear_gluon) and, for gq / qg, raw Born integrands (born_integrand_linear_gluon) of one
# linear-gluon block (notes 245(i), class 4), as run_one_loop_diagrams_and_integrands.sh / x83b_job.sh
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; ch=$1; sp=$2
E40_CH=$ch X81_SPIN=$sp WolframKernel -noprompt -script one_loop_integrand_linear_gluon.wls > logs_x01/y20/raw1_${ch}_$sp.log 2>&1; tail -1 logs_x01/y20/raw1_${ch}_$sp.log
if [ -s ../as3_step0/e52_amps0_$ch.m ]; then
  E40_CH=$ch X81_SPIN=$sp WolframKernel -noprompt -script born_integrand_linear_gluon.wls > logs_x01/y20/raw0_${ch}_$sp.log 2>&1; tail -1 logs_x01/y20/raw0_${ch}_$sp.log; fi
