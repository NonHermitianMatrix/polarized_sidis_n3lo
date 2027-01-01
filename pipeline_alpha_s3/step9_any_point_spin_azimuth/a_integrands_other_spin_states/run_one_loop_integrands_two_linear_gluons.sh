#!/bin/bash
# run_one_loop_integrands_two_linear_gluons.sh: Runs the next script.
# run_one_loop_integrands_two_linear_gluons.sh <L22|L33>: raw one-loop integrands of the channel gg for a linear-linear block (one_loop_integrand_two_linear_gluons.wls), as run_lower_order_integrands_linear_gluon.sh
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
E40_CH=gg X81_SPIN=$1 WolframKernel -noprompt -script one_loop_integrand_two_linear_gluons.wls > logs_x01/y20/raw1_gg_$1.log 2>&1; tail -1 logs_x01/y20/raw1_gg_$1.log
