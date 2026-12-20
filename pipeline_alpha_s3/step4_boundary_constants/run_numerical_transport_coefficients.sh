#!/bin/bash
# run_numerical_transport_coefficients.sh: numbers of the transport coefficients used by keyval/vc (numerical_transport_coefficients_for_store.wls), 16 processes
cd /u/scratch/r/rushil/detector_test/nnlo; module load mathematica/15.0
seq 0 15 | xargs -P 16 -I{} sh -c 'WolframKernel -noprompt -script numerical_transport_coefficients_for_store.wls {} 16 holonomic_box_values_v2.m > logs_x188/num_{}.log 2>&1'
