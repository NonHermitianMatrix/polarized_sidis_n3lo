#!/bin/bash
# run_one_loop_integrands_todd.sh: One-loop integrands of gq and qg for the T-odd terms, and their reduction.
# run_one_loop_integrands_todd.sh: one-loop raw integrands of the mirror-reduced insertion HM (gq, qg; one_loop_integrand_todd), map + Kira (run_one_loop_any_set.sh, out HMc)
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
for ch in gq qg; do E40_CH=$ch X81_SPIN=HM WolframKernel -noprompt -script one_loop_integrand_todd.wls > logs_x01/y30/raw1_${ch}_HM.log 2>&1 & done; wait
tail -1 logs_x01/y30/raw1_gq_HM.log; tail -1 logs_x01/y30/raw1_qg_HM.log
bash run_one_loop_any_set.sh HMc gq_HM qg_HM
