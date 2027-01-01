#!/bin/bash
# run_sums_and_hats.sh
#
# Steps 6 to 8 at the base point s = 3, t = -1/2, s23 = 1/3, after the transport (step 5) of all families and the counterterm
# lines: sum over the families, check that the poles in eps cancel against the counterterm, F1 and F2 of every channel.
# Output: hats_as3_all_clean.m (compare with results/alpha_s3/final_hats_alpha_s3_all_channels.m).
#
# Use:  sbatch -c 2 --mem=64G -t 8:00:00 run_sums_and_hats.sh
cd /path/to/workdir/detector_test/nnlo || exit 1
module load mathematica/15.0; mkdir -p logs_x01
math() { WolframKernel -noprompt -script "$@"; }
step() { echo "$(date +%T) $*"; }

step "quark channels: sum, units, poles, hats"
math sum_families_quark_channels.wls 1/3 sum206_v10.m none v240 F21,F37 > logs_x01/sum_quark.log 2>&1 &&
math convert_sum_to_counterterm_units.wls sum206_v10.m sum206_v10_lc.m > logs_x01/units_quark.log 2>&1 || { step "stopped"; exit 1; }
math pole_cancellation_check.wls sum206_v10_lc.m > logs_x01/poles_quark.log 2>&1
math quark_channel_hats.wls sum206_v10_lc.m > logs_x01/hats_quark.log 2>&1 || { step "stopped"; exit 1; }
step "gluon channels: sum, poles, hats"
math sum_families_gluon_channels.wls sumg2.m > logs_x01/sum_gluon.log 2>&1 &&
math gluon_counterterms_and_hats.wls sumg2.m 1 > logs_x01/hats_gluon.log 2>&1 || { step "stopped"; exit 1; }
step "all channels"
math final_hats_all_channels.wls > logs_x01/hats_all.log 2>&1 || { step "stopped"; exit 1; }
step "done"
