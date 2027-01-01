#!/bin/bash
# check_gauge_parameter_transport.sh om <list> (2026-12-19, notes item 244(av)) = the om stage of x253_wiy.sh for the gauge-parameter records (tag _xi):
# map_coefficients_to_production_masters maps K (Kfam_g/<fam>_xi_sl.m) onto the production masters at s23 = 1/3 and certifies; then transport_gluon_channels tag=xi.
R=/path/to/workdir/detector_test/nnlo; T=logs_x01/family_lists
module load mathematica/15.0; cd $R || exit 1
i=${SLURM_ARRAY_TASK_ID:-0}
IFS='|' read F SUF TF G264 DIG < <(sed -n "${i}p" $2)
[ -n "$F" ] && [ -n "$TF" ] && [ -n "$DIG" ] || { echo "list line missing"; exit 2; }
[ -s Kfam_g/${F}_xi_sl.m ] || { echo "$F: reduction not finished"; exit 3; }
WolframKernel -noprompt -script map_coefficients_to_production_masters.wls $F _xi _xiK 1/3 | tee $T/x246y_xi_$F.out
tr -d '"' < $T/x246y_xi_$F.out | grep -q 'keys with coefficients on other masters 0;' || { echo "$F: coefficients on masters with a cut outside the production list"; exit 4; }
WolframKernel -noprompt -script transport_gluon_channels.wls $F $SUF '{1/3}' 96 $DIG 40 from=$TF kfile=Kfam_g/${F}_xiK_sl.m tag=xi $G264
