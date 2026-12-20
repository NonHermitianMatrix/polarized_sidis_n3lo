#!/bin/bash
# run_canonical_frame_late_families.sh <fam> <old frame job id> (2026-12-17, notes item 244(ac)): the family frame with x152g_gframe (reduced fractions and
# valuations, no partial fractions; same rational frame as x152e) for a family whose x152e frame job (x205p_frame.sh) is still in its
# partial-fraction stages.  On success the superseded x152e job is cancelled by its id, then the depth K (x205_depth).
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo; F=$1; old=$2; L=logs_x01/x152g_${F}_sl.log
[ -s Kfam/${F}_sl_gframe.m ] && { echo "$F: frame already there"; exit 0; }
WolframKernel -noprompt -script canonical_frame_per_family.wls $F _sl > $L 2>&1; rc=$?
tr -d '"' < $L | grep -v "^$" | tail -3
[ $rc = 0 ] && tr -d '"' < $L | grep -q "final check at 3 rational points (s23, eps): True" || { echo "$F: x152g exit $rc, x152e job $old kept"; exit 3; }
scancel $old; sleep 20
[ -s Kfam/${F}_sl_gframe.m ] || { echo "$F: no frame file"; exit 4; }
WolframKernel -noprompt -script needed_eps_order_per_family.wls $F _sl | tr -d '"' | tee -a logs_x01/x205_$F.log | grep "^K = "
