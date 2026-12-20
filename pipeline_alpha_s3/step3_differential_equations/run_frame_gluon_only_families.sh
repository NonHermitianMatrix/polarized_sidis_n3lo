#!/bin/bash
# run_frame_gluon_only_families.sh <fam> (2026-12-19, notes 245(i)) = run_canonical_frame_late_families.sh without the cancel of an old job: block eps-forms (x113_gblock, as x205p),
# frame x152g_gframe, depth K (x205_depth) -> logs_x01/x205_<fam>.log (read by run_boundary_constants.sh).
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo; F=$1; L=logs_x01/x152g_${F}_sl.log
[ -s Kfam/${F}_sl_gframe.m ] && { echo "$F: frame already there"; exit 0; }
[ -s Kfam/${F}_sl_gblk.m ] || WolframKernel -noprompt -script eps_form_per_block.wls $F _sl > logs_x01/x113g_$F.log 2>&1
WolframKernel -noprompt -script canonical_frame_per_family.wls $F _sl > $L 2>&1; rc=$?
tr -d '"' < $L | grep -v "^$" | tail -3
[ $rc = 0 ] && tr -d '"' < $L | grep -q "final check at 3 rational points (s23, eps): True" || { echo "$F: x152g exit $rc"; exit 3; }
WolframKernel -noprompt -script needed_eps_order_per_family.wls $F _sl | tr -d '"' | tee -a logs_x01/x205_$F.log | grep "^K = "
