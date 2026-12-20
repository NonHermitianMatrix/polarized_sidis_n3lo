#!/bin/bash
# run_gauge_and_transport.sh <fam> (2026-12-17, notes item 244(ab)): after x322_step4.sh: the gauge x264 (removes confluent apparent points; identity
# if there are none), then x200v at 240 digits with it (tag g264); the result is installed as production Kfam/<fam>_sl_tr200.m (cp -n).
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo; F=$1
[ -s Kfam/${F}_sl_c166q.m ] || { echo "$F: no c166q"; exit 2; }
WolframKernel -noprompt -script remove_apparent_singularities_gauge.wls $F > logs_x01/x264_$F.log 2>&1 || { echo "$F: x264 exit $?"; tr -d '"' < logs_x01/x264_$F.log | tail -3; exit 3; }
tr -d '"' < logs_x01/x264_$F.log | grep "confluent factors" | cut -c1-300
WolframKernel -noprompt -script transport_quark_channels_v1.wls $F _sl "{1/3}" 96 240 40 tag=g264 g264 > logs_x01/x200v_${F}_g264.log 2>&1
[ -s Kfam/${F}_sl_tr200.m.g264 ] || { echo "$F: no transport"; tail -3 logs_x01/x200v_${F}_g264.log; exit 4; }
tr -d '"' < logs_x01/x200v_${F}_g264.log | grep -a "relative per column\|omega" | tail -4 | cut -c1-300
cp -n Kfam/${F}_sl_tr200.m.g264 Kfam/${F}_sl_tr200.m && echo "$F: installed tr200"
