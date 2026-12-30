#!/bin/bash
# y112c_node.sh <list of s23 values, one per line> <tag prefix> <boundary file in Kfam for the constants> (2026-12-26) = y112b_node.sh
# with y112c_transport.wls: array task i = masters of F12 per class at (s, t) = (3, -1/2) and s23 = i-th value of the list, with the
# constants of the given boundary file (cfrom) and the unit solve at the working precision.
# Output Kfam/F12_slnb_tr200.m.<prefix><i>; log logs_x01/y26/<prefix>_<i>.log.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; mkdir -p logs_x01/y26
I=$SLURM_ARRAY_TASK_ID; Y=$(sed -n "${I}p" $1); PX=$2; CF=$3; F=F12; S=_slnb
[ -n "$Y" ] && [ -n "$PX" ] && [ -s Kfam/$CF ] || { echo "no value for task $I, no prefix or no boundary file"; exit 1; }
WP=$(grep -o -m1 '"digits" -> [0-9]*' Kfam/$CF | head -1 | tr -cd 0-9); GQ=; grep -o -m1 '"gauge264" -> [A-Za-z]*' Kfam/$CF | head -1 | grep -q True && GQ=g264
SECONDS=0
WolframKernel -noprompt -script y112c_transport.wls $F $S "{$Y}" 96 $WP 0 cfrom=$CF tag=$PX$I noomega $GQ > logs_x01/y26/${PX}_$I.log 2>&1; RC=$?
echo "s23 = $Y: y112c exit $RC after $SECONDS s; messages $(grep -a -c '::' logs_x01/y26/${PX}_$I.log)" >> logs_x01/y26/${PX}_$I.log
[ $RC = 0 ] && [ -s Kfam/${F}${S}_tr200.m.$PX$I ] || exit 1
