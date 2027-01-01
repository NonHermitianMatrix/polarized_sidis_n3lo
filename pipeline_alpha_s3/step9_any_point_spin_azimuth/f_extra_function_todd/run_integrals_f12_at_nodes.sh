#!/bin/bash
# run_integrals_f12_at_nodes.sh: Runs the next script for a list of values of s23.
# run_integrals_f12_at_nodes.sh <list of s23 values, one per line> <tag prefix> [pg = 60] (2026-12-25): array task i = masters of F12 per class at the base
# (s, t) = (3, -1/2) and s23 = i-th value of the list (integrals_f12_at_nodes.wls: class transport from s23 = 0, standard step-4 file, no
# amplitude rows).  Output Kfam/F12_slnb_tr200.m.<prefix><i>; log logs_x01/y26/<prefix>_<i>.log.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; mkdir -p logs_x01/y26
I=$SLURM_ARRAY_TASK_ID; Y=$(sed -n "${I}p" $1); PX=$2; PG=${3:-60}; F=F12; S=_slnb
[ -n "$Y" ] && [ -n "$PX" ] || { echo "no value for task $I or no prefix"; exit 1; }
WP=$(grep -o -m1 '"digits" -> [0-9]*' Kfam/${F}${S}_tr200.m.v240 | head -1 | tr -cd 0-9)
SECONDS=0
WolframKernel -noprompt -script integrals_f12_at_nodes.wls $F $S "{$Y}" 96 $WP $PG tag=$PX$I noomega > logs_x01/y26/${PX}_$I.log 2>&1; RC=$?
echo "s23 = $Y: y112b exit $RC after $SECONDS s" >> logs_x01/y26/${PX}_$I.log
[ $RC = 0 ] && [ -s Kfam/${F}${S}_tr200.m.$PX$I ] || exit 1
