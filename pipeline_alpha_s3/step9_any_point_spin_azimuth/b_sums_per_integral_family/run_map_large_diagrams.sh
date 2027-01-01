#!/bin/bash
# run_map_large_diagrams.sh: Runs the next script for a list of diagrams, in parts.
# run_map_large_diagrams.sh <rawdir> <list file> <K> part|join|count (2026-12-24): map_large_diagrams_in_parts.wls on the diagrams of a list.
#   part:  array task a = (i-1)*K + k: partial-fraction terms k, k+K, .. of the i-th diagram -> pf_<rawdir>/parts/d####_t<k>.wxf
#   join:  array task i: the K part files of the i-th diagram -> bucket files and marker
#   count: array task i: counts and colour classes of the i-th diagram, nothing written
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
K=$3; a=$SLURM_ARRAY_TASK_ID
case $4 in
  part) i=$(( (a - 1) / K + 1 )); k=$(( (a - 1) % K + 1 ));;
  *) i=$a;;
esac
d=$(sed -n "${i}p" $2); [ -n "$d" ] || exit 0
b=pf_$1/d$(printf %04d $d); { [ -e $b.done ] || [ -e $b.zero ]; } && exit 0
case $4 in
  part) export Y85_PART="$k $K"; L=logs_x01/y85/$1_${d}_t$k.log;;
  join) export Y85_PART="join $K"; L=logs_x01/y85/$1_${d}_join.log;;
  count) export Y84_COUNT=1; L=logs_x01/y85/$1_${d}_count.log;;
esac
mkdir -p logs_x01/y85
WolframKernel -noprompt -script map_large_diagrams_in_parts.wls $1 $d $d > $L 2>&1
