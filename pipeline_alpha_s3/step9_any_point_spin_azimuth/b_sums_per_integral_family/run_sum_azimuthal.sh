#!/bin/bash
# run_sum_azimuthal.sh: Runs the next two scripts (waits for the maps, sums in parts, joins).
# run_sum_azimuthal.sh gate <rawdir> <N> | part <ch> <spin> <nw> | merge <ch> <spin> <nw> (2026-12-28): family sums of the z sets by sum_azimuthal.wls.
#   gate: waits until pf_<rawdir> holds N markers and N raw diagrams exist (exit 1 if a map failure is logged for the set); part: array task = part; merge.
cd /path/to/workdir/detector_test/nnlo; G=logs_x01/z
case $1 in
 gate) while :; do n=$(ls pf_$2 2>/dev/null | grep -c '\.done$\|\.zero$'); r=$(ls $2 2>/dev/null | grep -c '^d.*\.m$'); [ $n -ge $3 ] && [ $r -ge $3 ] && break; sleep 30; done
   sleep 15; echo "$(date '+%F %T') $2 complete: $n maps";;
 part) module load mathematica/15.0; WolframKernel -noprompt -script sum_azimuthal.wls $2 $3 $SLURM_ARRAY_TASK_ID $4 > $G/fs_$2_$3_p$SLURM_ARRAY_TASK_ID.log 2>&1
   [ -s allch_e/fs_$2_$3_sm/parts/done_p$SLURM_ARRAY_TASK_ID.m ];;
 merge) module load mathematica/15.0; WolframKernel -noprompt -script sum_azimuthal.wls $2 $3 merge $4 > $G/fs_$2_$3_merge.log 2>&1; [ -s allch_e/fs_$2_$3_sm/norm.m ];;
 cls) # run_sum_azimuthal.sh cls <class> <spin>: 16 parts and the merge of sum_by_quark_line_class.wls in one job, 8 at a time (2026-12-28)
   module load mathematica/15.0; export C=$2 S=$3; one() { WolframKernel -noprompt -script sum_by_quark_line_class.wls $C $S $1 16 > logs_x01/z/cls_${C}_${S}_p$1.log 2>&1; }; export -f one
   seq 16 | xargs -P ${SLURM_CPUS_PER_TASK:-8} -I{} bash -c 'one {}'; WolframKernel -noprompt -script sum_by_quark_line_class.wls $C $S merge 16 > $G/cls_${C}_${S}_merge.log 2>&1; [ -s allch_e/fs_${C}_${S}_sm/norm.m ];;
esac
