#!/bin/bash
# run_several_families_per_job.sh: Runs one of these scripts for several families in one job.
# run_several_families_per_job.sh <n> <log prefix> <script> <args..> (2026-12-24): array task a runs <script> <args> for the families number (a-1)*n+1 .. a*n
# of its family list one after another (the script takes the family from SLURM_ARRAY_TASK_ID); log of family i: <log prefix><i>.log.
# The first argument of the script must be the family list.  Reason: the scheduler starts about ten of my tasks per minute, and with the cut imposed first a family takes minutes.
N=$1; LP=$2; SCR=$3; shift 3; a=$SLURM_ARRAY_TASK_ID; rc=0; cd /path/to/workdir/detector_test/nnlo
for i in $(seq $(( (a - 1) * N + 1 )) $(( a * N ))); do [ -n "$(sed -n "${i}p" $1)" ] || continue; SLURM_ARRAY_TASK_ID=$i bash $SCR "$@" > $LP$i.log 2>&1 || rc=1; done
exit $rc
