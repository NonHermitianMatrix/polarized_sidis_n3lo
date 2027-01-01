#!/bin/bash
# run_two_loop_integrands_any_spin.sh: Runs a two-loop integrand script (default: helicity) as one of many jobs on a channel.
# run_two_loop_integrands_any_spin.sh <ch> <spin> <n> [generator] [log dir] (2026-12-23): dynamic raw worker that waits for a Mathematica licence (site-wide
# 1000-process limit: kernel exit 61 within 30 s) and ends when nothing is left to claim (n raw files or n lock directories).
# Default generator two_loop_integrand_helicity.wls, logs in logs_x01/y30.  Environment (X81_LMAX ..) is passed on.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; unset -f WolframKernel
P=raw_$1_$2; G=${4:-two_loop_integrand_helicity.wls}; L=logs_x01/${5:-y30}/raw_$1_$2_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.log
while :; do
  [ "$(ls $P 2> /dev/null | grep -c '^d')" -ge $3 ] && exit 0
  [ "$(ls $P/lock 2> /dev/null | wc -l)" -ge $3 ] && exit 0
  t0=$SECONDS; E40_CH=$1 X81_SPIN=$2 WolframKernel -noprompt -script $G > $L 2>&1; rc=$?
  { [ $rc -ne 61 ] || [ $((SECONDS - t0)) -gt 30 ]; } && exit $rc
  sleep $((240 + RANDOM % 240))
done
