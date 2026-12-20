#!/bin/bash
# run_gluon_transport_production_masters.sh <list> (2026-12-19, notes 245(g)): omega of the production-master part of the gluon amplitude (Kfam_g/<F>_sl.m "K",
# already written by x246_gK) for families whose newK part is plugged elsewhere (x421).  List lines fam|suf|file|digits|g264.
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo
IFS='|' read F SUF TF WP GF < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $1)
G264=; [ "$GF" = g264 ] && G264=g264
WolframKernel -noprompt -script transport_gluon_channels.wls $F $SUF '{1/3}' 96 $WP 40 from=$TF kfile=Kfam_g/${F}_sl.m tag=gch $G264
