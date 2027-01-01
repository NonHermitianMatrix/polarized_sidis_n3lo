#!/bin/bash
# job_polarized_function.sh: job script for polarized_function_at_point.wls
# job_polarized_function.sh <file with lines s t s23> <tag> (2026-12-30; array task = line): one-loop blocks of the set EI at one point (part "pt" only) and polarized_function_at_point.wls -> pt2/<tag>_<n>/as2_EI.m
D=/path/to/workdir/detector_test/nnlo; n=$SLURM_ARRAY_TASK_ID; set -- $(sed -n ${n}p $1) $2; P=$D/pt2/$4_$n; mkdir -p $P; cd $P
for f in splitting_kernels.m splitting_kernels_helicity.m azimuthal_sets.m bornz_EI.m int1fc_zA.m k1fc_zA; do ln -sfn $D/$f $f; done; ln -sfn $D/multiple_polylog_library.m multiple_polylog_library.m
module load mathematica/15.0; export ZSET=EI CTDIR=$P/ CTPT="$1,$2,$3" Z_V=pt
[ -s K1z_EI_pt.m ] || WolframKernel -noprompt -script $D/azimuthal_one_loop_at_point.wls zA EI || exit 1
WolframKernel -noprompt -script $D/polarized_function_at_point.wls && [ -s as2_EI.m ]
