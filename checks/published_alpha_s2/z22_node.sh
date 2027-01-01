#!/bin/bash
# z22_node.sh <file with lines s t s23> <tag> (2026-12-30; array task = line): one-loop blocks of the set EI at one point (part "pt" only) and z22_pt2.wls -> pt2/<tag>_<n>/as2_EI.m
D=/path/to/workdir/detector_test/nnlo; n=$SLURM_ARRAY_TASK_ID; set -- $(sed -n ${n}p $1) $2; P=$D/pt2/$4_$n; mkdir -p $P; cd $P
for f in x213_kernels.m y33_kernH.m zblk.m bornz_EI.m int1fc_zA.m k1fc_zA; do ln -sfn $D/$f $f; done; ln -sfn $D/x217_mpl3.m x217_mpl2.m
module load mathematica/15.0; export ZSET=EI CTDIR=$P/ CTPT="$1,$2,$3" Z_V=pt
[ -s K1z_EI_pt.m ] || WolframKernel -noprompt -script $D/z1_K1pt.wls zA EI || exit 1
WolframKernel -noprompt -script $D/z22_pt2.wls && [ -s as2_EI.m ]
