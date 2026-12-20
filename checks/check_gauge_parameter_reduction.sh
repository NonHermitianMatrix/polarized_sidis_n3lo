#!/bin/bash
# check_gauge_parameter_reduction.sh (2026-12-19, notes item 244(av)): the gauge-parameter records of qqbar (x81x -> x84 -> x86 UU_XI) per family, slice s=3, t=-1/2.
export GF_TAG=_xi GF_FS=gch/fs_qqbar_UU_XI RAT_SET="set s 3 set t -1/2" RAT_SUF=_sl; exec bash /u/scratch/r/rushil/detector_test/nnlo/run_gluon_family_reduction.sh "$1"
