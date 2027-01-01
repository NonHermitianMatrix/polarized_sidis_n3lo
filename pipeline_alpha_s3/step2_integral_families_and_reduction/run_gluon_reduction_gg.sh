#!/bin/bash
# run_gluon_reduction_gg.sh (2026-12-18, notes item 245): as run_gluon_reduction_qg_gq.sh for the gg channel; directory kf/<fam>_g2, output Kfam_g/<fam>_g2_sl.m
export GF_TAG=_g2 GF_FS=gch/fs_gg_UU RAT_SET="set s 3 set t -1/2" RAT_SUF=_sl
exec bash /path/to/workdir/detector_test/nnlo/run_gluon_family_reduction_v1.sh list=logs_x01/family_lists/families_gluon_channels.txt
