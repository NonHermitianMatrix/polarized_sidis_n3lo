#!/bin/bash
# run_gluon_reduction_qg_gq.sh (2026-12-18, notes item 245): array task i = family i of logs_x01/family_lists/families_gluon_channels.txt, channels qg and gq
# (initial quark to gluon, initial gluon to quark), slice (s, t) = (3, -1/2) as in famred; directory kf/<fam>_g1, output Kfam_g/<fam>_g1_sl.m
export GF_TAG=_g1 GF_FS=gch/fs_qg_UU,gch/fs_gq_UU RAT_SET="set s 3 set t -1/2" RAT_SUF=_sl
exec bash /path/to/workdir/detector_test/nnlo/run_gluon_family_reduction_v1.sh list=logs_x01/family_lists/families_gluon_channels.txt
