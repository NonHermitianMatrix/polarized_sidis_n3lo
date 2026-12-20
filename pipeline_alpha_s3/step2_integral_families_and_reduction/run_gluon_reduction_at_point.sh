#!/bin/bash
# run_gluon_reduction_at_point.sh <fam> <g1|g2> <base> <newtag> (2026-12-19, notes 245(g)): gluon amplitude reduction at the point s23 = 1/3 only
# (omega at y_e = 1/3 needs K only there; Ratracer reconstructs in d alone, as x253_xiP2).  <base> = directory suffix of the IBP export
# to reuse ("prod" -> kf/<fam>, the production system; else kf/<fam><base>, e.g. _g2, a gluon export).  Output Kfam_g/<fam><newtag>_sl.m.
R=/u/scratch/r/rushil/detector_test/nnlo; module load mathematica/15.0; cd $R || exit 1
F=$1; case $2 in g1) FS=gch/fs_qg_UU,gch/fs_gq_UU;; g2) FS=gch/fs_gg_UU;; *) echo "channel g1|g2"; exit 2;; esac
B=kf/$F; [ "$3" != prod ] && B=kf/$F$3
export GF_TAG=$4 GF_FS=$FS RAT_SET="set s 3 set t -1/2 set s23 1/3" RAT_SUF=_sl
D=kf/$F$GF_TAG; mkdir -p $D
[ -d $B/input_kira/$F ] && [ -d $B/sectormappings/$F ] || { echo "$F: no IBP export in $B"; exit 1; }
ln -sfn $R/$B/input_kira $D/input_kira; ln -sfn $R/$B/sectormappings $D/sectormappings
WolframKernel -noprompt -script write_ratracer_equations_gluon.wls $F > $D/x88.out 2>&1 || { echo "$F: x88g failed"; cat $D/x88.out; exit 1; }
bash run_ratracer_amplitude_reduction_gluon_no_optimize.sh $F; [ -s $D/K_amp_sl.txt ] || { echo "$F: no K_amp"; cat $D/rat_done_amp_sl.txt; exit 1; }
WolframKernel -noprompt -script read_amplitude_coefficients_gluon.wls $F > $D/x89.out 2>&1; e=$?; cat $D/x89.out; cat $D/rat_done_amp_sl.txt; exit $e
