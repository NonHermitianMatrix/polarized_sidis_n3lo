#!/bin/bash
# rerun_gluon_reduction_larger_seeds.sh <fam> <g1|g2> <sector> <r> <s> (2026-12-19, notes 245(g)): rerun of a gluon reduction whose amplitude kept a pseudo-master
# outside the seed range (F93[1,0,4,0,1,1,1,1,-5]: sector 245, r 9, s 5 against seeds r 8, s 4): x87g as in run_gluon_family_reduction_v1.sh, then the seed
# line of <sector> raised to r, s; Kira; x88g; Ratracer at the point s23 = 1/3 (reconstruction in d alone, x423); x89g.
# x424b (2026-12-19, notes 245(h)): tag _<g>s3 and run_ratracer_amplitude_reduction_gluon_no_optimize.sh (Ratracer optimize aborted on F93 g1); used with r 10, s 6
# because r 9, s 5 left the pseudo-master (it lies on the seed boundary). Directory kf/<fam>_<g>s3, output Kfam_g/<fam>_<g>s3_sl.m.
R=/u/scratch/r/rushil/detector_test/nnlo; module load mathematica/15.0; cd $R || exit 1
F=$1; case $2 in g1) FS=gch/fs_qg_UU,gch/fs_gq_UU;; g2) FS=gch/fs_gg_UU;; *) echo "channel g1|g2"; exit 2;; esac
export GF_TAG=_$2s3 GF_FS=$FS RAT_SET="set s 3 set t -1/2 set s23 1/3" RAT_SUF=_sl
D=kf/$F$GF_TAG; mkdir -p $D
WolframKernel -noprompt -script write_kira_family_config_gluon.wls $F > $D/x87.out 2>&1 || { echo "$F: x87g failed"; exit 1; }
grep -q "sectors: \[$3\]" $D/job.yaml || { echo "$F: no seed line for sector $3"; exit 1; }
sed -i "s/\(sectors: \[$3\], r: \)[0-9]*\(, s: \)[0-9]*/\1$4\2$5/" $D/job.yaml; grep "sectors: \[$3\]" $D/job.yaml
bash run_kira_export_ibp_system.sh $D; grep -q "^exit 0" $D/done.txt || { echo "$F: Kira failed"; head -1 $D/done.txt; exit 1; }
WolframKernel -noprompt -script write_ratracer_equations_gluon.wls $F > $D/x88.out 2>&1 || { echo "$F: x88g failed"; exit 1; }
bash run_ratracer_amplitude_reduction_gluon_no_optimize.sh $F; [ -s $D/K_amp_sl.txt ] || { echo "$F: no K_amp"; cat $D/rat_done_amp_sl.txt; exit 1; }
WolframKernel -noprompt -script read_amplitude_coefficients_gluon.wls $F > $D/x89.out 2>&1; e=$?; cat $D/x89.out; cat $D/rat_done_amp_sl.txt; exit $e
