#!/bin/bash
# run_gluon_family_reduction.sh (2026-12-18) = run_gluon_family_reduction_v1.sh with x87h seeds and a stop when Kira does not exit 0 (done.txt); before, a killed Kira let x88g-x89g write a wrong Kfam file.
# run_gluon_family_reduction_v1.sh <fam> | (array) run_gluon_family_reduction_v1.sh list=<file>  (2026-12-18, notes item 245): the amplitude reduction of one family for the
# gluon channels on the slice: seeds and Kira export (x87g, run_kira_export_ibp_system.sh), AMP equations (x88g), Ratracer (run_ratracer_amplitude_reduction_gluon.sh), K (x89g).
# Environment: GF_TAG (directory tag), GF_FS (family-sum directories), RAT_SET, RAT_SUF as in famred.  Nothing of kf/<fam>/, Kfam/ is written.
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo
F=$1; case $F in list=*) F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" ${F#list=});; esac
[ -n "$F" ] && [ -n "$GF_TAG" ] && [ -n "$GF_FS" ] || { echo "family, GF_TAG or GF_FS missing"; exit 2; }
D=kf/$F$GF_TAG; mkdir -p $D
WolframKernel -noprompt -script write_kira_family_config_gluon_v2.wls $F > $D/x87.out 2>&1 || { echo "$F: x87g failed"; exit 1; }
[ -s $D/targets ] || { echo "$F: no integrals in $GF_FS"; exit 0; }
bash run_kira_export_ibp_system.sh $D; grep -q "^exit 0 " $D/done.txt && [ -d $D/input_kira/$F ] || { echo "$F: no Kira export"; exit 1; }
WolframKernel -noprompt -script write_ratracer_equations_gluon.wls $F > $D/x88.out 2>&1 || { echo "$F: x88g failed"; exit 1; }
bash run_ratracer_amplitude_reduction_gluon.sh $F; [ -s $D/K_amp${RAT_SUF:-}.txt ] || { echo "$F: no K_amp"; cat $D/rat_done_amp${RAT_SUF:-}.txt; exit 1; }
WolframKernel -noprompt -script read_amplitude_coefficients_gluon.wls $F > $D/x89.out 2>&1; e=$?; cat $D/x89.out; cat $D/rat_done_amp${RAT_SUF:-}.txt; exit $e
