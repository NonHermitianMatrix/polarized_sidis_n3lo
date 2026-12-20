#!/bin/bash
# run_family_reduction_gluon_only_families.sh <fam> (2026-12-19, notes 245(h)): famred (run_family_reduction_stages.sh) for a family that exists only in the gluon channels (F149, F150, F151):
# seeds and AMP equations from the gluon family sums (x87p, x88p), production directory kf/<fam>/, Kfam/<fam>_sl.m and Kfam/<fam>_sl_B.m
# (x89, x90, run_ratracer_amplitude_reduction_quark.sh der), passes until d/ds23 closes on the masters.  Slice s = 3, t = -1/2.
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo
F=$1; export GF_TAG= GF_FS=gch/fs_qg_UU,gch/fs_gq_UU,gch/fs_gg_UU RAT_SET="set s 3 set t -1/2" RAT_SUF=_sl
[ -e Kfam/${F}_sl.m ] && { echo "$F: production file exists, stop"; exit 2; }
mkdir -p kf/$F
for pass in 1 2 3 4; do
  WolframKernel -noprompt -script write_kira_family_config_gluon_only_families.wls $F > kf/$F/x87.out 2>&1 || exit 1
  bash run_kira_export_ibp_system.sh kf/$F; [ -d kf/$F/input_kira/$F ] || exit 1
  WolframKernel -noprompt -script write_ratracer_equations_gluon_only_families.wls $F > kf/$F/x88.out 2>&1 || exit 1
  bash run_ratracer_amplitude_reduction_quark.sh $F; [ -s kf/$F/K_amp_sl.txt ] || exit 1
  WolframKernel -noprompt -script read_amplitude_coefficients_quark.wls $F > kf/$F/x89.out 2>&1 || exit 1
  WolframKernel -noprompt -script write_master_derivative_equations.wls $F > kf/$F/x90.out 2>&1 || exit 1
  bash run_ratracer_amplitude_reduction_quark.sh $F der; [ -s kf/$F/K_der_sl.txt ] || exit 1
  WolframKernel -noprompt -script read_amplitude_coefficients_quark.wls $F der > kf/$F/x89der.out 2>&1 && { echo "$(date +%T) pass $pass closed" >> kf/$F/passes.log; cat kf/$F/x89.out kf/$F/x89der.out; exit 0; }
  echo "$(date +%T) pass $pass: $(head -c 200 kf/$F/x89der.out)" >> kf/$F/passes.log
done
exit 1
