#!/bin/bash
# run_family_reduction_stages.sh STAGE : the XX chain stages as their own YOUR_PARTITION jobs (overlap steps die with their host job, 2026-12-05 22:58)
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
run() { echo "$(date +%T) $*" >> chain_$STAGE.log; WolframKernel -noprompt -script "$@" > ${1%.wls}.out 2>&1; local e=$?; echo "$(date +%T) exit $e $1" >> chain_$STAGE.log; return $e; }
rat() { echo "$(date +%T) ratracer $1" >> chain_$STAGE.log; bash run_rat.sh $1; cat $1/rat_done.txt >> chain_$STAGE.log; [ -s $1/K_amp.txt ]; }
STAGE=$1
case $1 in
  d95) S2V2_ONLY=95 WolframKernel -noprompt -script x02_oneloop_xx.wls > logs_x01/x02_95.log 2>&1; [ -f gli2_xx/g095.wl ] ;;
  one) [ $(ls gli2_xx | wc -l) -ge 122 ] || exit 1
       run x22_integrand1_xx.wls && run x23_kira1_setup_xx.wls && { bash run_kira1.sh k1Lx G1; cat k1Lx/done.txt >> chain_one.log; } &&
       run x24_K1_xx.wls && [ -s K1xx.m ] && run x59_nlo_xx.wls && run x57_ct_xx.wls 120 ;;
  two) run x73b_sum_xx.wls || exit 1
       ( run x12_ratsetup_xx.wls && rat k02x && run x13_Kamp_xx.wls && run x19_Kseries_xx.wls ) &
       ( run x35_m1sq_xx.wls && run x36_ratsetup_m1sq_xx.wls && rat k03x && run x37_Km1sq_xx.wls ) &
       wait; [ -s K_ser_xx.m ] ;;
  rex) mkdir rex_lock 2>/dev/null || exit 0      # one copy only (submitted on two partitions)
       [ -d k02x_uu ] || mv k02x k02x_uu
       run x04_kira_export_xx.wls || exit 1
       bash run_kira_export_ibp_system.sh k02x; cat k02x/done.txt | head -2 >> chain_rex.log; [ -d k02x/input_kira/PL ] || exit 1
       ln -sfn ../k02x/input_kira k03x/input_kira; ln -sfn ../k02x/sectormappings k03x/sectormappings
       ( run x12_ratsetup_xx.wls && rat k02x && run x13_Kamp_xx.wls && run x19_Kseries_xx.wls ) &
       ( run x36_ratsetup_m1sq_xx.wls && rat k03x && run x37_Km1sq_xx.wls ) &
       wait; [ -s K_ser_xx.m ] && run x60_hat_xx.wls ;;
  famred) F=$2; mkdir -p kf/$F
       # passes: x87 reseeds with the derivative integrals of the previous pass until d/ds23 closes on the masters (item 164)
       for pass in 1 2 3; do
       WolframKernel -noprompt -script write_kira_family_config_quark.wls $F > kf/$F/x87.out 2>&1 || exit 1
       bash run_kira_export_ibp_system.sh kf/$F; [ -d kf/$F/input_kira/$F ] || exit 1
       WolframKernel -noprompt -script write_ratracer_equations_quark.wls $F > kf/$F/x88.out 2>&1 || exit 1
       bash run_ratracer_amplitude_reduction_quark.sh $F; [ -s kf/$F/K_amp${RAT_SUF:-}.txt ] || exit 1
       WolframKernel -noprompt -script read_amplitude_coefficients_quark.wls $F > kf/$F/x89.out 2>&1 || exit 1
       WolframKernel -noprompt -script write_master_derivative_equations.wls $F > kf/$F/x90.out 2>&1 || exit 1
       bash run_ratracer_amplitude_reduction_quark.sh $F der; [ -s kf/$F/K_der${RAT_SUF:-}.txt ] || exit 1
       WolframKernel -noprompt -script read_amplitude_coefficients_quark.wls $F der > kf/$F/x89der.out 2>&1 && { echo "$(date +%T) pass $pass closed" >> kf/$F/passes.log; break; }
       echo "$(date +%T) pass $pass: $(head -c 200 kf/$F/x89der.out)" >> kf/$F/passes.log
       done ;;
  famder) F=$2   # famred from the existing K_amp onwards (masters, derivative system)
       WolframKernel -noprompt -script read_amplitude_coefficients_quark.wls $F > kf/$F/x89.out 2>&1 || exit 1
       WolframKernel -noprompt -script write_master_derivative_equations.wls $F > kf/$F/x90.out 2>&1 || exit 1
       bash run_ratracer_amplitude_reduction_quark.sh $F der; [ -s kf/$F/K_der${RAT_SUF:-}.txt ] || exit 1
       WolframKernel -noprompt -script read_amplitude_coefficients_quark.wls $F der > kf/$F/x89der.out 2>&1 ;;
  hat) run x60_hat_xx.wls ;;
  dist) [ $(ls scan_xx/*.m | wc -l) -ge 908 ] || { echo "$(date +%T) scan incomplete: $(ls scan_xx/*.m | wc -l)" >> chain_dist.log; exit 1; }
       run x48d_fit2d_xx.wls g2 30 30 "{{}, {6}, {2, 6}, {5, 6}, {3, 4}, {3, 4, 6}, {3, 4, 7, 8}, {3, 4, 6, 7, 8}}" && run x52_closed_xx.wls && [ -s delta_closed_xx.m ] && run x60_hat_xx.wls ;;
  fam) WolframKernel -noprompt -script m63_families.wls qq > allch_e/logs/m63_qq.out 2>&1 ;;
  keys) WolframKernel -noprompt -script m62_keys.wls qq $SLURM_ARRAY_TASK_ID > allch_e/logs/m62_qq_$SLURM_ARRAY_TASK_ID.out 2>&1 ;;
esac
