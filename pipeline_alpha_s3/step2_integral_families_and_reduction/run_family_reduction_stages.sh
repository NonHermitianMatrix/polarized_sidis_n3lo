#!/bin/bash
# run_family_reduction_stages.sh famred|famder <family>: reduction of one family (Kira equations, Ratracer, coefficients, derivatives of the master integrals), repeated until the system closes
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
STAGE=$1
case $1 in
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
esac
