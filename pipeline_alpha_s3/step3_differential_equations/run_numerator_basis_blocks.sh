#!/bin/bash
# run_numerator_basis_blocks.sh <fam> (notes item 237): the step-3 block chain on the numerator basis: x196 (suffix _slnb), x98_b0, x113_gblock
cd /u/scratch/r/rushil/detector_test/nnlo; F=$1; module load mathematica/15.0
WolframKernel -noprompt -script discontinuity_system_in_numerator_basis.wls $F || exit 1
WolframKernel -noprompt -script remove_constant_eps_denominators.wls $F _slnb > logs_x01/x98_${F}_slnb.log 2>&1 || exit 1
grep -h "B = B0\|after rescaling" logs_x01/x98_${F}_slnb.log | cut -c1-300
WolframKernel -noprompt -script eps_form_per_block.wls $F _slnb > logs_x01/x113g_${F}_slnb.log 2>&1
grep -h "failed\|blocks: " logs_x01/x113g_${F}_slnb.log | tail -12 | cut -c1-250
