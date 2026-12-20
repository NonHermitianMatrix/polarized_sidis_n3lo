#!/bin/bash
# run_numerator_basis.sh <fam> (notes item 236): reduce the candidate numerator masters, then choose them (choose_numerator_basis.wls)
cd /u/scratch/r/rushil/detector_test/nnlo; F=$1
bash run_ratracer_numerator_basis.sh $F; cat kf/$F/rat_done_nb_sl.txt; [ -s kf/$F/K_nb_sl.txt ] || { echo "no reduction"; exit 1; }
module load mathematica/15.0
WolframKernel -noprompt -script choose_numerator_basis.wls $F
