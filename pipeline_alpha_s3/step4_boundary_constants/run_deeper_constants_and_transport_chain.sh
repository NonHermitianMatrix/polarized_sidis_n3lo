#!/bin/bash
# run_deeper_constants_and_transport_chain.sh <F> <K> <step-4 options..> (2026-12-14, notes item 242(u)): step 4 at depth K with the words by gEvalC (x166w) on the frame
# of the first pass; numerator-basis families (Kfam/<F>_sl_nb.m) then the carry (x202b), or with x166r-type first pass (log
# x166r_<F>_slnb.log) step 4 directly on the new frame (suf=_slnb); last the transport with the row bound (x200g).
# K = kmax of the current constants + the missing orders of the row bound (x227 / x200g: exact through kmax + sh - P).
cd /u/scratch/r/rushil/detector_test/nnlo; F=$1; K=$2; shift 2; a0="$*"
W="module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo; WolframKernel -noprompt -script"
date > logs_x01/x228_${F}_K$K.submitted
if [ -e logs_x01/x166r_${F}_slnb.log ] || ls logs_x01/x166w_${F}_slnb_K*.log >/dev/null 2>&1; then
  a=$(sbatch --parsable -A pi_saltzber -t 24:00:00 -J x166w -c1 --mem=96G -o logs_x01/x166w_${F}_slnb_K$K.log --wrap "$W boundary_constants_from_regions_deeper_orders.wls $F $K $a0 suf=_slnb")
  c=$(sbatch --parsable -A pi_saltzber -J x200g -c1 --mem=64G -t 24:00:00 --dependency=afterok:$a -o logs_x01/x200g_${F}.log --wrap "$W transport_exact_order.wls $F _slnb \"{1/3}\" 96 80 40")
  echo "$F K$K: x166w(new frame) $a, x200g $c"; exit 0
fi
cp -n Kfam/${F}_sl_c166q.m Kfam/${F}_sl_c166q_K3.m
a=$(sbatch --parsable -A pi_saltzber -t 24:00:00 -J x166w -c1 --mem=96G -o logs_x01/x166w_${F}_K$K.log --wrap "$W boundary_constants_from_regions_deeper_orders.wls $F $K $a0")
if [ -e Kfam/${F}_sl_nb.m ]; then
  b=$(sbatch --parsable -A pi_saltzber -J x202 -c1 --mem=32G -t 12:00:00 --dependency=afterok:$a -o logs_x01/x202_${F}_K$K.log --wrap "$W carry_constants_to_numerator_basis.wls $F")
  c=$(sbatch --parsable -A pi_saltzber -J x200g -c1 --mem=64G -t 24:00:00 --dependency=afterok:$b -o logs_x01/x200g_${F}.log --wrap "$W transport_exact_order.wls $F _slnb \"{1/3}\" 96 80 40")
  echo "$F K$K: x166w $a, x202 $b, x200g $c"
else
  c=$(sbatch --parsable -A pi_saltzber -J x200g -c1 --mem=64G -t 24:00:00 --dependency=afterok:$a -o logs_x01/x200g_${F}.log --wrap "$W transport_exact_order.wls $F _sl \"{1/3}\" 96 80 40")
  echo "$F K$K: x166w $a, x200g $c"
fi
