#!/bin/bash
# run_boundary_constants_sharded_chain.sh <F> <K> <n> <step-4 options> (2026-12-14, notes item 242(x)): run_deeper_constants_and_transport_chain.sh with the sharded step 4 (run_boundary_constants_shards.sh, n cores);
# numerator-basis families then the carry (x202b); new-frame families (suf=_slnb or an x166r/x166w slnb log) directly; last x200g.
cd /path/to/workdir/detector_test/nnlo; F=$1; K=$2; n=$3; shift 3; a0="$*"
W="module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; WolframKernel -noprompt -script"
date > logs_x01/x237_${F}_K$K.submitted; mem=$((8*n)); [ $mem -lt 64 ] && mem=64
if ! echo "$a0" | grep -q "suf=_slnb" && { [ -e logs_x01/x166r_${F}_slnb.log ] || ls logs_x01/x166w_${F}_slnb_K*.log >/dev/null 2>&1; }; then a0="$a0 suf=_slnb"; fi
if echo "$a0" | grep -q "suf=_slnb"; then
  a=$(sbatch --parsable -A YOUR_ACCOUNT -t 24:00:00 -J x166y -c $n --mem=${mem}G -o logs_x01/x237_${F}_slnb_K$K.out run_boundary_constants_shards.sh $F $K $n $a0)
  c=$(sbatch --parsable -A YOUR_ACCOUNT -J x200g -c1 --mem=64G -t 24:00:00 --dependency=afterok:$a -o logs_x01/x200g_${F}.log --wrap "$W transport_exact_order.wls $F _slnb \"{1/3}\" 96 80 40")
  echo "$F K$K: x166y(new frame, $n shards) $a, x200g $c"; exit 0
fi
cp -n Kfam/${F}_sl_c166q.m Kfam/${F}_sl_c166q_K3.m 2>/dev/null
a=$(sbatch --parsable -A YOUR_ACCOUNT -t 24:00:00 -J x166y -c $n --mem=${mem}G -o logs_x01/x237_${F}_K$K.out run_boundary_constants_shards.sh $F $K $n $a0)
if [ -e Kfam/${F}_sl_nb.m ]; then
  b=$(sbatch --parsable -A YOUR_ACCOUNT -J x202 -c1 --mem=32G -t 12:00:00 --dependency=afterok:$a -o logs_x01/x202_${F}_K$K.log --wrap "$W carry_constants_to_numerator_basis.wls $F")
  c=$(sbatch --parsable -A YOUR_ACCOUNT -J x200g -c1 --mem=64G -t 24:00:00 --dependency=afterok:$b -o logs_x01/x200g_${F}.log --wrap "$W transport_exact_order.wls $F _slnb \"{1/3}\" 96 80 40")
  echo "$F K$K: x166y($n shards) $a, x202 $b, x200g $c"
else
  c=$(sbatch --parsable -A YOUR_ACCOUNT -J x200g -c1 --mem=64G -t 24:00:00 --dependency=afterok:$a -o logs_x01/x200g_${F}.log --wrap "$W transport_exact_order.wls $F _sl \"{1/3}\" 96 80 40")
  echo "$F K$K: x166y($n shards) $a, x200g $c"
fi
