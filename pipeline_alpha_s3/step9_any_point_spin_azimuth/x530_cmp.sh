#!/bin/bash
# x530_cmp.sh <chunks>: closed form (ctline.py) against the stored quadrature values, lines a, a+chunks, .. of the exports -> x530/cmp/log/<a>.log
cd /path/to/workdir/detector_test/nnlo/x530/cmp; export OMP_NUM_THREADS=1
awk -v a=$SLURM_ARRAY_TASK_ID -v n=$1 '(NR-1)%n==a-1' files.txt | while read f; do s=${f#ctx/61o20_m13o25_3o10.}
  echo "${s%%/*} $(/u/local/apps/anaconda3/2023.09-0/bin/python3 cmp.py $f 2>&1 < /dev/null | tail -1)" >> log/$SLURM_ARRAY_TASK_ID.log; done
