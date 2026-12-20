#!/bin/bash
# run_fill_store_gluon_only_families.sh (2026-12-19, notes 245(i)): store lists keyval/all_<fam>.txt for F149-F151 (column 3 of masters_g.txt, census order, as for
# F93), then the x176d store fill in 6 chunks per family (run_fill_region_store_many.sh, 900 s per spec).
cd /u/scratch/r/rushil/detector_test/nnlo
L=logs_x01/x269b_tmp/x176d_C6.txt; : > $L
for F in F149 F150 F151; do
  [ -e keyval/all_$F.txt ] || grep "^$F " allch_e/masters_g.txt | cut -d' ' -f3 > keyval/all_$F.txt
  for i in 0 1 2 3 4 5; do echo "$F $i 6" >> $L; done
done
bash run_fill_region_store_many.sh $L 18
