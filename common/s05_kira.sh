#!/bin/bash
# s05 C2/C3: prepare Kira inputs, reduce every valid family in parallel, count masters. Batch job, 16 slots.
T=/u/home/r/rushil/polarized_sidis_n3lo; K=/u/scratch/r/rushil/polarized_sidis_n3lo_work/s05_kira
export PATH=$T/.tools/bin:$PATH FERMATPATH=$T/.tools/Ferl7/fer64
echo "START s05_kira $(hostname) $(date)"
/usr/bin/python3 $T/common/s05_kira.py prepare || { echo "S05 FAILED prepare"; exit 1; }
xargs -a $K/families_to_run.txt -P 15 -I{} bash -c 'cd {} && kira job.yaml > kira.log 2>&1; echo "PROGRESS done $(basename {}) exit=$?"'
/usr/bin/python3 $T/common/s05_kira.py count
echo DONE
