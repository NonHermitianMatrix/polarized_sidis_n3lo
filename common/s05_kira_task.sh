#!/bin/bash
# s05 C2 array task: reduce every NTASK-th valid family (offset SGE_TASK_ID-1) with NSLOTS parallel Kira runs.
T=/u/home/r/rushil/polarized_sidis_n3lo; K=/u/scratch/r/rushil/polarized_sidis_n3lo_work/s05_kira
export PATH=$T/.tools/bin:$PATH FERMATPATH=$T/.tools/Ferl7/fer64
NTASK=8; ID=${SGE_TASK_ID:-1}
echo "START task $ID $(hostname) $(date)"
awk -v n=$NTASK -v id=$ID '(NR-1)%n==id-1' $K/families_to_run.txt | \
  xargs -P ${NSLOTS:-4} -I{} bash -c 'cd {} && kira job.yaml > kira.log 2>&1; echo "PROGRESS done $(basename {}) exit=$?"'
echo "DONE task $ID"
