#!/bin/bash
# run_split_todd.sh: Runs the next script.
# run_split_todd.sh (2026-12-24): array task 1-4 = gg TS, gg TA, gq TM, qg TM: split_todd_by_cut_pairs.wls (T-odd family sums split by the pairs of the index vector).
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
set -- $(sed -n "${SLURM_ARRAY_TASK_ID}p" <<'EOT'
gg TS
gg TA
gq TM
qg TM
EOT
)
WolframKernel -noprompt -script split_todd_by_cut_pairs.wls $1 $2 > logs_x01/y20/y102_split_$1_$2.log 2>&1
