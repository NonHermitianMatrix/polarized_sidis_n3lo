#!/bin/bash
# x529_run.sh: dump of the 36 counterterm lines at (61/20,-13/25,3/10)
D=/path/to/workdir/detector_test/nnlo; P=$D/pt_61o20_m13o25_3o10; O=$D/ctx/61o20_m13o25_3o10; mkdir -p $O/dump $O/logs
export CTDIR=$P/ CTOUT=$O/ CTPT='61/20,-13/25,3/10' X220_SGG=1 CTDIG=60
set -- $(sed -n ${SLURM_ARRAY_TASK_ID}p $P/lines.txt | tr '|' ' ')
module load mathematica/15.0; cd $O; WolframKernel -noprompt -script $D/x529_dump.wls $1 "$2" $3 $4
