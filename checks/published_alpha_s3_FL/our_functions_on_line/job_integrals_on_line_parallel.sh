#!/bin/bash
# job_integrals_on_line_parallel.sh: the same for large families, with 16 processes
# job_integrals_on_line_parallel.sh <F> <s1> <t1> <y1> <nn> <digits> <btag> (2026-12-31): main transport with the pieces shared by 16 processes (integrals_on_line_parallel.wls), then the join; env Y200_PTS, Y200_BASE, Y200_SFX
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$1; shift; TAG=$(echo "${1}_${2}_${3}" | sed 's|/|o|g; s|-|m|g'); W=cl3/rr/${F}_$TAG; mkdir -p $W; L=cl3/logs/rr_${F}_$TAG; R=16; export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
[ "$JOINONLY" = 1 ] || for r in $(seq 1 $R); do ( Y200_RR="$r,$R" WolframKernel -noprompt -script integrals_on_line_parallel.wls $F $1 $2 $3 $4 $5 3 -1 $6 > $L.$r 2>&1 || { echo "process $r failed"; touch $W/STOP; } ) & done; wait
Y200_RR=join WolframKernel -noprompt -script integrals_on_line_parallel.wls $F $1 $2 $3 $4 $5 3 -1 $6 > $L.join 2>&1; RC=$?; cat $L.join; echo "$F exit $RC"; exit $RC
