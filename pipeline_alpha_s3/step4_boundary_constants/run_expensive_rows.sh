#!/bin/bash
# run_expensive_rows.sh <F> <K> <rows m:cls,m:cls,...> <step-4 options> (2026-12-14, notes item 242(ae)): one x166y4 kernel per listed row
# (closed-form 2fe boxes, Euler terms by holo), each row into keyval/vcd; the family's final run then finds them as store hits.
cd /u/scratch/r/rushil/detector_test/nnlo; module load mathematica/15.0
F=$1; K=$2; rows=$3; shift 3; a="$*"
mkdir -p keyval/vcd
echo "$rows" | tr ',' '\n' | xargs -P 16 -I{} sh -c "WolframKernel -noprompt -script boundary_constants_single_rows.wls $F $K $a only={} shard=0/1 > logs_x01/x246_${F}_m\$(echo {} | tr ':' '_').log 2>&1"
