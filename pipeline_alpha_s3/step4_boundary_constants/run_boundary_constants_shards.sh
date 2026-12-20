#!/bin/bash
# run_boundary_constants_shards.sh <F> <K> <n> <step-4 options> (2026-12-14, notes item 242(x)): n shards of x166y in parallel (needed expensive rows into
# keyval/vcd), then the full step 4 with every such row a store hit.  Exit code = that of the final run.
cd /u/scratch/r/rushil/detector_test/nnlo; module load mathematica/15.0
F=$1; K=$2; n=$3; shift 3; a="$*"; tag=""; echo "$a" | grep -q "suf=_slnb" && tag=_slnb
mkdir -p keyval/vcd
seq 0 $((n-1)) | xargs -P $n -I{} sh -c "WolframKernel -noprompt -script boundary_constants_from_regions_v1_sharded.wls $F $K $a shard={}/$n > logs_x01/x166y_${F}${tag}_K${K}_s{}.log 2>&1"
WolframKernel -noprompt -script boundary_constants_from_regions_v1_sharded.wls $F $K $a > logs_x01/x166y_${F}${tag}_K${K}.log 2>&1
