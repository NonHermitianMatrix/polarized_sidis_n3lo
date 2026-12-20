#!/bin/bash
module load mathematica/15.0; cd /u/scratch/r/rushil/detector_test/nnlo
grep -q "^F149 \|^F150 \|^F151 " allch_e/masters_g.txt && { echo "already in masters_g"; exit 2; }
cp -n allch_e/masters_g.txt allch_e/masters_g_bakC6.txt
WolframKernel -noprompt -script master_list_for_regions.wls F149 F150 F151
grep -c "^F149 \|^F150 \|^F151 " allch_e/masters_g.txt
