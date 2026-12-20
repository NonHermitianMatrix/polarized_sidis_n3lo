#!/bin/bash
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 6:00:00
#SBATCH -J n10
#SBATCH -o n10_%j.log
. /u/local/Modules/default/init/modules.sh
module load mathematica/15.0
cd /u/scratch/r/rushil/detector_test/nlo2
WolframKernel -noprompt -script step4_closed_form_real_emission_v1.wls $1 $2 $3 $4 $5 > n10_$1_$2_F$3_$4_$5.out 2>&1
