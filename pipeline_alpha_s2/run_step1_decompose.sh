#!/bin/bash
#SBATCH -A pi_saltzber
#SBATCH -c 1
#SBATCH --mem=32G
#SBATCH -t 12:00:00
#SBATCH -J n02
#SBATCH -o n02_%x_%j.log
. /u/local/Modules/default/init/modules.sh
module load mathematica/15.0
cd /u/scratch/r/rushil/detector_test/nlo2
WolframKernel -noprompt -script step1_decompose_real_integrands.wls $1 $2 > n02_$1_$2.out 2>&1
