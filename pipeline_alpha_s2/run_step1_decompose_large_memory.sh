#!/bin/bash
#SBATCH -c 1
#SBATCH --mem=96G
#SBATCH -t 12:00:00
#SBATCH -J n02e
#SBATCH -o n02e_%j.log
. /u/local/Modules/default/init/modules.sh
module load mathematica/15.0
cd /u/scratch/r/rushil/detector_test/nlo2
WolframKernel -noprompt -script step1_decompose_real_integrands.wls $1 $2 $3 $4 $5 > n02_$1_$2_$3_$4${5:+_$5}.out 2>&1
