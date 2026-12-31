#!/bin/bash
# y217_final.sh (2026-12-31): node values -> cl3/nodes.txt, comparison with the published F_L -> cl3/compare.log
#SBATCH -J cl3n
#SBATCH -c 1
#SBATCH --mem=10G
#SBATCH -t 0:30:00
#SBATCH -o /path/to/workdir/detector_test/nnlo/cl3/logs/final_%j.log
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; WolframKernel -noprompt -script y210_nodes.wls && /u/local/apps/anaconda3/2023.09-0/bin/python3 -u y211_cmp.py cl3 | tee cl3/compare.log
