#!/bin/bash
# y27_ct.sh <s> <t> <s23> [ctdig = 38] [dependency job ids, colon separated] (2026-12-23, notes 245(i), class 5): one-loop coefficients, the
# O(alphaS^2) validation and the counterterms of the two linear-linear gg blocks at a point.  Run on the login node: it only submits.
# Needs int1fc_LLgg.m, k1fc_LLgg/ (y27_k1ll.sh), the UU coefficients pt_<pt>/K1fc_gg_{pt,in,out}.m and those of the one-leg blocks,
# pt_<pt>_LI/K1fc_gg_LI_*.m, pt_<pt>_LO/K1fc_gg_LO_*.m (y23_ct.sh; give its K1gg job ids as dependency if they are still running).
# Output pt_<pt>_LL/K1fc_gg_L22_*.m, K1fc_gg_L33_*.m, logs/w2ll.log (validation), ctst/<pt>.L22/ct9.m, ctst/<pt>.L33/ct9.m.
set -e
D=/path/to/workdir/detector_test/nnlo; cd $D; S1=$1; T1=$2; Y1=$3; CD=${4:-38}; DEP=${5:-}
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); P=$D/pt_${PT}_LL; mkdir -p $P/logs
for f in x213g_kernels.m x217_mpl2.m x221_int.m y23_kernL.m int1fc_LLgg.m k1fc_LLgg; do
  [ -e $P/$f ] || ln -s $D/$f $P/$f; [ -e $P/$f ] || { echo "missing input $f"; exit 1; }; done
for v in pt in out; do
  [ -e $P/K1fc_gg_$v.m ] || ln -s $D/pt_$PT/K1fc_gg_$v.m $P/K1fc_gg_$v.m; [ -e $P/K1fc_gg_$v.m ] || { echo "missing UU input pt_$PT/K1fc_gg_$v.m"; exit 1; }
  for S in LI LO; do [ -L $P/K1fc_gg_${S}_$v.m ] || ln -s $D/pt_${PT}_$S/K1fc_gg_${S}_$v.m $P/K1fc_gg_${S}_$v.m; done; done
ENV0="export CTDIR=$P/ CTPT='$S1,$T1,$Y1' X220_SGG=1 CTDIG=$CD"
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0"
j1=$($SB -J cLLk -c8 --mem=48G -t 4:00:00 ${DEP:+-d afterok:$DEP} -o $P/logs/K1gg.log --wrap "$ML; $ENV0; cd $P; WolframKernel -noprompt -script $D/y27_K1gg.wls && WolframKernel -noprompt -script $D/y27_w2ll.wls > $P/logs/w2ll.log 2>&1" 2> /dev/null)
for S in L22 L33; do mkdir -p $D/ctst/$PT.$S/ctl $D/ctst/$PT.$S/logs; done
j6=$($SB -J cLLl -c8 --mem=32G -t 3:00:00 --array=1-8 -d afterok:$j1 -o $P/logs/ctl_%a.log \
  --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $D/y27_lines.txt | tr '|' ' '); $ML; $ENV0 CTSET=\$1 CTOUT=$D/ctst/$PT.\$1/; cd $D/ctst/$PT.\$1; WolframKernel -noprompt -script $D/y23_ctline.wls \$2 \"\$3\" \$4 \$5" 2> /dev/null)
j7=$($SB -J cLLc -c1 --mem=16G -t 1:00:00 -d afterok:$j6 -o $P/logs/ct.log --wrap "$ML; for S in L22 L33; do $ENV0 CTSET=\$S CTOUT=$D/ctst/$PT.\$S/; cd $D/ctst/$PT.\$S; WolframKernel -noprompt -script $D/y27_ct.wls; done" 2> /dev/null)
echo "$(date '+%F %T') linear-linear gg, point ($S1, $T1, $Y1) ctdig $CD: K1gg + validation $j1, lines $j6, combination $j7 -> ctst/$PT.L22/ct9.m, ctst/$PT.L33/ct9.m" | tee -a logs_x01/y20/jobs.txt
