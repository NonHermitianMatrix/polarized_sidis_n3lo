#!/bin/bash
# y35_ct.sh <s> <t> <s23> [ctdig = 38] [dependency job ids, colon separated] (2026-12-23, notes 245(i), class 3): counterterms of the helicity
# blocks HH of all five channels at a point, and the O(alphaS^2) validation of the gg block.  Run on the login node after
# "source wkenv.sh": it only submits.  Needs sigH.m (channel signs), born_fc_HH.m, K1fc4_HH.m (y31_K1, y31_born), K1fc_q_HH.m (y35_k1q.sh,
# y35_K1q), int1fc_HHgg.m, k1fc_HHgg/ (y27c_k1p.sh HHgg gg_HH), the UU gg coefficients pt_<pt>/K1fc_gg_pt.m and born_fc.m.
# Output pt_<pt>_HH/K1fc_gg_HH_*.m, logs/w2gg.log (validation), ctst/<pt>.HH/ct9.m ("CT9" -> {channel, projection} -> eps^-4..0).
# Stage "k" (6th argument) submits only the gg coefficients and the validation (before sigma_gg is in sigH.m).
set -e
D=/path/to/workdir/detector_test/nnlo; cd $D; S1=$1; T1=$2; Y1=$3; CD=${4:-38}; DEP=${5:-}; STAGE=${6:-all}
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); P=$D/pt_${PT}_HH; O=$D/ctst/$PT.HH; mkdir -p $P/logs $O/ctl $O/logs
for f in x213_kernels.m x213g_kernels.m x217_mpl2.m x221_int.m y33_kernH.m sigH.m born_fc.m born_fc_HH.m K1fc4_HH.m K1fc_q_HH.m int1fc_HHgg.m k1fc_HHgg; do
  [ -L $P/$f ] || ln -s $D/$f $P/$f; [ -n "$DEP" ] || [ $STAGE = k ] || [ -e $P/$f ] || { echo "missing input $f"; exit 1; }; done
[ -L $P/K1fc_gg_pt.m ] || ln -s $D/pt_$PT/K1fc_gg_pt.m $P/K1fc_gg_pt.m; [ -e $P/K1fc_gg_pt.m ] || { echo "missing UU input pt_$PT/K1fc_gg_pt.m"; exit 1; }
ENV="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' X220_SGG=1 CTDIG=$CD"
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0"; W="$ML; $ENV; cd $P; WolframKernel -noprompt -script $D"
if [ $STAGE = k ]; then
  j1=$($SB -J cHk -c8 --mem=48G -t 4:00:00 ${DEP:+-d afterok:$DEP} -o $P/logs/K1gg.log --wrap "$W/y35_K1gg.wls && WolframKernel -noprompt -script $D/y35_w2gg.wls > $P/logs/w2gg.log 2>&1" 2> /dev/null)
  echo "$(date '+%F %T') helicity HH, point ($S1, $T1, $Y1): gg coefficients + validation $j1 -> pt_${PT}_HH/logs/w2gg.log" | tee -a logs_x01/y20/jobs.txt; exit 0; fi
j5=$($SB -J cH1 -c4 --mem=32G -t 2:00:00 ${DEP:+-d afterok:$DEP} -o $P/logs/ct1H.log --wrap "$W/y35_ct1.wls" 2> /dev/null)
j6=$($SB -J cHl -c8 --mem=32G -t 3:00:00 --array=1-48 ${DEP:+-d afterok:$DEP} -o $O/logs/ctl_%a.log \
  --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $D/y35_lines.txt | tr '|' ' '); $ML; $ENV; cd $O; WolframKernel -noprompt -script $D/y35_ctline.wls \$1 \"\$2\" \$3 \$4" 2> /dev/null)
j7=$($SB -J cHc -c1 --mem=16G -t 2:00:00 -d afterok:$j6:$j5 -o $O/logs/ct.log --wrap "$ML; $ENV; cd $O; WolframKernel -noprompt -script $D/y35_ct.wls" 2> /dev/null)
echo "$(date '+%F %T') helicity HH, point ($S1, $T1, $Y1) ctdig $CD: ct1 $j5, lines $j6, combination $j7 -> ctst/$PT.HH/ct9.m" | tee -a logs_x01/y20/jobs.txt
