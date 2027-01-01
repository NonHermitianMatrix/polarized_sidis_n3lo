#!/bin/bash
# y37_ct.sh <v|c> <s> <t> <s23> [ctdig = 38] (2026-12-23, notes 245(i), class 3): helicity blocks HH at a point, replaces y35_ct.sh.
# Run on the login node after "source wkenv.sh": it only submits (jobs of at most 8 cores: they start within minutes).
#   stage v (validation at O(alphaS^2), fixes the signs): Born shapes (y31_born), one-loop block coefficients of the point and of the
#     two lines (y37_K1pt: HH4, HMc), logs/w2.log (y37_w2: qq, qqbar, gq, qg), logs/cmp.log (y37_cmp).  The gg coefficients and
#     logs/w2gg.log come from "y35_ct.sh <s> <t> <s23> 38 <dep> k" (y35_K1gg, y35_w2gg).
#   stage c (after sigH.m is written): flavour sums (y37_K1pt qH), CT_1 (y35_ct1), 48 lines (y37_ctline), combination (y35_ct)
#     -> ctst/<pt>.HH/ct9.m ("CT9" -> {channel, projection} -> eps^-4..0).
# Needs int1fc_<set>.m, k1fc_<set>/ for the sets HH4, HHgg, HMc, qH, K1fc4.m, born_fc.m and pt_<pt>/K1fc_gg_pt.m (UU run at the point).
set -e
D=/path/to/workdir/detector_test/nnlo; cd $D; STAGE=$1; S1=$2; T1=$3; Y1=$4; CD=${5:-38}
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); P=$D/pt_${PT}_HH; O=$D/ctst/$PT.HH; mkdir -p $P/logs $O/ctl $O/logs
need() { for f in "$@"; do [ -L $P/$f ] || [ -e $P/$f ] || ln -s $D/$f $P/$f; [ -e $P/$f ] || { echo "missing input $f"; exit 1; }; done; }
need x213_kernels.m x213g_kernels.m x217_mpl2.m x221_int.m y33_kernH.m born_fc.m K1fc4.m
[ -L $P/K1fc_gg_pt.m ] || ln -s $D/pt_$PT/K1fc_gg_pt.m $P/K1fc_gg_pt.m; [ -e $P/K1fc_gg_pt.m ] || { echo "missing UU input pt_$PT/K1fc_gg_pt.m"; exit 1; }
ENV="export CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' X220_SGG=1 CTDIG=$CD"
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0"; W="$ML; $ENV; cd $P; WolframKernel -noprompt -script $D"
if [ $STAGE = v ]; then
  need int1fc_HH4.m k1fc_HH4 int1fc_HMc.m k1fc_HMc
  [ -L $P/born_fc_HH.m ] || ln -s $D/born_fc_HH.m $P/born_fc_HH.m
  jA=$($SB -J cHv4 -c8 --mem=48G -t 4:00:00 -o $P/logs/K1pt_HH4.log --wrap "$W/y31_born.wls > $D/logs_x01/y30/born_HH.log 2>&1; WolframKernel -noprompt -script $D/y37_K1pt.wls HH4 && WolframKernel -noprompt -script $D/y37_w2.wls > $P/logs/w2.log 2>&1" 2> /dev/null)
  jM=$($SB -J cHvm -c8 --mem=48G -t 4:00:00 -d afterok:$jA -o $P/logs/K1pt_HMc.log --wrap "$W/y37_K1pt.wls HMc && WolframKernel -noprompt -script $D/y37_cmp.wls > $P/logs/cmp.log 2>&1" 2> /dev/null)
  echo "$(date '+%F %T') helicity HH, point ($S1, $T1, $Y1), validation stage: HH4 + w2 $jA, HM comparison $jM -> pt_${PT}_HH/logs/{w2,cmp}.log" | tee -a logs_x01/y20/jobs.txt; exit 0; fi
need sigH.m born_fc_HH.m int1fc_qH.m k1fc_qH K1fc4_HH_pt.m K1fc4_HH_in.m K1fc4_HH_out.m K1fc_gg_HH_pt.m K1fc_gg_HH_in.m K1fc_gg_HH_out.m
jC=$($SB -J cHq -c8 --mem=64G -t 4:00:00 -o $P/logs/K1pt_qH.log --wrap "$W/y37_K1pt.wls qH" 2> /dev/null)
j5=$($SB -J cH1 -c4 --mem=32G -t 2:00:00 -o $P/logs/ct1H.log --wrap "$W/y35_ct1.wls" 2> /dev/null)
j6=$($SB -J cHl -c8 --mem=32G -t 3:00:00 --array=1-48 -d afterok:$jC -o $O/logs/ctl_%a.log \
  --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $D/y35_lines.txt | tr '|' ' '); $ML; $ENV; cd $O; WolframKernel -noprompt -script $D/y37_ctline.wls \$1 \"\$2\" \$3 \$4" 2> /dev/null)
j7=$($SB -J cHc -c1 --mem=16G -t 2:00:00 -d afterok:$j6:$j5 -o $O/logs/ct.log --wrap "$ML; $ENV; cd $O; WolframKernel -noprompt -script $D/y35_ct.wls" 2> /dev/null)
echo "$(date '+%F %T') helicity HH, point ($S1, $T1, $Y1) ctdig $CD: flavour sums $jC, ct1 $j5, lines $j6, combination $j7 -> ctst/$PT.HH/ct9.m" | tee -a logs_x01/y20/jobs.txt
