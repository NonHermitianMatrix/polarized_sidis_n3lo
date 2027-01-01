#!/bin/bash
# z_ct.sh <s> <t> <s23> <out> <dep or none> <set> .. (2026-12-28): counterterms of the z sets at a point (login node, after source wkenv.sh; submits only):
# per set: one-loop blocks (z1_K1pt), CT_1 (z_ct1), collinear lines (z_ctline, array), combination (z_ct) -> ctst/<pt>.<set>/ct9.m.  <out>: name given to z1_prep.sh.
set -e
D=/path/to/workdir/detector_test/nnlo; cd $D; S1=$1; T1=$2; Y1=$3; OUT=$4; DEP=$5; shift 5; CD=${CTDIG:-38}
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); P=$D/pt_${PT}_z; mkdir -p $P/logs
ln -sfn $D/x217_mpl3.m $P/x217_mpl2.m; for f in x213_kernels.m x213g_kernels.m x221_int.m y33_kernH.m y23_kernL.m zblk.m int1fc_$OUT.m k1fc_$OUT; do [ -L $P/$f ] || ln -s $D/$f $P/$f; done
[ "$DEP" = none ] && DP= || DP="-d afterok:$DEP"
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0"
for S in "$@"; do
  O=$D/ctst/$PT.$S; mkdir -p $O/ctl $O/logs; [ -L $P/bornz_$S.m ] || ln -s $D/bornz_$S.m $P/bornz_$S.m
  ENV="export ZSET=$S CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' X220_SGG=1 CTDIG=$CD"; W="$ML; $ENV; cd $P; WolframKernel -noprompt -script $D"
  L=$O/lines.txt; bash $D/z_lines.sh $S > $L; n=$(wc -l < $L)
  j1=$($SB -J zk_$S -c8 --mem=48G -t 2:00:00 $DP -o $P/logs/K1_$S.log --wrap "$W/z1_K1pt.wls $OUT $S; [ -s $P/K1z_${S}_out.m ]" 2> /dev/null)
  j2=$($SB -J z1_$S -c4 --mem=32G -t 1:00:00 $DP -o $P/logs/ct1_$S.log --wrap "$W/z_born.wls $S; $W/z_ct1.wls; [ -s $P/ct1z_$S.m ]" 2> /dev/null)
  j3=$($SB -J zl_$S -c8 --mem=24G -t ${LTIME:-1:00:00} --array=1-$n -d afterok:$j1 -o $O/logs/ctl_%a.log \
    --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $L | tr '|' ' '); $ML; $ENV; cd $O; WolframKernel -noprompt -script $D/z_ctline.wls \$1 \"\$2\" \$3 \$4; [ -s ctl/\$1_\$(echo \$2 | sed 's/<-/_/')_\$3_\$4.m ]" 2> /dev/null)
  j4=$($SB -J zc_$S -c1 --mem=16G -t 0:20:00 -d afterok:$j3:$j2 -o $O/logs/ct.log --wrap "$ML; $ENV; cd $O; WolframKernel -noprompt -script $D/z_ct.wls; [ -s ct9.m ]" 2> /dev/null)
  echo "$(date '+%F %T') counterterm $S at ($S1, $T1, $Y1): K1 $j1, ct1 $j2, $n lines $j3, combination $j4 -> ctst/$PT.$S/ct9.m" | tee -a logs_x01/z/jobs.txt
done
