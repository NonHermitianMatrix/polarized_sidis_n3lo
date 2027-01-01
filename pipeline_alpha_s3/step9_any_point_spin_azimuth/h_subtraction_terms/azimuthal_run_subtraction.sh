#!/bin/bash
# azimuthal_run_subtraction.sh: Azimuthal, lepton-spin and Z, W sets: submits all jobs of the subtraction.
# azimuthal_run_subtraction.sh <s> <t> <s23> <out> <dep or none> <set> .. (2026-12-28): counterterms of the z sets at a point (login node, after source wait_for_mathematica_licence.sh; submits only):
# per set: one-loop blocks (z1_K1pt), CT_1 (z_ct1), collinear lines (z_ctline, array), combination (z_ct) -> ctst/<pt>.<set>/ct9.m.  <out>: name given to run_one_loop_azimuthal.sh.
set -e
D=/path/to/workdir/detector_test/nnlo; cd $D; S1=$1; T1=$2; Y1=$3; OUT=$4; DEP=$5; shift 5; CD=${CTDIG:-38}
PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g'); P=$D/pt_${PT}_z; mkdir -p $P/logs
ln -sfn $D/multiple_polylog_library.m $P/multiple_polylog_library.m; for f in splitting_kernels.m splitting_kernels_with_gluon_nlo.m word_integrator.m splitting_kernels_helicity.m splitting_kernels_linear_gluon.m azimuthal_sets.m int1fc_$OUT.m k1fc_$OUT; do [ -L $P/$f ] || ln -s $D/$f $P/$f; done
[ "$DEP" = none ] && DP= || DP="-d afterok:$DEP"
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0"
for S in "$@"; do
  O=$D/ctst/$PT.$S; mkdir -p $O/ctl $O/logs; [ -L $P/bornz_$S.m ] || ln -s $D/bornz_$S.m $P/bornz_$S.m
  ENV="export ZSET=$S CTDIR=$P/ CTOUT=$O/ CTPT='$S1,$T1,$Y1' X220_SGG=1 CTDIG=$CD"; W="$ML; $ENV; cd $P; WolframKernel -noprompt -script $D"
  L=$O/lines.txt; bash $D/azimuthal_list_of_lines.sh $S > $L; n=$(wc -l < $L)
  j1=$($SB -J zk_$S -c8 --mem=48G -t 2:00:00 $DP -o $P/logs/K1_$S.log --wrap "$W/azimuthal_one_loop_at_point.wls $OUT $S; [ -s $P/K1z_${S}_out.m ]" 2> /dev/null)
  j2=$($SB -J z1_$S -c4 --mem=32G -t 1:00:00 $DP -o $P/logs/ct1_$S.log --wrap "$W/born_azimuthal.wls $S; $W/azimuthal_subtraction_double_poles.wls; [ -s $P/ct1z_$S.m ]" 2> /dev/null)
  j3=$($SB -J zl_$S -c8 --mem=24G -t ${LTIME:-1:00:00} --array=1-$n -d afterok:$j1 -o $O/logs/ctl_%a.log \
    --wrap "set -- \$(sed -n \${SLURM_ARRAY_TASK_ID}p $L | tr '|' ' '); $ML; $ENV; cd $O; WolframKernel -noprompt -script $D/azimuthal_subtraction_line.wls \$1 \"\$2\" \$3 \$4; [ -s ctl/\$1_\$(echo \$2 | sed 's/<-/_/')_\$3_\$4.m ]" 2> /dev/null)
  j4=$($SB -J zc_$S -c1 --mem=16G -t 0:20:00 -d afterok:$j3:$j2 -o $O/logs/ct.log --wrap "$ML; $ENV; cd $O; WolframKernel -noprompt -script $D/azimuthal_subtraction_terms.wls; [ -s ct9.m ]" 2> /dev/null)
  echo "$(date '+%F %T') counterterm $S at ($S1, $T1, $Y1): K1 $j1, ct1 $j2, $n lines $j3, combination $j4 -> ctst/$PT.$S/ct9.m" | tee -a logs_x01/z/jobs.txt
done
