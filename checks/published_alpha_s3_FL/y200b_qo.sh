#!/bin/bash
# y200b_qo.sh <t> <s23> <masters job> <counterterm job> (2026-12-31) = first block of fhat_qo.sh at s = 61/20 with the masters of y200b_line.wls.
D=/path/to/workdir/detector_test/nnlo; cd $D; S=61/20; T=$1; Y=$2; je=$3; jc=$4; PT=$(echo "${S}_${T}_${Y}" | sed 's|/|o|g; s|-|m|g')
source $D/wkenv.sh; A=$D/pt_$PT; O=$D/ctst/$PT; L=$D/logs_x01/pt3/$PT/qo; mkdir -p $L
[ "$(basename "$(readlink $A/x217_mpl2.m)")" = x217_mpl3.m ] || { echo "$A does not link the corrected cut library x217_mpl3.m"; exit 1; }
for f in K1fc_qo.m x213g_kernels.m x213_kernels.m x221_int.m; do [ -e $A/$f ] || ln -s $D/$f $A/$f; done
for t in qo qoh; do [ -s y192_dirs_$t.txt ] || for F in $(cat fams_all.txt); do [ -s kf/${F}_$t/outs_ampE.txt ] && echo ${F}_$t; done > y192_dirs_$t.txt; done
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0"; WK="WolframKernel -noprompt -script $D"; MAP=logs_x01/x269b_tmp/x419_map_all.txt
sub() { local j; j=$("$@" 2>> $L/sbatch.err < /dev/null); [ -n "$j" ] || { echo "not submitted: ${*:1:12} ..." >&2; exit 1; }; echo $j; }
E="$ML; export CTDIR=$A/ CTOUT=$O/ CTPT='$S,$T,$Y'"
k=$(sub $SB -J cl3qo -c4 --mem=100G -t 4:00:00 --array=1-15 -o $L/k_%a.log --wrap "cd $D; r=0; for i in \$(seq \$(( (SLURM_ARRAY_TASK_ID-1)*5+1 )) \$(( SLURM_ARRAY_TASK_ID*5 ))); do [ \$i -le 73 ] && { SLURM_ARRAY_TASK_ID=\$i bash y192_rows.sh qo $S $T $Y || r=1; }; done; exit \$r") || exit 1
c1=$(sub $SB -J fq_1 -c4 --mem=32G -t 2:00:00 -o $L/ct1.log --wrap "$E; cd $O; $WK/y182_ct1.wls") || exit 1
c2=$(sub $SB -J fq_l -c8 --mem=32G -t 3:00:00 -d afterany:$jc --array=0-11 -o $L/ctl_%a.log --wrap "$E; bash $D/y182_lines.sh") || exit 1
c3=$(sub $SB -J fq_c -c1 --mem=16G -t 1:00:00 -d afterok:$c1:$c2 -o $L/ct.log --wrap "$E; cd $O; $WK/y182_ct.wls") || exit 1
a=$(sub $SB -J fq_a -c8 --mem=64G -t 2:00:00 -d afterok:$k:$c3,afterany:$je -o $L/as.log --wrap "$ML; cd $D; $WK/y200b_qoasm.wls $S $T $Y fams_all.txt $MAP ctst/$PT 1 hz100") || exit 1
echo "$(date '+%F %T') fhat_qo ($S, $T, $Y): rows $k, counterterm $c1 $c2 $c3, sum $a -> hatqo_$PT.m" | tee -a logs_x01/x519_jobs.txt
