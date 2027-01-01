#!/bin/bash
# flavour_change_on_line.sh: q -> q' and q -> qbar' at the points of the line
# flavour_change_on_line.sh <t> <s23> <masters job> <counterterm job> (2026-12-31) = first block of evaluate_flavour_change.sh at s = 61/20 with the masters of integrals_on_line.wls.
D=/path/to/workdir/detector_test/nnlo; cd $D; S=61/20; T=$1; Y=$2; je=$3; jc=$4; PT=$(echo "${S}_${T}_${Y}" | sed 's|/|o|g; s|-|m|g')
source $D/wait_for_mathematica_licence.sh; A=$D/pt_$PT; O=$D/ctst/$PT; L=$D/logs_x01/pt3/$PT/qo; mkdir -p $L
[ "$(basename "$(readlink $A/multiple_polylog_library.m)")" = multiple_polylog_library.m ] || { echo "$A does not link the corrected cut library multiple_polylog_library.m"; exit 1; }
for f in K1fc_qo.m splitting_kernels_with_gluon_nlo.m splitting_kernels.m word_integrator.m; do [ -e $A/$f ] || ln -s $D/$f $A/$f; done
for t in qo qoh; do [ -s flavour_change_folders_$t.txt ] || for F in $(cat fams_all.txt); do [ -s kf/${F}_$t/outs_ampE.txt ] && echo ${F}_$t; done > flavour_change_folders_$t.txt; done
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0"; WK="WolframKernel -noprompt -script $D"; MAP=logs_x01/family_lists/shared_masters.txt
sub() { local j; j=$("$@" 2>> $L/sbatch.err < /dev/null); [ -n "$j" ] || { echo "not submitted: ${*:1:12} ..." >&2; exit 1; }; echo $j; }
E="$ML; export CTDIR=$A/ CTOUT=$O/ CTPT='$S,$T,$Y'"
k=$(sub $SB -J cl3qo -c4 --mem=100G -t 4:00:00 --array=1-15 -o $L/k_%a.log --wrap "cd $D; r=0; for i in \$(seq \$(( (SLURM_ARRAY_TASK_ID-1)*5+1 )) \$(( SLURM_ARRAY_TASK_ID*5 ))); do [ \$i -le 73 ] && { SLURM_ARRAY_TASK_ID=\$i bash coefficients_at_point_flavour_change.sh qo $S $T $Y || r=1; }; done; exit \$r") || exit 1
c1=$(sub $SB -J fq_1 -c4 --mem=32G -t 2:00:00 -o $L/ct1.log --wrap "$E; cd $O; $WK/flavour_change_subtraction_double_poles.wls") || exit 1
c2=$(sub $SB -J fq_l -c8 --mem=32G -t 3:00:00 -d afterany:$jc --array=0-11 -o $L/ctl_%a.log --wrap "$E; bash $D/flavour_change_run_lines.sh") || exit 1
c3=$(sub $SB -J fq_c -c1 --mem=16G -t 1:00:00 -d afterok:$c1:$c2 -o $L/ct.log --wrap "$E; cd $O; $WK/flavour_change_subtraction_terms.wls") || exit 1
a=$(sub $SB -J fq_a -c8 --mem=64G -t 2:00:00 -d afterok:$k:$c3,afterany:$je -o $L/as.log --wrap "$ML; cd $D; $WK/assemble_flavour_change_on_line.wls $S $T $Y fams_all.txt $MAP ctst/$PT 1 hz100") || exit 1
echo "$(date '+%F %T') fhat_qo ($S, $T, $Y): rows $k, counterterm $c1 $c2 $c3, sum $a -> hatqo_$PT.m" | tee -a logs_x01/x519_jobs.txt
