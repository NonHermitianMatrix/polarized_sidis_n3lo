#!/bin/bash
# evaluate_flavour_change.sh: F1, F2 of q -> q' and q -> qbar' (another flavour), unpolarized and helicity.
# evaluate_flavour_change.sh <s> <t> <s23>        F-hat_1, F-hat_2 of q -> q' and q -> qbar' (q' another flavour) at O(alphaS^3), s23 > 0, at the point
#                                 (rationals, Q = mu = 1); unpolarized, and the helicity block if evaluate_polarized.sh was run at the point.
# evaluate_flavour_change.sh show <s> <t> <s23>   plain numbers (N = 3) and pole residuals.  Labels in the output: cm1 = r, cm2 = r^2, r = e_q'/e_q.
# Needs the run of the same point first: evaluate_unpolarized.sh <s> <t> <s23> (masters, counterterm lines in_g_u_gq, out_u_g_qg).  Login node: it only submits.
# (2026-12-28; steps of y185_run.sh, y189_run.sh with the stored traces.)  Output hatqo_<pt>.m, hatqoHH_<pt>.m; logs in logs_x01/pt3/<pt>/qo/.
D=/path/to/workdir/detector_test/nnlo; cd $D
[ "$1" = show ] && { SHOW=1; shift; }; [ $# = 3 ] || { sed -n 3,7p $0; exit 2; }
S=$1; T=$2; Y=$3; PT=$(echo "${S}_${T}_${Y}" | sed 's|/|o|g; s|-|m|g')
if [ -n "$SHOW" ]; then for f in hatqo_$PT.m hatqoHH_$PT.m; do [ -s $f ] || { echo "== $f: no result yet"; continue; }; echo "== $f"
  srun -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS -c1 --mem=8G -t 00:10:00 bash -c "module load mathematica/15.0; cd $D; WolframKernel -noprompt -script print_hats.wls $f 20" 2> /dev/null | tr -d '"'; done; exit 0; fi
source $D/wait_for_mathematica_licence.sh; A=$D/pt_$PT; O=$D/ctst/$PT; L=$D/logs_x01/pt3/$PT/qo; mkdir -p $L
[ "$(ls Kfam/*_ev517_$PT.m 2> /dev/null | wc -l)" = "$(wc -l < fams_all.txt)" ] || { echo "masters missing at the point: run  bash evaluate_unpolarized.sh $S $T $Y  first and wait for it"; exit 1; }
[ "$(basename "$(readlink $A/multiple_polylog_library.m)")" = multiple_polylog_library.m ] || { echo "$A does not link the corrected cut library multiple_polylog_library.m"; exit 1; }
for f in in_g_u_gq out_u_g_qg; do for p in G PP; do [ -s $O/ctl/${f}_$p.m ] || { echo "missing counterterm line ${f}_$p of evaluate_unpolarized.sh"; exit 1; }; done; done
for f in K1fc_qo.m splitting_kernels_with_gluon_nlo.m splitting_kernels.m word_integrator.m; do [ -e $A/$f ] || ln -s $D/$f $A/$f; done
for t in qo qoh; do [ -s flavour_change_folders_$t.txt ] || for F in $(cat fams_all.txt); do [ -s kf/${F}_$t/outs_ampE.txt ] && echo ${F}_$t; done > flavour_change_folders_$t.txt; done
SB="sbatch --parsable -A YOUR_ACCOUNT -p YOUR_PARTITION -q YOUR_QOS"; ML="module load mathematica/15.0"; WK="WolframKernel -noprompt -script $D"; MAP=logs_x01/family_lists/shared_masters.txt
sub() { local j; j=$("$@" 2>> $L/sbatch.err < /dev/null); [ -n "$j" ] || { echo "not submitted: ${*:1:12} ..." >&2; exit 1; }; echo $j; }
E="$ML; export CTDIR=$A/ CTOUT=$O/ CTPT='$S,$T,$Y'"
k=$(sub $SB -J fq_k -c4 --mem=100G -t 4:00:00 --array=1-$(wc -l < flavour_change_folders_qo.txt) -o $L/k_%a.log coefficients_at_point_flavour_change.sh qo $S $T $Y) || exit 1
c1=$(sub $SB -J fq_1 -c4 --mem=32G -t 2:00:00 -o $L/ct1.log --wrap "$E; cd $O; $WK/flavour_change_subtraction_double_poles.wls") || exit 1
c2=$(sub $SB -J fq_l -c8 --mem=32G -t 3:00:00 --array=0-11 -o $L/ctl_%a.log --wrap "$E; bash $D/flavour_change_run_lines.sh") || exit 1
c3=$(sub $SB -J fq_c -c1 --mem=16G -t 1:00:00 -d afterok:$c1:$c2 -o $L/ct.log --wrap "$E; cd $O; $WK/flavour_change_subtraction_terms.wls") || exit 1
a=$(sub $SB -J fq_a -c8 --mem=64G -t 2:00:00 -d afterok:$k:$c3 -o $L/as.log --wrap "$ML; cd $D; $WK/sum_flavour_change_at_point.wls $S $T $Y fams_all.txt $MAP ctst/$PT 1 none") || exit 1
echo "$(date '+%F %T') fhat_qo ($S, $T, $Y): rows $k, counterterm $c1 $c2 $c3, sum $a -> hatqo_$PT.m" | tee -a logs_x01/x519_jobs.txt
# helicity block
H=$D/pt_${PT}_HH; OH=$D/ctst/$PT.HHqo; for f in in_g_u_gq out_u_g_qg; do for p in G PP; do [ -s ctst/$PT.HH/ctl/${f}_$p.m ] || { echo "helicity: run  bash evaluate_polarized.sh $S $T $Y  first, then evaluate_flavour_change.sh again"; exit 0; }; done; done
mkdir -p $OH/ctl; for f in in_g_u_gq out_u_g_qg; do for p in G PP; do [ -e $OH/ctl/${f}_$p.m ] || ln -s $D/ctst/$PT.HH/ctl/${f}_$p.m $OH/ctl/${f}_$p.m; done; done
for f in int1fc_qoH.m k1fc_qoH; do [ -e $H/$f ] || ln -s $D/$f $H/$f; done
E="$ML; export CTDIR=$H/ CTOUT=$OH/ CTPT='$S,$T,$Y' X220_SGG=1 CTDIG=38"
k=$(sub $SB -J fq_hk -c4 --mem=100G -t 4:00:00 --array=1-$(wc -l < flavour_change_folders_qoh.txt) -o $L/hk_%a.log coefficients_at_point_flavour_change.sh qoh $S $T $Y) || exit 1
o=$(sub $SB -J fq_ho -c8 --mem=48G -t 4:00:00 -o $L/honeloop.log --wrap "$E; cd $H; $WK/flavour_change_helicity_one_loop.wls qoH") || exit 1
c1=$(sub $SB -J fq_h1 -c4 --mem=32G -t 2:00:00 -o $L/hct1.log --wrap "$E; cd $OH; $WK/flavour_change_helicity_subtraction_double_poles.wls") || exit 1
c2=$(sub $SB -J fq_hl -c8 --mem=32G -t 3:00:00 --array=0-15 -d afterok:$o -o $L/hctl_%a.log --wrap "$E; bash $D/flavour_change_helicity_run_lines.sh") || exit 1
c3=$(sub $SB -J fq_hc -c1 --mem=16G -t 1:00:00 -d afterok:$c1:$c2 -o $L/hct.log --wrap "$E; cd $OH; $WK/flavour_change_helicity_subtraction_terms.wls") || exit 1
b=$(sub $SB -J fq_ha -c8 --mem=64G -t 2:00:00 -d afterok:$k:$c3:$a -o $L/has.log --wrap "$ML; cd $D; $WK/sum_flavour_change_helicity_at_point.wls $S $T $Y fams_all.txt $MAP ctst/$PT.HHqo 1 none") || exit 1
echo "$(date '+%F %T') fhat_qo helicity ($S, $T, $Y): rows $k, counterterm $o $c1 $c2 $c3, sum $b -> hatqoHH_$PT.m" | tee -a logs_x01/x519_jobs.txt
