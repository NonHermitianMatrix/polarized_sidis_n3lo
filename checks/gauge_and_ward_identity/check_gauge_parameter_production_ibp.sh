#!/bin/bash
# check_gauge_parameter_production_ibp.sh (2026-12-19, notes 244(aw)) = x253_wiy.sh for the gauge-parameter records (gch/fs_qqbar_UU_XI, tag _xiP): production IBP system, families whose amplitude-only reduction (check_gauge_parameter_reduction) left pseudo-masters.
# check_gauge_parameter_production_ibp.sh <stage> <list> [workers] (2026-12-18, notes item 246): Ward-identity projection QP of the q qbar channel, reduced with the
# PRODUCTION IBP system of each family (kf/<fam>/input_kira read through links; the amplitude-only seeds of run_gluon_family_reduction_v1.sh leave
# pseudo-masters, F7) and at the point s23 = 1/3: omega at y_e = 1/3 needs K only there (x200: K /. s23 -> y_e), so Ratracer
# reconstructs in d alone (the reconstruction in (s23, d) costs as much as the production one, F2: 252 s against 233 s).
#   pack  [workers] workers in one job; each takes the next unclaimed family of <list> (one name per line; claim = mkdir kf/<fam>_xiP)
#   fam   family = line i of <list>: x88g (AMP equations of gch/fs_qqbar_UU_XI) -> Ratracer -> x89g -> Kfam_g/<fam>_xiP_sl.m
#   om    line i of <list> (fam|suf|transport file|g264|digits): map_coefficients_to_production_masters (output _xiPK, certificate at s23 = 1/3) -> transport_gluon_channels tag=wi
#   tot   sum over families (sum_ward_identity_over_families.wls)
R=/path/to/workdir/detector_test/nnlo; T=logs_x01/family_lists
module load mathematica/15.0; cd $R || exit 1
i=${SLURM_ARRAY_TASK_ID:-0}
export GF_TAG=_xiP GF_FS=gch/fs_qqbar_UU_XI RAT_SET="set s 3 set t -1/2 set s23 1/3" RAT_SUF=_sl
case $1 in
pack)
  L=$2; NP=${3:-4}
  worker() { while read F; do mkdir kf/${F}_xiP 2>/dev/null || continue
      n=$(grep -n -x "$F" $L | cut -d: -f1)
      SLURM_ARRAY_TASK_ID=$n SLURM_CPUS_PER_TASK=1 bash $R/check_gauge_parameter_production_ibp.sh fam $L > logs_x01/x253_xiPfam_$n.log 2>&1 < /dev/null; done < $L; }
  for w in $(seq $NP); do worker & done; wait ;;
fam)
  F=$(sed -n "${i}p" $2); [ -n "$F" ] || { echo "no family at line $i"; exit 2; }
  D=kf/${F}_xiP; mkdir -p $D
  [ -s allch_e/gch/fs_qqbar_UU_XI/$F.m ] || { echo "$F: no integrals of this channel" | tee $D/none.txt; exit 0; }
  [ -d kf/$F/input_kira/$F ] && [ -d kf/$F/sectormappings/$F ] || { echo "$F: no production IBP system"; exit 1; }
  ln -sfn $R/kf/$F/input_kira $D/input_kira; ln -sfn $R/kf/$F/sectormappings $D/sectormappings
  WolframKernel -noprompt -script write_ratracer_equations_gluon.wls $F > $D/x88.out 2>&1 || { echo "$F: x88g failed"; cat $D/x88.out; exit 1; }
  bash run_ratracer_amplitude_reduction_gluon_no_optimize.sh $F; [ -s $D/K_amp_sl.txt ] || { echo "$F: no K_amp"; cat $D/rat_done_amp_sl.txt; exit 1; }
  WolframKernel -noprompt -script read_amplitude_coefficients_gluon.wls $F > $D/x89.out 2>&1; e=$?; cat $D/x89.out; cat $D/rat_done_amp_sl.txt; exit $e ;;
om)
  IFS='|' read F SUF TF G264 DIG < <(sed -n "${i}p" $2)
  [ -n "$F" ] && [ -n "$TF" ] && [ -n "$DIG" ] || { echo "list line missing"; exit 2; }
  if [ ! -s Kfam_g/${F}_xiP_sl.m ]; then
    [ -e kf/${F}_xiP/none.txt ] && { echo "$F: no integrals of this channel"; exit 0; }
    echo "$F: reduction not finished"; exit 3
  fi
  WolframKernel -noprompt -script map_coefficients_to_production_masters.wls $F _xiP _xiPK 1/3 | tee $T/x246y_xiP_$F.out
  tr -d '"' < $T/x246y_xiP_$F.out | grep -q 'keys with coefficients on other masters 0;' || { echo "$F: coefficients on masters with a cut outside the production list"; exit 4; }
  WolframKernel -noprompt -script transport_gluon_channels.wls $F $SUF '{1/3}' 96 $DIG 40 from=$TF kfile=Kfam_g/${F}_xiPK_sl.m tag=xi $G264 ;;
tot)
  WolframKernel -noprompt -script sum_ward_identity_over_families.wls $T/wi_tr.txt $T/cut_sets.txt $T/wi_cutfams.txt wi_sum.m ;;
*) echo "unknown stage $1"; exit 2 ;;
esac
