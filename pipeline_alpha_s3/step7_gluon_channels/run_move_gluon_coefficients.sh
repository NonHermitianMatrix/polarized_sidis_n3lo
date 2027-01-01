#!/bin/bash
# run_move_gluon_coefficients.sh <map file> (array over sources) (2026-12-19, notes 245(g)): for source family A (array task i = i-th of the list below):
# x420_gplug (coefficients onto the identical masters of the targets), then for every target B omega from B's stored class matrices
# (x200gch_transport from=<B transport> kfile=Kfam_g/<B>_from<A>_sl.m tag=gch_<A>).  Transport file, digits, gauge flag of B as in
# logs_x01/family_lists/gluon_transport_more_digits.txt, else gluon_transport_all.txt with 240 digits.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
SRC=(F149 F150 F151 F23 F41 F47 F55 F59 F8); A=${SRC[$((SLURM_ARRAY_TASK_ID-1))]}; MAP=$1
WolframKernel -noprompt -script move_gluon_coefficients_to_shared_masters.wls $A $MAP | tee logs_x01/gom/x420_$A.out
grep -q FAIL logs_x01/gom/x420_$A.out && exit 1
e=0
for B in $(awk -F'|' -v a=$A '$1==a && $3!="NONE" {print $3}' $MAP | sort -u); do
  l=$(grep "^$B|" logs_x01/family_lists/gluon_transport_more_digits.txt); if [ -n "$l" ]; then IFS='|' read F S TF WP GF <<< "$l"; else IFS='|' read F S TF <<< "$(grep "^$B|" logs_x01/family_lists/gluon_transport_all.txt)"; WP=240; GF=; fi
  [ -n "$TF" ] || { echo "$A -> $B: no transport pick"; e=2; continue; }
  G264=; [ "$GF" = g264 ] && G264=g264
  WolframKernel -noprompt -script transport_gluon_channels.wls $B $S '{1/3}' 96 $WP 40 from=$TF kfile=Kfam_g/${B}_from${A}_sl.m tag=gch_$A > logs_x01/gom/gplug_${A}_$B.log 2>&1 || { echo "$A -> $B: x200gch failed"; e=3; }
  echo "$A -> $B: $(tail -1 logs_x01/gom/gplug_${A}_$B.log | tr -d '"')"
done
exit $e
