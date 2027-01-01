#!/bin/bash
# run_gluon_transport.sh (2026-12-19, notes 245(g)) = run_gluon_transport_v1.sh with list lines fam|suf|file|digits|g264 (digits and gauge flag of the stored
#   transport file, which the from= check of x200gch compares).
# run_gluon_transport_v1.sh <list> <tags> (2026-12-18, notes item 245): omega of the gluon channels of one family from stored class matrices.
# Array task i = line i of <list>, lines fam|suf|transport file in Kfam (the format of the picks list of the sum); <tags> e.g. _g1,_g2.
# Steps: x246_gK (gluon K on the production master list) -> x200gch_transport from=<transport file> kfile=Kfam_g/<fam>_sl.m tag=gch.
# Stops (exit 3) when a tag is not reduced yet, and (exit 4) when the gluon amplitude has coefficients on masters outside the
# production list: those need their own values first.  Uses the step-4 constants Kfam/<fam><suf>_c166q.m as they are at run time.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
IFS='|' read F SUF TF WP GF < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); TAGS=$2
[ -n "$F" ] && [ -n "$TF" ] && [ -n "$TAGS" ] || { echo "list line or tags missing"; exit 2; }
for g in ${TAGS//,/ }; do
  [ -s Kfam_g/$F${g}_sl.m ] && continue
  [ -e kf/$F$g/x87.out ] && [ ! -s kf/$F$g/targets ] && { echo "$F$g: no integrals"; continue; }
  echo "$F$g: reduction not finished"; exit 3
done
WolframKernel -noprompt -script gluon_amplitude_coefficients.wls $F $TAGS | tee logs_x01/family_lists/x246_gK_$F.out
tr -d '"' < logs_x01/family_lists/x246_gK_$F.out | grep -q 'keys with coefficients on other masters 0;' || { echo "$F: masters outside the production list"; exit 4; }
G264=; [ "$GF" = g264 ] && G264=g264
WolframKernel -noprompt -script transport_gluon_channels.wls $F $SUF '{1/3}' 96 $WP 40 from=$TF kfile=Kfam_g/${F}_sl.m tag=gch $G264
