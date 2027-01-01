#!/bin/bash
# reduce_todd_extra_masters.sh: Expresses the extra master integrals of this reduction by the stored ones.
# reduce_todd_extra_masters.sh <integral list> <famlist> <s1> <t1> <y1> (2026-12-25; array task i = i-th family of <famlist>)
# The masters of the pair-cut systems (kf/<F>_hz) whose value is A of the integral but which are not stored masters of the family:
# their reduction to the stored masters in the usual system.  <integral list>: lines "<F> <index vector>".
# Writes kf/<F>_cm/{extra.eqns (AMP[0,0,j] = j-th integral of the family in the list), amp_map.m ({"cm", index vector} per row),
# keep_E.txt (as reduce_polarized_set.sh), sectormappings} and runs reduce_polarized_set.sh on it (own Kira system from the targets alone, no old seed lines).
D=/path/to/workdir/detector_test/nnlo; cd $D
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $2); [ -n "$F" ] || { echo "no family for task $SLURM_ARRAY_TASK_ID"; exit 1; }
SRC=kf/${F}_cm; mkdir -p $SRC logs_x01/y24
B=; for e in $F ${F}_g1 ${F}_g2; do [ -d kf/$e/config ] && [ -d kf/$e/sectormappings ] && { B=$e; break; }; done
[ -n "$B" ] || { echo "$F: no configuration of the family"; exit 1; }
if ! grep -q AMP $SRC/extra.eqns 2> /dev/null; then
  [ -e $SRC/sectormappings ] || ln -s $(readlink -f kf/$B/sectormappings) $SRC/sectormappings
  grep "^$F " $1 | cut -d' ' -f2 > $SRC/cm_list.txt; [ -s $SRC/cm_list.txt ] || { echo "$F: no integral in $1"; exit 1; }
  awk -v fam=$F '{ printf "AMP[0,0,%d]*(-1)\n%s[%s]*(1)\n\n", NR, fam, $1 }' $SRC/cm_list.txt > $SRC/extra.eqns
  awk 'BEGIN { printf "{" } { printf "%s{\"cm\", {%s}}", (NR > 1 ? ", " : ""), $1 } END { print "}" }' $SRC/cm_list.txt > $SRC/amp_map.m
  tr -d '\n ' < Kfam/${F}_sl_disc.m | grep -o '"Masters"->{[^}]*}' | grep -o "$F\[[-0-9,]*\]" | sed 's/^/CO[*,/; s/$/]/' > $SRC/keep_E.txt
  grep "^$F|" logs_x01/family_lists/shared_masters.txt | cut -d'|' -f2 | sort -u | sed "s/.*/CO[*,$F[&]]/" >> $SRC/keep_E.txt
  sort -u -o $SRC/keep_E.txt $SRC/keep_E.txt; [ -s $SRC/keep_E.txt ] || { echo "$F: no keep patterns"; exit 1; }
fi
bash reduce_polarized_set.sh $2 cm fs_gg_TSh_sm,fs_gg_TAh_sm,fs_gq_TMh_sm,fs_qg_TMh_sm $3 $4 $5 none > logs_x01/y24/cm_$F.log 2>&1; RC=$?
echo "${F}_cm masters before the keep list: $(tr '\n' ' ' < $SRC/masters_amp.txt 2> /dev/null | cut -c1-3000)" >> logs_x01/y24/cm_$F.log
exit $RC
