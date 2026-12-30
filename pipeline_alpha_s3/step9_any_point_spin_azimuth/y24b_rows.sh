#!/bin/bash
# y24b_rows.sh (2026-12-24) = y24_rows.sh calling y12i_k.sh (union of the exports without repeated equations).
# y24_rows.sh <famlist> <tag> <fs list> <s1> <t1> <y1> (2026-12-23, notes 245(i), class 4): array task i = i-th family of <famlist>.
# Amplitude rows of the linear-gluon blocks on the production masters, exact in d at the point, in kf/<F>_<tag>:
#   tag l1 with fs list fs_gq_LI_sm,fs_qg_LO_sm (one gluon), tag l2 with fs_gg_LI_sm,fs_gg_LO_sm (gg); the family sums are those of
#   y11_famsum.wls on the insertion v v (label ca kept as a monomial exponent, set at the point by the assembly).
# No new IBP export: the system is the union of the exports that exist for the family (kf/<F>, _g1, _g2 and the special ones of F93,
# F41), as y12e / y12h; y16b_guard.py <tag> afterwards shows whether every cut integral was reduced.
#   (1) x88g_ratsetup_family.wls (AMP equations, amp_map.m; GF_TAG = _<tag>, GF_FS = <fs list>), keep list as y12d_k.sh;
#   (2) y12h_k.sh: trace with s, t, s23, d generic (saved), values at the point (or on the line through it), K_ampE_<pt>.txt.
D=/path/to/workdir/detector_test/nnlo; cd $D; module load mathematica/15.0
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); TAG=$2; FS=$3; S1=$4; T1=$5; Y1=$6; DIR=${F}_$TAG; SRC=$D/kf/$DIR
has=0; for fs in ${FS//,/ }; do [ -s allch_e/$fs/$F.m ] && has=1; done; [ $has = 1 ] || { echo "$F: no family sum in $FS"; exit 0; }
EXPS=; seen=
for e in $F ${F}_g1 ${F}_g2 ${F}_g1s3 ${F}_g2s3 ${F}_g2q; do
  ls kf/$e/input_kira/$F/*.kira.gz > /dev/null 2>&1 || continue
  rp=$(readlink -f kf/$e/input_kira); case " $seen " in *" $rp "*) continue;; esac; seen="$seen $rp"; EXPS="$EXPS $e"; done
[ -n "$EXPS" ] || { echo "$DIR: no IBP export"; exit 1; }
if ! grep -q AMP $SRC/extra.eqns 2> /dev/null; then
  mkdir -p $SRC; B=$(echo $EXPS | cut -d' ' -f1)
  [ -e $SRC/sectormappings ] || ln -s $(readlink -f kf/$B/sectormappings) $SRC/sectormappings
  GF_TAG=_$TAG GF_FS=$FS WolframKernel -noprompt -script x88g_ratsetup_family.wls $F > $SRC/x88.out 2>&1 || { echo "$DIR: setup failed: $(tail -2 $SRC/x88.out | tr '\n' ' ')"; exit 1; }
  grep -q AMP $SRC/extra.eqns || { echo "$DIR: no AMP equation ($(tail -3 $SRC/x88.out | head -1))"; exit 0; }
  tr -d '\n ' < Kfam/${F}_sl_disc.m | grep -o '"Masters"->{[^}]*}' | grep -o "$F\[[-0-9,]*\]" | sed 's/^/CO[*,/; s/$/]/' > $SRC/keep_E.txt
  grep "^$F|" logs_x01/x269b_tmp/x419_map_all.txt | cut -d'|' -f2 | sort -u | sed "s/.*/CO[*,$F[&]]/" >> $SRC/keep_E.txt
  sort -u -o $SRC/keep_E.txt $SRC/keep_E.txt; [ -s $SRC/keep_E.txt ] || { echo "$DIR: no keep patterns"; exit 1; }
fi
echo "$DIR: exports$EXPS; $(grep -c '^AMP' $SRC/extra.eqns) AMP equations"
exec bash y12i_k.sh $F $DIR $DIR $S1 $T1 $Y1 $EXPS
