#!/bin/bash
# round2_exact_constants_looser_test.sh: Round 2 for families whose stored comparison values have only 10 digits.
# y124b_bdry.sh (= y124_bdry.sh with round2_exact_constants_looser_test.wls) <famlist> [hp = 100] [pg = 80] [rpg = hp + 40] (2026-12-25): array task i = i-th family.  The boundary at the base point
# with the row values of the step-4 constants re-evaluated from their exact expressions (round2_exact_constants_looser_test.wls, option rho=<rpg>)
#   -> Kfam/<F><suf>_tr200.m.hr<hp>,  log logs_x01/y124/tr_<F>.log.
# The transport coefficients HJ of the step-4 file must already be the series values (round1_transport_coefficients.sh, step 1, done for all families at hp = 100).
# <suf> and the boundary file with the class matrices are those of the existing .hp<hp> file, read from its log (line "read from <file>").
# Gates: exit code, no message in the log, output below 100 MB.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); HP=${2:-100}; PG=${3:-80}; RPG=${4:-$((HP+40))}; mkdir -p logs_x01/y124
LG=logs_x01/y01/trc_$F.log; [ -s $LG ] || LG=logs_x01/y01/tr_$F.log
TF=$(tr -d '"' < $LG | grep -a -o -m1 'read from [^ )]*' | awk '{print $3}')
[ -n "$TF" ] && [ -s Kfam/$TF ] || { echo "$F: boundary file not found from $LG ($TF)"; exit 1; }
S=$(echo $TF | sed "s/^$F//; s/_tr200.*//")
[ -s Kfam/${F}${S}_tr200.m.hp$HP ] || { echo "$F: no Kfam/${F}${S}_tr200.m.hp$HP (suffix $S from $TF)"; exit 1; }
WP=$(grep -o -m1 '"digits" -> [0-9]*' Kfam/$TF | head -1 | tr -cd 0-9); GQ=; grep -o -m1 '"gauge264" -> [A-Za-z]*' Kfam/$TF | head -1 | grep -q True && GQ=g264
[ -n "$WP" ] || { echo "$F: digits of $TF not found"; exit 1; }
echo "$F: suf $S boundary $TF digits $WP $GQ; hp $HP pg $PG rho $RPG"
O=Kfam/${F}${S}_tr200.m.hr$HP; L=logs_x01/y124/tr_$F.log
WolframKernel -noprompt -script round2_exact_constants_looser_test.wls $F $S '{1/3}' 96 $WP $PG from=$TF tag=hr$HP pgall rho=$RPG $GQ > $L 2>&1; RC=$?
tr -d '"' < $L | grep -a "y124\|lowest precision\|structures\|accuracy on the result\|^done\|STOP" | grep -v 'word group' | cut -c1-330
[ $RC = 0 ] && [ -s $O ] || { echo "$F: round2_exact_constants_looser_test exit $RC"; tail -3 $L | cut -c1-300; exit 1; }
if grep -a -q '::' $L; then echo "$F: messages in the log: $(grep -a -m2 '::' $L | cut -c1-160 | tr '\n' ' ')"; mv $O $O.bad; exit 1; fi
[ "$(stat -c %s $O)" -lt 100000000 ] || { echo "$F: output of $(stat -c %s $O) bytes"; mv $O $O.bad; exit 1; }
echo "$F: done -> $O ($(stat -c %s $O) bytes), $(grep -a -o 'done  \[[0-9]* s\]' $L | tail -1)"
