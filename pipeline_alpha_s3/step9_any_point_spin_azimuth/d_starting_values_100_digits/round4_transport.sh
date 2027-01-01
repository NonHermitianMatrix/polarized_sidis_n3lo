#!/bin/bash
# round4_transport.sh: Round 4, one family.
# round4_transport.sh <famlist> [tag = hy100] [rhosuf = .j2x] [hp = 100] [pg = 80] [rpg = hp + 40] (2026-12-26) = round2_exact_constants_insert_first.sh with round4_transport.wls:
# array task i = i-th family.  The boundary at the base point with the row values re-evaluated from keyval/rho/<tag><rhosuf>.m
# (round4_two_soft_loops_constants.wls: the double-soft rows exact in words)  ->  Kfam/<F><suf>_tr200.m.<tag>,  log logs_x01/y147/tr_<F>.log.
# <suf> and the boundary file with the class matrices as in round2_exact_constants_insert_first.sh (from the log of the .hp<hp> build).
# Gates: exit code, no message in the log, output below 100 MB.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); TG=${2:-hy100}; RS=${3:-.j2x}; HP=${4:-100}; PG=${5:-80}; RPG=${6:-$((HP+40))}; mkdir -p logs_x01/y147
LG=logs_x01/y01/trc_$F.log; [ -s $LG ] || LG=logs_x01/y01/tr_$F.log
TF=$(tr -d '"' < $LG | grep -a -o -m1 'read from [^ )]*' | awk '{print $3}')
[ -n "$TF" ] && [ -s Kfam/$TF ] || { echo "$F: boundary file not found from $LG ($TF)"; exit 1; }
S=$(echo $TF | sed "s/^$F//; s/_tr200.*//")
[ -s Kfam/${F}${S}_tr200.m.hp$HP ] || { echo "$F: no Kfam/${F}${S}_tr200.m.hp$HP (suffix $S from $TF)"; exit 1; }
[ -s keyval/rho/${F}_sl$RS.m ] || { echo "$F: no keyval/rho/${F}_sl$RS.m"; exit 1; }
WP=$(grep -o -m1 '"digits" -> [0-9]*' Kfam/$TF | head -1 | tr -cd 0-9); GQ=; grep -o -m1 '"gauge264" -> [A-Za-z]*' Kfam/$TF | head -1 | grep -q True && GQ=g264
[ -n "$WP" ] || { echo "$F: digits of $TF not found"; exit 1; }
echo "$F: suf $S boundary $TF digits $WP $GQ; tag $TG rhosuf $RS pg $PG rho $RPG"
O=Kfam/${F}${S}_tr200.m.$TG; L=logs_x01/y147/tr_$F.log
[ -L $O ] && rm $O
WolframKernel -noprompt -script round4_transport.wls $F $S '{1/3}' 96 $WP $PG from=$TF tag=$TG pgall rho=$RPG rhosuf=$RS $GQ > $L 2>&1; RC=$?
tr -d '"' < $L | grep -a "y147\|y124\|lowest precision\|structures\|accuracy on the result\|^done\|STOP" | grep -v 'word group' | cut -c1-330
[ $RC = 0 ] && [ -s $O ] || { echo "$F: round4_transport exit $RC"; tail -3 $L | cut -c1-300; exit 1; }
if grep -a -q '::' $L; then echo "$F: messages in the log: $(grep -a -m2 '::' $L | cut -c1-160 | tr '\n' ' ')"; mv $O $O.bad; exit 1; fi
[ "$(stat -c %s $O)" -lt 100000000 ] || { echo "$F: output of $(stat -c %s $O) bytes"; mv $O $O.bad; exit 1; }
echo "$F: done -> $O ($(stat -c %s $O) bytes), $(grep -a -o 'done  \[[0-9]* s\]' $L | tail -1)"
