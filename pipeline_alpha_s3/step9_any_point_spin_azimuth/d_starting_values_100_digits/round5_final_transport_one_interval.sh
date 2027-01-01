#!/bin/bash
# round5_final_transport_one_interval.sh: Round 5 for F34, F37, F38, F77, F106.
# round5_final_transport_one_interval.sh = round5_final_transport.sh without the option segs= (2026-12-26).  For five families (F106, F34, F37, F38, F77) the stored class
# matrices are the one-interval builds of 14 December, whose key nodes is one integer, not a list of sub-intervals; with segs= the
# transport then ran with a number in place of the sub-intervals (Part::partd, Range::range, Table::iterb) and gave nothing.  Here the
# contour and the sub-intervals are the ones the script computes (the contour parameter of those files is the same).
# round5_final_transport.sh <famlist> [tag = hz100] (2026-12-26): array task i = i-th family.  The boundary at the base point with the class matrices
# transported again by round5_final_transport.wls (unit solve at the working precision; the stored class matrices lost digits there) and the
# constants of the newest existing boundary file (hy100 if there, else hx100; key omcol), same contour and sub-intervals as the stored
# class matrices  ->  Kfam/<F><suf>_tr200.m.<tag>,  log logs_x01/y157/tr_<F>.log.
# <suf> and the file with the stored class matrices as in round4_transport.sh (from the log of the hp100 build).
# Gates: exit code, output below 100 MB; messages in the log are counted and listed (N::meprec of exact hidden zeros occurs in production).
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); TG=${2:-hz100}; mkdir -p logs_x01/y157
LG=logs_x01/y01/trc_$F.log; [ -s $LG ] || LG=logs_x01/y01/tr_$F.log
TF=$(tr -d '"' < $LG | grep -a -o -m1 'read from [^ )]*' | awk '{print $3}')
[ -n "$TF" ] && [ -s Kfam/$TF ] || { echo "$F: file with the class matrices not found from $LG ($TF)"; exit 1; }
S=$(echo $TF | sed "s/^$F//; s/_tr200.*//")
CF=${F}${S}_tr200.m.hy100; [ -s Kfam/$CF ] || CF=${F}${S}_tr200.m.hx100
[ -s Kfam/$CF ] || { echo "$F: no boundary file Kfam/$CF"; exit 1; }
WP=$(grep -o -m1 '"digits" -> [0-9]*' Kfam/$TF | head -1 | tr -cd 0-9); GQ=; grep -o -m1 '"gauge264" -> [A-Za-z]*' Kfam/$TF | head -1 | grep -q True && GQ=g264
[ -n "$WP" ] || { echo "$F: digits of $TF not found"; exit 1; }
O=Kfam/${F}${S}_tr200.m.$TG; L=logs_x01/y157/tr_$F.log
echo "$F: suf $S class matrices of $TF digits $WP $GQ; constants of $CF -> $(readlink -f Kfam/$CF | sed 's/.*Kfam.//'); tag $TG"
[ -L $O ] && rm $O
WolframKernel -noprompt -script round5_final_transport.wls $F $S '{1/3}' 96 $WP 0 cfrom=$CF tag=$TG $GQ > $L 2>&1; RC=$?
tr -d '"' < $L | grep -a "y157\|^class \|transport at\|structures\|accuracy on the result\|^done\|STOP" | sed 's/ScientificForm\[\([0-9.]*\)[`0-9.]*\(\*^-*[0-9]*\)*, 3\]/\1\2/g' | cut -c1-1500
[ $RC = 0 ] && [ -s $O ] || { echo "$F: round5_final_transport exit $RC"; tail -3 $L | cut -c1-300; exit 1; }
echo "$F: messages in the log: $(grep -a -c '::' $L) $(grep -a '::' $L | cut -d: -f1-3 | sort | uniq -c | tr '\n' ' ' | cut -c1-200)"
[ "$(stat -c %s $O)" -lt 100000000 ] || { echo "$F: output of $(stat -c %s $O) bytes"; mv $O $O.bad; exit 1; }
echo "$F: done -> $O ($(stat -c %s $O) bytes), $(grep -a -o 'done  \[[0-9]* s\]' $L | tail -1)"
