#!/bin/bash
# y01c_bdry_from.sh <F> <suf> <boundary file in Kfam> [hp = 100] [pg = 80] (2026-12-24): step (2) of y01_bdry.sh alone (the transport
# coefficients of the step-4 file were already replaced by step (1)), with the boundary file named by hand.
# Reason: y01_bdry.sh takes Kfam/<F><suf>_tr200.m when no .v240 exists.  For F21 that file is of Dec 14 (orders eps^-2 .. eps^4, 7 per
# column), while the class data Kfam/F21_sl_c166q.m have orders through eps^6: x200gch2 asks for order index 8 and 9, prints Part::partw
# and writes the unevaluated parts into the output (15.7 GB instead of 5 MB; the same failure as on Dec 18, notes (ar)).  The file with
# the current orders is F21_sl_tr200.m.g264x (Dec 17, 240 digits, eps^-2 .. eps^6), as used in the repair of Dec 18.
# Gates: no message in the log, output below 100 MB.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$1; S=$2; TF=$3; HP=${4:-100}; PG=${5:-80}; mkdir -p logs_x01/y01
[ -s Kfam/$TF ] || { echo "$F: no boundary file Kfam/$TF"; exit 1; }
WP=$(grep -o -m1 '"digits" -> [0-9]*' Kfam/$TF | head -1 | tr -cd 0-9); GQ=; grep -o -m1 '"gauge264" -> [A-Za-z]*' Kfam/$TF | head -1 | grep -q True && GQ=g264
[ -n "$WP" ] || { echo "$F: digits of $TF not found"; exit 1; }
echo "$F: suf $S boundary $TF digits $WP $GQ; hp $HP pg $PG"
O=Kfam/${F}${S}_tr200.m.hp$HP; rm -f $O
WolframKernel -noprompt -script x200gch2_transport.wls $F $S '{1/3}' 96 $WP $PG from=$TF tag=hp$HP pgall $GQ > logs_x01/y01/trc_$F.log 2>&1; RC=$?
tr -d '"' < logs_x01/y01/trc_$F.log | grep -a "words re-evaluated\|structures\|accuracy on the result\|^done" | cut -c1-300
[ $RC = 0 ] && [ -s $O ] || { echo "$F: x200gch2 exit $RC"; tail -3 logs_x01/y01/trc_$F.log | cut -c1-300; exit 1; }
if grep -a -q '::' logs_x01/y01/trc_$F.log; then echo "$F: messages in the log: $(grep -a -m2 '::' logs_x01/y01/trc_$F.log | cut -c1-160 | tr '\n' ' ')"; mv $O $O.bad; exit 1; fi
[ "$(stat -c %s $O)" -lt 100000000 ] || { echo "$F: output of $(stat -c %s $O) bytes"; mv $O $O.bad; exit 1; }
echo "$F: done -> $O ($(stat -c %s $O) bytes; $(head -c 3000000 $O | grep -o -m2 '"kmin" -> [-0-9]*\|"kmax" -> [-0-9]*' | sort -u | tr '\n' ' '))"
