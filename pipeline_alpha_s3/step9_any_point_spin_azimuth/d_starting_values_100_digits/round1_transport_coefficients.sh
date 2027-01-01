#!/bin/bash
# round1_transport_coefficients.sh: Round 1, one family.
# round1_transport_coefficients.sh <famlist> [hp = 100] [pg = 80] (2026-12-23, notes 245(i)): array task i = i-th family.  The boundary at the base point
# (3, -1/2, 1/3) at higher precision, as x453 / x457 did for F15 and F135:
#   (1) all transport coefficients HJ of the step-4 file by the series solver at hp digits (transport_coefficients_100_digits.wls, gate 10^-9 against the stored
#       hjNum values; the step-4 file Kfam/<F><suf>_c166q.m is rewritten, backup .bak_hs1223),
#   (2) every word below pg digits re-evaluated and the frame vector ht rebuilt from the stored class matrices
#       (transport_gluon_channels_high_precision.wls ... from=<boundary file> tag=hp<hp> pgall) -> Kfam/<F><suf>_tr200.m.hp<hp>.
# <suf> and the boundary file are the ones the evaluator x509/x517 picks (_slnb if a numerator basis exists, except F21, F37; .v240 if present).
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); HP=${2:-100}; PG=${3:-80}; mkdir -p logs_x01/y01
if [ $F != F21 ] && [ $F != F37 ] && [ -e Kfam/${F}_sl_nb.m ] && [ -e Kfam/${F}_slnb_tr200.m ]; then S=_slnb; else S=_sl; fi
TF=${F}${S}_tr200.m; [ -e Kfam/$TF.v240 ] && TF=$TF.v240
[ -s Kfam/$TF ] || { echo "$F: no boundary file Kfam/$TF"; exit 1; }
WP=$(grep -o -m1 '"digits" -> [0-9]*' Kfam/$TF | head -1 | tr -cd 0-9); GQ=; grep -o -m1 '"gauge264" -> [A-Za-z]*' Kfam/$TF | head -1 | grep -q True && GQ=g264
[ -n "$WP" ] || { echo "$F: digits of $TF not found"; exit 1; }
echo "$F: suf $S boundary $TF digits $WP $GQ; hp $HP pg $PG"
WolframKernel -noprompt -script transport_coefficients_100_digits.wls $F$S hp=$HP gate=10^-9 > logs_x01/y01/hs_$F.log 2>&1; RC=$?
tr -d '"' < logs_x01/y01/hs_$F.log | grep -a "by series\|replaced\|STOP" | sed 's/InputForm\[{[^]]*}\]//' | cut -c1-260
[ $RC = 0 ] || { echo "$F: x257e exit $RC"; exit 1; }
WolframKernel -noprompt -script transport_gluon_channels_high_precision.wls $F $S '{1/3}' 96 $WP $PG from=$TF tag=hp$HP pgall $GQ > logs_x01/y01/tr_$F.log 2>&1; RC=$?
tr -d '"' < logs_x01/y01/tr_$F.log | grep -a "words re-evaluated\|structures\|accuracy on the result\|^done" | cut -c1-300
[ $RC = 0 ] && [ -s Kfam/${F}${S}_tr200.m.hp$HP ] || { echo "$F: x200gch2 exit $RC"; tail -3 logs_x01/y01/tr_$F.log | cut -c1-300; exit 1; }
echo "$F: done -> Kfam/${F}${S}_tr200.m.hp$HP"
