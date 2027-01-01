#!/bin/bash
# round3_transport.sh: Round 3, one family.
# round3_transport.sh <famlist> [c4 = .hbx] [tag = hx100] [pg = 80] (2026-12-26): array task i = i-th family.  The boundary at the base point from the
# step-4 file Kfam/<F><suf>_c166q.m<c4> (round3_soft_times_hard_constants.wls: soft x hard constants exact), as step (2) of round1_transport_coefficients.sh:
#   round3_transport.wls <F> <suf> {1/3} 96 <digits> <pg> from=<boundary file> tag=<tag> pgall c4=<c4> [g264]  ->  Kfam/<F><suf>_tr200.m.<tag>.
# Step (1) of y01 (transport coefficients by series) is already in the step-4 file.  <suf>, the boundary file and its digits as in round1_transport_coefficients.sh.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); C4=${2:-.hbx}; TG=${3:-hx100}; PG=${4:-80}; mkdir -p logs_x01/y142
if [ $F != F21 ] && [ $F != F37 ] && [ -e Kfam/${F}_sl_nb.m ] && [ -e Kfam/${F}_slnb_tr200.m ]; then S=_slnb; else S=_sl; fi
TF=${F}${S}_tr200.m; [ -e Kfam/$TF.v240 ] && TF=$TF.v240
[ -s Kfam/$TF ] || { echo "$F: no boundary file Kfam/$TF"; exit 1; }
[ -s Kfam/${F}${S}_c166q.m$C4 ] || { echo "$F: no step-4 file Kfam/${F}${S}_c166q.m$C4"; exit 1; }
OLD=$(tr -d '"' < logs_x01/y01/tr_$F.log | grep -a -o -m1 'read from [^ )]*' | awk '{print $3}')
[ "$OLD" = "$TF" ] || { echo "$F: boundary file $TF differs from the one of the hp100 build ($OLD)"; exit 1; }
WP=$(grep -o -m1 '"digits" -> [0-9]*' Kfam/$TF | head -1 | tr -cd 0-9); GQ=; grep -o -m1 '"gauge264" -> [A-Za-z]*' Kfam/$TF | head -1 | grep -q True && GQ=g264
[ -n "$WP" ] || { echo "$F: digits of $TF not found"; exit 1; }
O=Kfam/${F}${S}_tr200.m.$TG; L=logs_x01/y142/tr_$F.log
echo "$F: suf $S boundary $TF digits $WP $GQ; step-4 suffix $C4 tag $TG pg $PG"
WolframKernel -noprompt -script round3_transport.wls $F $S '{1/3}' 96 $WP $PG from=$TF tag=$TG pgall c4=$C4 $GQ > $L 2>&1; RC=$?
tr -d '"' < $L | grep -a "y142\|words re-evaluated\|lowest precision\|structures\|accuracy on the result\|^done\|STOP" | cut -c1-330
[ $RC = 0 ] && [ -s $O ] || { echo "$F: round3_transport exit $RC"; tail -3 $L | cut -c1-300; exit 1; }
echo "$F: messages in the log: $(grep -a -c '::' $L) $(grep -a '::' $L | cut -d: -f1-3 | sort | uniq -c | tr '\n' ' ' | cut -c1-200)"
[ "$(stat -c %s $O)" -lt 100000000 ] || { echo "$F: output of $(stat -c %s $O) bytes"; mv $O $O.bad; exit 1; }
echo "$F: done -> $O ($(stat -c %s $O) bytes)"
