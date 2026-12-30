#!/bin/bash
# y52d_todd.sh <famlist> [pg = 60] (2026-12-24) = y52_todd.sh with y51d_zbdry.wls (libraries of the newest boundary driver).
# y52_todd.sh <famlist> [pg = 60] (2026-12-23): array task i = i-th family with two-pair masters.  The base-point boundary of the T-odd
# vector Z: (1) y51_zbdry.wls: step-4 file with the modified row values -> Kfam/<F><suf>_c166q_todd.m; (2) x200z_transport.wls with the
# stored class matrices (from=<boundary file>, no transport) -> Kfam/<F><suf>_tr200.m.todd, which x517b_eval.wls reads with btag todd.
# <suf> and the boundary file are chosen as in y01_bdry.sh.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo
F=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); PG=${2:-60}; mkdir -p logs_x01/y52
if [ $F != F21 ] && [ $F != F37 ] && [ -e Kfam/${F}_sl_nb.m ] && [ -e Kfam/${F}_slnb_tr200.m ]; then S=_slnb; else S=_sl; fi
TF=${F}${S}_tr200.m; [ -e Kfam/$TF.v240 ] && TF=$TF.v240
[ -s Kfam/$TF ] || { echo "$F: no boundary file Kfam/$TF"; exit 1; }
WP=$(grep -o -m1 '"digits" -> [0-9]*' Kfam/$TF | head -1 | tr -cd 0-9); GQ=; grep -o -m1 '"gauge264" -> [A-Za-z]*' Kfam/$TF | head -1 | grep -q True && GQ=g264
[ -n "$WP" ] || { echo "$F: digits of $TF not found"; exit 1; }
echo "$F: suf $S boundary $TF digits $WP $GQ"
WolframKernel -noprompt -script y51d_zbdry.wls $F $S > logs_x01/y52/zd_$F.log 2>&1; RC=$?
tr -d '"' < logs_x01/y52/zd_$F.log | grep -a "STOP\|largest\|written\|deviation\|alone at this power\|set to 0" | cut -c1-300
[ $RC = 0 ] && [ -s Kfam/${F}${S}_c166q_todd.m ] || { echo "$F: y51c exit $RC"; tail -3 logs_x01/y52/zd_$F.log | cut -c1-300; exit 1; }
WolframKernel -noprompt -script x200z_transport.wls $F $S '{1/3}' 96 $WP $PG from=$TF tag=todd cq=${F}${S}_c166q_todd.m $GQ > logs_x01/y52/tr_$F.log 2>&1; RC=$?
tr -d '"' < logs_x01/y52/tr_$F.log | grep -a "step-4 file\|accuracy on the result\|^done" | cut -c1-300
[ $RC = 0 ] && [ -s Kfam/${F}${S}_tr200.m.todd ] || { echo "$F: x200z exit $RC"; tail -3 logs_x01/y52/tr_$F.log | cut -c1-300; exit 1; }
echo "$F: done -> Kfam/${F}${S}_tr200.m.todd"
