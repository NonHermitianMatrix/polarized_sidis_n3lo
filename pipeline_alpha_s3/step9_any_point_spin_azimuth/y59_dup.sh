#!/bin/bash
# y59_dup.sh <F> [<F> ..] (2026-12-24): how much of the union of the IBP exports kf/<F>, _g1, _g2 (the system of y24_rows.sh / y12h_k.sh)
# is repeated: equations (blank-line separated blocks) in total and distinct, bytes in total and distinct.
D=/path/to/workdir/detector_test/nnlo; cd $D
for F in "$@"; do
  for e in $F ${F}_g1 ${F}_g2; do ls kf/$e/input_kira/$F/*.kira.gz > /dev/null 2>&1 || continue
    echo "$F $e: files $(ls kf/$e/input_kira/$F/*.kira.gz | wc -l), compressed bytes $(cat kf/$e/input_kira/$F/*.kira.gz | wc -c), link $(readlink -f kf/$e/input_kira)"; done
  for e in $F ${F}_g1 ${F}_g2; do ls kf/$e/input_kira/$F/*.kira.gz > /dev/null 2>&1 || continue
    for f in kf/$e/input_kira/$F/*.kira.gz; do zcat $f; echo; done; done |
    awk 'BEGIN { RS = ""; ORS = "\n" } { n++; b += length($0); if (!($0 in s)) { s[$0] = 1; u++; ub += length($0) } } END { printf "%s union: equations %d, distinct %d (%.1f %%); bytes %.0f MB, distinct %.0f MB\n", F, n, u, 100 * u / n, b / 1e6, ub / 1e6 }' F=$F
  for e in $F ${F}_g1 ${F}_g2; do ls kf/$e/input_kira/$F/*.kira.gz > /dev/null 2>&1 || continue
    zcat kf/$e/input_kira/$F/*.kira.gz | head -c 600 | head -12; echo "   ..."; break; done
done
