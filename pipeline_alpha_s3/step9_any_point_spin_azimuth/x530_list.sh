#!/bin/bash
# list of the lines still to be done in closed form: <set dir suffix or -> <script> <ZSET/CTSET or -> <point dir suffix or -> <line> <kernel> <channel> <projection>
D=/path/to/workdir/detector_test/nnlo; T=$D/ctst/61o20_m13o25_3o10
em() { for f in $T$1/ctl/$5; do b=$(basename $f .m); IFS=_ read l k1 k2 c p <<< "$b"; echo "${1:--} $2 $3 ${4:--} $l $k1<-$k2 $c $p"; done; }
em "" qo - "" "*_qp*_*.m"
for s in xx xb; do em .$s $s - _$s "*.m"; done
for s in LI LO; do em .$s L $s _$s "*.m"; done
for s in L22 L33; do em .$s L $s _LL "*.m"; done
em .HH HH - _HH "*.m"
em .HHqo HHqo - _HH "*_qp*_*.m"
for s in UUg UUz EI EO HHz LIz LOz L2z L3z XXz; do em .$s z $s _z "*.m"; done
