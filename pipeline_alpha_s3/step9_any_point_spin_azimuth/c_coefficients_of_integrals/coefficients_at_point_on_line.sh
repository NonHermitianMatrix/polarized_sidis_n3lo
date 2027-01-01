#!/bin/bash
# coefficients_at_point_on_line.sh: The same with an expansion along a line through the point.
# coefficients_at_point_on_line.sh (2026-12-27) = coefficients_at_point_with_series.sh with the expansion along the line (s1 + 2x, t1 + 3x, y1 + 5x): a pivot that depends on t and s23 only
# (F21, F27 at (3, -1/2, 1/3)) vanishes identically in s, and the expansion in s alone stops with "STracer::inv(): division by zero".
# coefficients_at_point_with_series.sh <list> <s1> <t1> <y1> ["N1 N2 ..." = "8 12"] (2026-12-25) = y127_ser.sh with the numbers of series terms as an argument
# (pole depth 5 and 6 found in F13_g1, F23_g2, F28_g2: 6 terms were not enough).
# y127_ser.sh <list> <s1> <t1> <y1> (2026-12-25): array task i = i-th directory of <list>.  Amplitude rows K exact in d at the point,
# kf/<dir>/K_ampE_<pt>.txt, as coefficients_at_point.sh dir, but without the reconstruction in (s, d) when a pivot stored in the trace vanishes
# at the point ("modular invert does not exist (in NEGINV)"; every point with s - s23 = 2 has such a pivot):
#   1. all three variables set (the ordinary case, as x516);
#   2. if that fails by NEGINV: s = s1 + x, the trace re-run on series in x (to-series x 0), dead code removed (optimize), the x^0
#      terms reconstructed in d alone.  The vanishing pivot is x * (...), its inverse a pole in x that cancels in K.  RatRacer built
#      with N-term series (ratracer_short_series/ratracer_s<N>, build_ratracer_short_series.sh), N = 2, 3, 4, 6 in turn: it stops by itself ("got an output with
#      eps^a .. eps^b") when N terms do not reach x^0.
# Test (F121_g1 at (59/20, -17/25, 19/20)): 864 rows identical to the rows reconstructed with s free, 9 s instead of 137 s.
D=/path/to/workdir/detector_test/nnlo; cd $D
NL=${5:-8 12}; X=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $1); S1=$2; T1=$3; Y1=$4; PT=$(echo "${S1}_${T1}_${Y1}" | sed 's|/|o|g; s|-|m|g')
T=/path/to/tools; export LD_LIBRARY_PATH=$T/slurm_lib
SRC=$D/kf/$X; OUT=$SRC/K_ampE_$PT.txt; DONE=$SRC/rat_done_ampE_$PT.txt; LGP=$SRC/rat_ser_K_ampE_$PT
grep -q "reconstruct: exit 0" $DONE 2>/dev/null && [ -s $OUT ] && { echo "$X $PT: exists"; exit 0; }
[ -s $SRC/E_amp.trace.gz ] || { echo "$X: no trace E_amp.trace.gz"; exit 1; }
LOC=${TMPDIR:-/tmp/$USER/$SLURM_JOB_ID}/y127_$X; mkdir -p $LOC; cd $LOC || exit 1; export TMPDIR=$LOC; cp $SRC/E_amp.trace.gz .; set -f; SECONDS=0
echo "$X: local disk $(df -h . | tail -1 | awk '{print $4}') free, trace $(stat -c %s E_amp.trace.gz)"
cl() { sed 's/\x1b\[[0-9;]*m//g' "$1"; }
TH=${SLURM_CPUS_PER_TASK:-1}; RC=1; HOW=
$T/ratracer/ratracer set s $S1 set t $T1 set s23 $Y1 load-trace E_amp.trace.gz reconstruct --threads=$TH --inmem --to=out.txt > $LGP.try1.out 2>&1 && [ -s out.txt ] && { RC=0; HOW="set s $S1 set t $T1 set s23 $Y1"; }
if [ $RC != 0 ]; then
  grep -q "NEGINV" $LGP.try1.out || { echo "$X: the first try failed, but not by a vanishing pivot: $(cl $LGP.try1.out | tail -2 | tr '\n' ' ' | cut -c1-300)"; rm -rf $LOC; exit 1; }
  echo "$X: vanishing pivot with all three set ($SECONDS s); series route"
  for N in $NL; do rm -f out.txt out2.txt
    $D/ratracer_short_series/ratracer_s$N set s "$S1+2*x" set t "$T1+3*x" set s23 "$Y1+5*x" load-trace E_amp.trace.gz to-series x 0 optimize finalize reconstruct --threads=$TH --inmem --to=out.txt > $LGP.s$N.out 2>&1 &&
      [ -s out.txt ] && python3 -I $D/rename_series_output.py out.txt out2.txt && { mv out2.txt out.txt; RC=0; HOW="set s $S1+2*x set t $T1+3*x set s23 $Y1+5*x to-series x 0, $N terms"; break; }
    echo "$X: $N terms not enough or failed ($SECONDS s): $(cl $LGP.s$N.out | grep -a 'got an output\|rror\|crash\|Killed\|failed' | sort | uniq -c | sort -rn | head -3 | tr '\n' ' ' | cut -c1-300)"
  done
fi
if [ $RC = 0 ]; then cp out.txt $OUT.part && mv $OUT.part $OUT && { echo "trace: reused"; echo "values: [$HOW]"; echo "reconstruct: exit 0 elapsed $SECONDS s"; } > $DONE || RC=1; fi
echo "$X $PT: exit $RC [$HOW] elapsed $SECONDS s size $(stat -c %s $OUT 2>/dev/null)"
rm -rf $LOC; exit $RC
