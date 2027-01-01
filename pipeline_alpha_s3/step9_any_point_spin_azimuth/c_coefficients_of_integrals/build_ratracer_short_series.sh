#!/bin/bash
# build_ratracer_short_series.sh: Builds Ratracer with a shorter series window (used by the scripts above).
# build_ratracer_short_series.sh <N1> [<N2> ...] (2026-12-25): RatRacer rebuilt from the installed source with a shorter series window.
# ratbox.h keeps STERMS = 30 terms of every series whatever maxorder is asked in to-series: a product of two series then costs up
# to 465 multiplications.  For the expansion around a point where a stored pivot vanishes only (pole depth + 1) terms are needed.
# Same compiler line as build_ratracer.log; only the line "#define STERMS 30" is made overridable.  Output: ratracer_short_series/ratracer_s<N>.
module load gcc/12.5.0
R=/path/to/tools/ratracer; B=/path/to/workdir/detector_test/nnlo/ratracer_short_series; mkdir -p $B/src; cd $B/src || exit 1
cp $R/ratracer.cpp $R/*.h . || exit 1
[ "$(grep -c '^#define STERMS 30$' ratbox.h)" = 1 ] || { echo "STERMS line not found exactly once"; exit 1; }
sed -i 's/^#define STERMS 30$/#ifndef STERMS\n#define STERMS 30\n#endif/' ratbox.h
FL="-O3 -g -std=c++17 -fopenmp -pipe -fno-omit-frame-pointer -fdata-sections -ffunction-sections -fvisibility=hidden"
for n in "$@"; do
  ( g++ -I$R/build/include -DSTERMS=$n $FL -c -o ratracer_s$n.o ratracer.cpp > build_s$n.log 2>&1 &&
    g++ -I$R/build/include $FL -o ../ratracer_s$n ratracer_s$n.o -L$R/build/lib -Wl,--gc-sections -lfirefly -lflint -lmpfr -lgmp -lpthread -lz -ldl -ljemalloc >> build_s$n.log 2>&1
    echo "ratracer_s$n: build exit $?" ) &
done; wait
ls -la $B/ | grep ratracer_s
