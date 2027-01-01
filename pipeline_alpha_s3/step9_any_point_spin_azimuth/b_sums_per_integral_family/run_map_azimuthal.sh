#!/bin/bash
# run_map_azimuthal.sh: Runs the next script for a list of sets.
# run_map_azimuthal.sh <seconds> <"rawdir N"> .. (2026-12-28): dynamic worker of map_to_families_azimuthal.wls (integral map, labels as found in the raw files).  Takes the
# sets in turn; per pass the raw diagrams without marker are claimed (lock dir pf_<rawdir>/lock/<d>) and mapped in one kernel (list Z84_LIST);
# waits for raw files until the set has N markers.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; T=$1; shift; SECONDS=0
for J in "$@"; do set -- $J; mkdir -p pf_$1/lock
  while [ $SECONDS -lt $T ]; do
    n=$(ls pf_$1 | grep -c '\.done$\|\.zero$'); [ $n -ge $2 ] && break
    free=$(( $(ls $1 | grep -c '^d.*\.m$') - $(ls pf_$1/lock | wc -l) ))
    if [ $free -le 0 ]; then [ $(ls pf_$1/lock | wc -l) -ge $2 ] && break; sleep 30; continue; fi
    echo "=== $1: markers $n of $2, unclaimed $free, $SECONDS s"; Z84_STOP=$((T-SECONDS)) WolframKernel -noprompt -script map_to_families_azimuthal.wls $1
  done; done
