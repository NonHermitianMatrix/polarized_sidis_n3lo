#!/bin/bash
# run_integrands_closed_loop_axial.sh: Runs the next script.
# run_integrands_closed_loop_axial.sh <loops> <seconds> <"ch spin labs suf"> .. (2026-12-28): dynamic worker of integrand_closed_loop_axial_coupling.wls: works through the sets in turn, claims
# diagrams (lock dir) for <seconds>; gamma strings up to X81_LMAX (default 18) in FORM.
module load mathematica/15.0; cd /path/to/workdir/detector_test/nnlo; LP=$1; T=$2; shift 2; SECONDS=0; export X81_LMAX=${X81_LMAX:-18}
for J in "$@"; do set -- $J; R=$((T-SECONDS)); [ $R -gt 60 ] || break
  echo "=== $J (loops $LP)"; E40_CH=$1 X81_SPIN=$2 X194_LABS=$3 X81_DIRSUF=${4/-/} X194_LOOPS=$LP XX_TSTOP=$R WolframKernel -noprompt -script integrand_closed_loop_axial_coupling.wls; done
